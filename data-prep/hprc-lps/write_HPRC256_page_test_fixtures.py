"""Writes the fixtures of website/tests/test_hprc256_per_sample_data_computations.py, one JSON file per LocusId.

Each fixture holds, for one LocusId:
    serviceResponse      the body the HPRC256 locus lookup service (services/hprc256-locus-lookup-service/) returns
                         for it, built from the per-sample TSV with the service's rules: the LocusId's rows of the data
                         file, read through the row index at the LocusId's first base, narrowest interval first (by end
                         minus start, then by the interval string).
    expectedRowsByTable  "lps", "total_length", "purity" and "methylation" hold its rows of the reference TSVs (by
                         default those of check_HPRC256_per_sample_values_against_bigquery_tables.py), in the form the
                         BigQuery proxy returned the rows of the HPRC256 tables loaded from such TSVs (the tables were
                         deleted on 2026-12-03): with only those tables' columns, and of several rows for one (LocusId,
                         Interval) in a reference TSV with a TRID column only those with the smallest TRID, as the
                         loaders kept them. The default LPS reference TSV, made from the strict-lps table like the
                         default per-sample TSV, was never loaded into a table; the LPS table was loaded from the one
                         made from the trgt-lps table. As the loaders load them, FLOAT64 and INT64 values are numbers,
                         an empty FLOAT64 or INT64 value is null, and STRING values, including empty ones, are kept as
                         they are. "decomposed_alleles" holds the TRViz parquet rows the decomposed alleles table was
                         loaded from, with the columns the locus page reads.
    whyChosen            why the LocusId is among the fixtures.

The LocusIds and why each was chosen come from --chosen-loci-tsv (columns LocusId, why_chosen).

Usage (reads the per-sample TSV through its row index, so only the chosen LocusIds' rows):
    python3 write_HPRC256_page_test_fixtures.py

--per-sample-tsv can instead name one or more smaller per-sample TSVs written by
write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py for some regions and given the motif_lps column by
add_motif_lps_column_to_per_sample_data_file.py, which together must hold every chosen LocusId (the default ones are on
chr4, chr21 and chrX).
"""

import argparse
import collections
import gzip
import json
import sys
from pathlib import Path

import pyarrow.dataset
import pysam

# decompose_hprc_alleles.py, which has the TRViz parquet's chromosome numbering, is in the parent directory
sys.path.append(str(Path(__file__).resolve().parent.parent))

from check_HPRC256_per_sample_values_against_bigquery_tables import (  # noqa: E402
    DEFAULT_INPUT_DIR, DEFAULT_PER_SAMPLE_TSV, DEFAULT_REFERENCE_TSV_PATHS, LIVE_TABLE_COLUMN_TYPES, MOTIF_LPS_COLUMN,
    REFERENCE_KEY_COLUMNS, REFERENCE_TABLES, iterate_per_sample_rows_of_locus_id, keep_reference_rows_the_loader_kept,
    read_sample_ids_from_per_sample_tsv_header)
from decompose_hprc_alleles import chrom_to_index, parse_trid  # noqa: E402
from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import (  # noqa: E402
    OUTPUT_COLUMNS, get_row_index_path, list_trviz_parquet_shards_in_record_order)

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_OUTPUT_DIR = REPO_ROOT / "website" / "tests" / "fixtures" / "hprc256"
DEFAULT_CHOSEN_LOCI_TSV = DEFAULT_OUTPUT_DIR / "chosen_loci.tsv"
DEFAULT_TRVIZ_SHARDS_DIR = DEFAULT_INPUT_DIR / "trviz_decomposed_alleles_shards.full_20261215"

DECOMPOSED_ALLELES_TABLE = "decomposed_alleles"

# The decomposed alleles table's columns that the locus page reads, after the two that identify a row
DECOMPOSED_ALLELES_COLUMNS = ["locus_id", "interval", "chrom", "vcf_start_0based", "vcf_end_1based",
                              "total_allele_number", "allele_data"]

# The whole fixture folder stays small enough to keep in git
DEFAULT_MAX_TOTAL_FIXTURE_MEGABYTES = 5


def read_chosen_loci(chosen_loci_tsv):
    """Returns [(LocusId, why_chosen), ...] from a TSV with columns LocusId and why_chosen."""
    with open(chosen_loci_tsv, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != ["LocusId", "why_chosen"]:
            raise ValueError(f"{chosen_loci_tsv} has columns {header}, expected LocusId and why_chosen")
        chosen_loci = [tuple(line.rstrip("\n").split("\t")) for line in f if line.strip()]
    locus_ids = [locus_id for locus_id, _ in chosen_loci]
    duplicate_locus_ids = sorted(locus_id for locus_id, count in collections.Counter(locus_ids).items() if count > 1)
    if duplicate_locus_ids:
        raise ValueError(f"{chosen_loci_tsv} lists these LocusIds more than once: {duplicate_locus_ids}")
    for locus_id in locus_ids:
        if parse_trid(locus_id) is None:
            raise ValueError(f"{locus_id!r} in {chosen_loci_tsv} isn't a chrom-start-end-motif LocusId")
    return chosen_loci


def build_service_response(locus_id, sample_ids, rows):
    """Returns the body the lookup service returns for a LocusId with these per-sample TSV rows."""
    rows = sorted(rows, key=lambda row: (int(row["end_1based"]) - int(row["start_0based"]), row["interval"]))
    return {
        "locusId": locus_id,
        "sampleIdsInCodeOrder": sample_ids,
        "intervals": [{"interval": row["interval"], "vc": row["vc"], "trid": row["trid"],
                       "perSampleEntries": row["per_sample_entries"], "uniqueAlleles": row["unique_alleles"],
                       "motifLps": row[MOTIF_LPS_COLUMN]}
                      for row in rows],
        "errors": [],
    }


def read_service_responses(per_sample_tsv_paths, locus_ids):
    """Returns ({LocusId: service response}, {LocusId: name of the per-sample TSV it came from}).

    A LocusId with rows in no per-sample TSV gets the response the lookup service gives it, with no intervals, and None
    as its TSV name: the per-sample TSV has no row for a locus whose TRGT records have no call in any sample, since
    decompose_hprc_alleles.py writes no TRViz rows for such a record.

    Raises:
        ValueError: if a LocusId has rows in more than one per-sample TSV, or the TSVs list other samples.
    """
    service_responses = {}
    per_sample_tsv_names = {}
    sample_ids_of_first_tsv = None
    for per_sample_tsv_path in per_sample_tsv_paths:
        sample_ids = read_sample_ids_from_per_sample_tsv_header(per_sample_tsv_path)
        if sample_ids_of_first_tsv is not None and sample_ids != sample_ids_of_first_tsv:
            raise ValueError(f"{per_sample_tsv_path} lists other samples than {per_sample_tsv_paths[0]}")
        sample_ids_of_first_tsv = sample_ids
        with open(per_sample_tsv_path, "rb") as data_file, \
                pysam.TabixFile(str(get_row_index_path(per_sample_tsv_path))) as row_index:
            for locus_id in locus_ids:
                rows = []
                for _, line in iterate_per_sample_rows_of_locus_id(data_file, row_index, locus_id):
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != len(OUTPUT_COLUMNS) + 1:
                        raise ValueError(f"{per_sample_tsv_path} has no {MOTIF_LPS_COLUMN} column, which the lookup "
                                         f"service returns as motifLps")
                    rows.append(dict(zip(OUTPUT_COLUMNS + [MOTIF_LPS_COLUMN], fields)))
                if not rows:
                    continue
                if locus_id in service_responses:
                    raise ValueError(f"{locus_id} has rows in both {per_sample_tsv_names[locus_id]} and "
                                     f"{Path(per_sample_tsv_path).name}")
                service_responses[locus_id] = build_service_response(locus_id, sample_ids, rows)
                per_sample_tsv_names[locus_id] = Path(per_sample_tsv_path).name
    missing_locus_ids = [locus_id for locus_id in locus_ids if locus_id not in service_responses]
    if missing_locus_ids:
        print(f"These LocusIds have no rows in the per-sample TSVs, so their responses have no intervals: "
              f"{', '.join(missing_locus_ids)}", flush=True)
    for locus_id in missing_locus_ids:
        service_responses[locus_id] = build_service_response(locus_id, sample_ids_of_first_tsv, [])
        per_sample_tsv_names[locus_id] = None
    return service_responses, per_sample_tsv_names


def convert_reference_value_to_bigquery_value(value, column_type):
    """Returns a reference TSV value as the BigQuery proxy returns it once loaded into a column of this type: a number
    for FLOAT64 and INT64, or None when such a value is empty, and a STRING value as it is, even when it is empty (the
    loaders turn only empty numeric values into NULL)."""
    if column_type not in ("FLOAT64", "INT64"):
        return value
    if value == "":
        return None
    return float(value) if column_type == "FLOAT64" else int(value)


def read_reference_tsv_rows_of_locus_ids_typed_as_bigquery_returns_them(table, reference_tsv_path, locus_ids):
    """Returns {LocusId: [row, ...]}: the reference TSV's rows of these LocusIds as an HPRC256 table loaded from it
    would hold them (its columns only, and the rows its loader kept), typed as the BigQuery proxy returns them, in the
    reference TSV's order.

    Raises:
        ValueError: if a table loaded from the reference TSV would hold more than one row for a (LocusId, Interval).
    """
    locus_id_column, interval_column = REFERENCE_KEY_COLUMNS[table]
    reference_rows_by_key = collections.defaultdict(list)
    with gzip.open(reference_tsv_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        locus_id_index = header.index(locus_id_column)
        for line in f:
            if line.split("\t", locus_id_index + 1)[locus_id_index] not in locus_ids:
                continue
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            reference_rows_by_key[(row[locus_id_column], row[interval_column])].append(row)

    column_types = LIVE_TABLE_COLUMN_TYPES[table]
    typed_rows_by_locus_id = collections.defaultdict(list)
    for (locus_id, interval), reference_rows in reference_rows_by_key.items():
        kept_rows = keep_reference_rows_the_loader_kept(table, reference_rows)
        if len(kept_rows) != 1:
            raise ValueError(f"The {table} table holds {len(kept_rows)} rows for {locus_id} {interval}")
        typed_rows_by_locus_id[locus_id].append({
            column: convert_reference_value_to_bigquery_value(value, column_types[column])
            for column, value in kept_rows[0].items() if column in column_types})
    print(f"Read {sum(len(rows) for rows in typed_rows_by_locus_id.values())} {table} rows of "
          f"{len(typed_rows_by_locus_id)} LocusIds from {reference_tsv_path.name}", flush=True)
    return typed_rows_by_locus_id


def read_decomposed_alleles_rows_of_locus_ids(trviz_shards_dir, locus_ids):
    """Returns {LocusId: [row, ...]}: the TRViz parquet rows of these LocusIds, with DECOMPOSED_ALLELES_COLUMNS.

    A TRViz row's chrom_index and start_0based are those of its LocusId, so each LocusId's rows are selected by its
    chromosome, its start and the LocusId itself. Parquet row group statistics on chrom_index and start_0based let only
    the row groups near the LocusId be read.

    Raises:
        ValueError: if the shards hold more than one row for a (LocusId, interval).
    """
    dataset = pyarrow.dataset.dataset(
        [str(path) for path in list_trviz_parquet_shards_in_record_order(trviz_shards_dir)], format="parquet")
    rows_by_locus_id = {}
    for locus_id in locus_ids:
        chrom, locus_start, _, _ = parse_trid(locus_id)
        table = dataset.to_table(
            columns=DECOMPOSED_ALLELES_COLUMNS,
            filter=(pyarrow.dataset.field("chrom_index") == chrom_to_index(chrom))
            & (pyarrow.dataset.field("start_0based") == locus_start)
            & (pyarrow.dataset.field("locus_id") == locus_id))
        rows = table.to_pylist()
        intervals = [row["interval"] for row in rows]
        if len(intervals) != len(set(intervals)):
            raise ValueError(f"The TRViz shards hold more than one row for an interval of {locus_id}: {intervals}")
        rows_by_locus_id[locus_id] = rows
    print(f"Read {sum(len(rows) for rows in rows_by_locus_id.values())} TRViz rows of {len(locus_ids)} LocusIds",
          flush=True)
    return rows_by_locus_id


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--per-sample-tsv", action="append", type=Path,
                        help=f"A per-sample TSV data file (with its row index next to it). Can be given more than "
                             f"once. Default: {DEFAULT_PER_SAMPLE_TSV}")
    parser.add_argument("--chosen-loci-tsv", type=Path, default=DEFAULT_CHOSEN_LOCI_TSV,
                        help="TSV with columns LocusId and why_chosen")
    parser.add_argument("--trviz-shards-dir", type=Path, default=DEFAULT_TRVIZ_SHARDS_DIR)
    for table in REFERENCE_TABLES:
        parser.add_argument(f"--{table.replace('_', '-')}-reference-tsv", type=Path,
                            default=DEFAULT_REFERENCE_TSV_PATHS[table])
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--max-total-fixture-megabytes", type=float, default=DEFAULT_MAX_TOTAL_FIXTURE_MEGABYTES,
                        help="Write nothing when the fixtures would be larger than this in total")
    args = parser.parse_args()

    chosen_loci = read_chosen_loci(args.chosen_loci_tsv)
    locus_ids = [locus_id for locus_id, _ in chosen_loci]
    print(f"Writing fixtures for {len(locus_ids)} LocusIds from {args.chosen_loci_tsv}", flush=True)

    service_responses, per_sample_tsv_names = read_service_responses(
        args.per_sample_tsv or [DEFAULT_PER_SAMPLE_TSV], locus_ids)
    expected_rows_by_table = {
        table: read_reference_tsv_rows_of_locus_ids_typed_as_bigquery_returns_them(
            table, getattr(args, f"{table}_reference_tsv"), set(locus_ids))
        for table in REFERENCE_TABLES}
    expected_rows_by_table[DECOMPOSED_ALLELES_TABLE] = read_decomposed_alleles_rows_of_locus_ids(
        args.trviz_shards_dir, locus_ids)

    fixture_texts = {}
    for locus_id, why_chosen in chosen_loci:
        fixture = {
            "locusId": locus_id,
            "whyChosen": why_chosen,
            "perSampleTsv": per_sample_tsv_names[locus_id],
            "serviceResponse": service_responses[locus_id],
            "expectedRowsByTable": {table: expected_rows_by_table[table].get(locus_id, [])
                                    for table in REFERENCE_TABLES + [DECOMPOSED_ALLELES_TABLE]},
        }
        fixture_texts[locus_id] = json.dumps(fixture, indent=1) + "\n"

    total_megabytes = sum(len(text.encode()) for text in fixture_texts.values()) / 1e6
    if total_megabytes > args.max_total_fixture_megabytes:
        sys.exit(f"The fixtures would take {total_megabytes:.2f} MB, more than --max-total-fixture-megabytes "
                 f"{args.max_total_fixture_megabytes}; choose smaller loci")

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for locus_id, text in fixture_texts.items():
        fixture_path = args.output_dir / f"{locus_id}.json"
        fixture_path.write_text(text)
        print(f"Wrote {fixture_path} ({len(text.encode()) / 1e3:.1f} kB)")
    print(f"Wrote {len(fixture_texts)} fixtures, {total_megabytes:.2f} MB in total")
    other_fixture_paths = sorted(path for path in args.output_dir.glob("*.json")
                                 if path.name.removesuffix(".json") not in fixture_texts)
    if other_fixture_paths:
        print(f"WARNING: {args.output_dir} also has fixtures of LocusIds that {args.chosen_loci_tsv.name} doesn't "
              f"list, which the tests still run: {', '.join(path.name for path in other_fixture_paths)}")


if __name__ == "__main__":
    main()
