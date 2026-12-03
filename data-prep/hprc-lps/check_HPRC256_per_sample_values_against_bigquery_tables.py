"""Checks that the HPRC256 per-sample TSV reproduces the TSVs that the live HPRC256 BigQuery tables were loaded from.

The per-sample TSV is the data file and row index written by
write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py. For each of its rows, this script rebuilds the row
that each reference TSV below holds for the same (LocusId, Interval), with the functions that wrote the reference TSV,
and compares every column the reference TSV has:

    lps           hprc-lps.unique_trids.per_locus_and_motif.by_population.by_sex.256_samples.tsv.gz, loaded into the
                  live table hprc256_stratified_lps_20260902_143605. Rebuilt from the lps fields with compute_row and
                  compute_histograms of convert_multisample_LPS_table_to_allele_frequency_histograms.py.
    total_length  hprc-total-allele-length.unique_trids.per_locus_and_motif.by_population.by_sex.256_samples.tsv.gz,
                  loaded into hprc256_stratified_total_allele_length_20261016_004909. Rebuilt the same way from the
                  total_length fields. Of several rows for one (LocusId, Interval), its loader kept only the ones with
                  the smallest TRID, and so does this check.
    purity        trgt-hprc.allele_size_purity.stratified.by_population.by_sex.256_samples.tsv.gz, loaded into
                  hprc256_allele_purity_20260521_022709. Rebuilt from the purity fields with format_distribution of
                  compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py.
    methylation   trgt-hprc.methylation.stratified.by_population.by_sex.256_samples.tsv.gz, loaded into
                  hprc256_methylation_20260521_033520. Rebuilt the same way from the methylation fields.

compute_row also returns ShortAllele and HemiAllele Min, Mode, Stdev, Median and NumCalledAlleles columns, which the
reference TSVs predate. Only the columns a reference TSV has are compared.

Some compared columns are in a reference TSV but not in its live table (whose columns are in
bigquery-proxy/global_constants.py): Motif, HemiAllele99thPercentile, HemiAlleleMax and the TRID column. A row that
differs only in those gets its own status and is not counted as a problem. This matters for the LPS TSV: it was written
on 2026-09-01, before the converter restricted HemiAllele* to male samples with a single allele (2026-09-17). Its
HemiAllele* values count every allele of every male sample, and compute_row's count only male samples with one allele,
so the two differ at chrX loci where a male sample has two alleles: in the pseudoautosomal regions, and anywhere for a
male sample genotyped with two chrX alleles.

The fifth live table, hprc256_decomposed_alleles_20260520_210656, was loaded from the TRViz parquet whose allele_data
strings the unique_alleles column copies verbatim. For it, this script recounts each unique_alleles record from the
allele_sequence_row_ids fields: the number of alleles with row id k must equal record k's count.

How it works, with little memory:
1. One pass over each reference TSV writes, per chromosome, each row's (LocusId, Interval), TRID and two 16-byte
   digests: one of its compared columns that the live table holds, and one of those only the reference TSV has.
2. A pool of processes checks one chromosome each. A process reads its chromosome's rows from the data file, starting at
   the chromosome's first row in the row index, rebuilds each row's reference rows and compares their digests with the
   digests of the reference rows of the same (LocusId, Interval).
3. When rows differ, a second pass over the reference TSVs reads the first 1,000 differing rows of each table and
   status (different, or different only in columns the live table lacks), and the script prints their differing
   columns, rebuilding the per-sample rows it reads one at a time through the row index.

The report gives, for each table, the rows compared, equal, different, and different only in columns the live table
lacks, and the rows only in the per-sample TSV or only in the reference TSV. Separately, it lists the (LocusId,
Interval) pairs that a reference TSV holds more than one row for, which come from two VCF records with the same span:
the per-sample TSV keeps the record with the smaller TRID, while a reference TSV without a TRID column holds the rows of
both. Every mismatching (table, LocusId, Interval) is written to --mismatches-tsv.

--spot-check-against-live-tables N queries the 5 live tables with bq for N (LocusId, Interval) pairs of the per-sample
TSV, chosen by a hash of the pair (so the same inputs give the same pairs), and compares the live rows with the
reference TSV rows, and the live allele_data with unique_alleles. Every query filters on the table's clustering columns
and runs with --maximum_bytes_billed=2000000000 --location=us-central1. bq runs as the gcloud account that the
CLOUDSDK_CORE_ACCOUNT environment variable names, or as the active account when it is not set.

Exit code 1 when anything differs, other than in columns the live table lacks or for the (LocusId, Interval) pairs a
reference TSV holds several rows for, or when no row was checked.

Usage:
    python3 check_HPRC256_per_sample_values_against_bigquery_tables.py \\
        --per-sample-tsv example_region.tsv.gz --region 4:93440000-93460000

    CLOUDSDK_CORE_ACCOUNT=<account> python3 check_HPRC256_per_sample_values_against_bigquery_tables.py \\
        --spot-check-against-live-tables 10
"""

import argparse
import collections
import gzip
import hashlib
import heapq
import io
import json
import multiprocessing
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pandas as pd
import pysam
from str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms import compute_histograms, compute_row

# decompose_hprc_alleles.py, which numbers the chromosomes of the decomposed alleles table, is in the parent directory,
# and global_constants.py, which has the live tables' columns, in bigquery-proxy
sys.path.append(str(Path(__file__).resolve().parent.parent))
sys.path.append(str(Path(__file__).resolve().parent.parent.parent / "bigquery-proxy"))

from compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf import (  # noqa: E402
    build_sample_id_to_strata, format_distribution)
from decompose_hprc_alleles import chrom_to_index, parse_trid  # noqa: E402
from global_constants import (  # noqa: E402
    HPRC256_ALLELE_PURITY_BIGQUERY_TABLE_COLUMNS, HPRC256_LPS_STRATIFIED_BIGQUERY_TABLE_COLUMNS,
    HPRC256_METHYLATION_BIGQUERY_TABLE_COLUMNS)
from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import (  # noqa: E402
    CHROMOSOMES_IN_OUTPUT_ORDER, OUTPUT_COLUMNS, PER_SAMPLE_ENTRY_FIELDS, POPULATIONS, get_peak_memory_bytes,
    get_row_index_path, parse_regions, position_is_in_regions)

DEFAULT_INPUT_DIR = Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19"

REFERENCE_TABLES = ["lps", "total_length", "purity", "methylation"]

DEFAULT_REFERENCE_TSV_PATHS = {
    "lps": DEFAULT_INPUT_DIR / "hprc-lps.unique_trids.per_locus_and_motif.by_population.by_sex.256_samples.tsv.gz",
    "total_length": DEFAULT_INPUT_DIR / (
        "hprc-total-allele-length.unique_trids.per_locus_and_motif.by_population.by_sex.256_samples.tsv.gz"),
    "purity": DEFAULT_INPUT_DIR / "trgt-hprc.allele_size_purity.stratified.by_population.by_sex.256_samples.tsv.gz",
    "methylation": DEFAULT_INPUT_DIR / "trgt-hprc.methylation.stratified.by_population.by_sex.256_samples.tsv.gz",
}

# Each reference TSV's (LocusId, Interval) columns, which are also its live table's clustering columns
REFERENCE_KEY_COLUMNS = {
    "lps": ("LocusId", "Interval"),
    "total_length": ("LocusId", "Interval"),
    "purity": ("locus_id", "interval"),
    "methylation": ("locus_id", "interval"),
}

# The TRID column each reference TSV's loader uses to keep one row per (LocusId, Interval), when the TSV has it
TRID_COLUMNS = {"lps": "TRID", "total_length": "TRID", "purity": "trid", "methylation": "trid"}

# The unstratified distribution column of the purity script's two outputs; a stratum's column adds "__{stratum}"
DISTRIBUTION_COLUMN_PREFIXES = {
    "purity": "AlleleSizeAndPurityDistribution",
    "methylation": "AlleleSizeAndMethylationDistribution",
}

# The columns each reference TSV's live table holds, with their BigQuery types (the total-length table has the LPS
# table's schema). A reference TSV can have more columns (e.g. Motif and HemiAllele*), whose differences are reported
# apart.
LIVE_TABLE_COLUMN_TYPES = {
    "lps": {column["name"]: column["type"] for column in HPRC256_LPS_STRATIFIED_BIGQUERY_TABLE_COLUMNS},
    "total_length": {column["name"]: column["type"] for column in HPRC256_LPS_STRATIFIED_BIGQUERY_TABLE_COLUMNS},
    "purity": {column["name"]: column["type"] for column in HPRC256_ALLELE_PURITY_BIGQUERY_TABLE_COLUMNS},
    "methylation": {column["name"]: column["type"] for column in HPRC256_METHYLATION_BIGQUERY_TABLE_COLUMNS},
}

DECOMPOSED_ALLELES_TABLE = "decomposed_alleles"

LIVE_TABLE_IDS = {
    "lps": "hprc256_stratified_lps_20260902_143605",
    "total_length": "hprc256_stratified_total_allele_length_20261016_004909",
    "purity": "hprc256_allele_purity_20260521_022709",
    "methylation": "hprc256_methylation_20260521_033520",
    DECOMPOSED_ALLELES_TABLE: "hprc256_decomposed_alleles_20260520_210656",
}

BIGQUERY_PROJECT = "cmg-analysis"
BIGQUERY_DATASET = "tandem_repeat_explorer"
BIGQUERY_LOCATION = "us-central1"

# BigQuery refuses a query whose pre-run estimate of bytes processed exceeds this cap. On 2026-12-02, dry runs of one
# spot-check query per live table estimated upper bounds of 62 to 75 MB, which already account for clustering (and,
# for the decomposed alleles table, for the chrom_index partition), so this cap leaves room for keys whose clusters hold
# more data, such as large variation clusters.
BIGQUERY_MAXIMUM_BYTES_BILLED = 2_000_000_000

SEX_CHROMOSOMES_TO_SEX = {"XX": "female", "XY": "male"}

DIGEST_SIZE_IN_BYTES = 16

MAX_DIFFERING_ROWS_TO_PRINT_PER_TABLE_AND_STATUS = 1000

# How many rows whose unique_alleles counts differ get their problem printed, over all chromosomes
MAX_UNIQUE_ALLELES_PROBLEMS_TO_PRINT = 20

PRINTED_VALUE_MAX_LENGTH = 300

MISMATCHES_TSV_COLUMNS = ["table", "LocusId", "Interval", "status", "reference_tsv_has_several_rows_for_this_pair"]

# Statuses of a (table, LocusId, Interval)
EQUAL = "equal"
DIFFERENT = "different"
DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS = "different_only_in_columns_the_live_table_lacks"
ONLY_IN_PER_SAMPLE_TSV = "only_in_per_sample_tsv"
ONLY_IN_REFERENCE_TSV = "only_in_reference_tsv"
UNIQUE_ALLELES_COUNTS_DIFFER = "unique_alleles_counts_differ"

# The statuses whose first rows get their differing columns printed
DIFFERING_STATUSES = [DIFFERENT, DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS]


def compute_digest_of_values(values):
    """Returns a 16-byte digest of a list of column values (strings)."""
    return hashlib.blake2b("\t".join(values).encode(), digest_size=DIGEST_SIZE_IN_BYTES).digest()


def compute_row_digest(values_of_columns_the_live_table_holds, values_of_columns_only_in_the_reference_tsv):
    """Returns a row's 32-byte digest: the digest of the compared columns its live table holds, then the digest of the
    compared columns only the reference TSV has."""
    return compute_digest_of_values(values_of_columns_the_live_table_holds) + compute_digest_of_values(
        values_of_columns_only_in_the_reference_tsv)


def parse_interval(interval):
    """Splits an interval like "4:93448783-93448949" into ("4", 93448783)."""
    chrom, _, span = interval.partition(":")
    return chrom, int(span.split("-", 1)[0])


def choose_chromosomes_in_scope(requested_chromosomes, regions_by_chrom):
    """Returns the chromosomes to check, in output order.

    Args:
        requested_chromosomes (list): chromosomes without "chr", or None for 1 to 22, X, Y and M.
        regions_by_chrom (dict): chrom -> regions. When not empty, only chromosomes with a region are checked.
    """
    for chrom in list(requested_chromosomes or []) + list(regions_by_chrom):
        if chrom not in CHROMOSOMES_IN_OUTPUT_ORDER:
            raise ValueError(f"Chromosome {chrom!r} isn't one of 1 to 22, X, Y, M")
    chromosomes = [chrom for chrom in CHROMOSOMES_IN_OUTPUT_ORDER
                   if not requested_chromosomes or chrom in requested_chromosomes]
    if regions_by_chrom:
        chromosomes = [chrom for chrom in chromosomes if chrom in regions_by_chrom]
    if not chromosomes:
        raise ValueError("No chromosome is left to check")
    return chromosomes


def read_reference_tsv_header(reference_tsv_path):
    """Returns the column names of a gzipped reference TSV."""
    with gzip.open(reference_tsv_path, "rt") as f:
        return f.readline().rstrip("\n").split("\t")


def get_compared_columns(table, header):
    """Returns the columns of a reference TSV that are compared: all but its (LocusId, Interval) columns.

    Returns:
        tuple: (the compared columns its live table holds, the compared columns only the reference TSV has), each in
        the reference TSV's order.
    """
    key_columns = REFERENCE_KEY_COLUMNS[table]
    missing_key_columns = [column for column in key_columns if column not in header]
    if missing_key_columns:
        raise ValueError(f"The {table} reference TSV has no {', '.join(missing_key_columns)} column")
    compared_columns = [column for column in header if column not in key_columns]
    return ([column for column in compared_columns if column in LIVE_TABLE_COLUMN_TYPES[table]],
            [column for column in compared_columns if column not in LIVE_TABLE_COLUMN_TYPES[table]])


def write_reference_digests_by_chromosome(table, reference_tsv_path, chromosomes, regions_by_chrom, output_dir):
    """Reads a reference TSV once, and writes the digests of its rows in the checked chromosomes and regions.

    Each chromosome's file, output_dir / f"{table}.{chrom}.digests.tsv.gz", has one line per row: LocusId, Interval,
    TRID (empty when the TSV has no TRID column) and the hex of the row's compute_row_digest.

    Args:
        table (str): one of REFERENCE_TABLES.
        reference_tsv_path (Path): the gzipped reference TSV.
        chromosomes (list): the checked chromosomes, without "chr".
        regions_by_chrom (dict): chrom -> (start, end) regions; a row is kept when its Interval's start lies in one.
            Empty to keep whole chromosomes.
        output_dir (Path): where to write the files.

    Returns:
        tuple: (table, {chrom: digest file path}, number of rows in the checked chromosomes and regions)
    """
    digest_paths = {chrom: output_dir / f"{table}.{chrom}.digests.tsv.gz" for chrom in chromosomes}
    digest_files = {chrom: gzip.open(path, "wt", compresslevel=1) for chrom, path in digest_paths.items()}
    rows_read = rows_in_scope = 0
    try:
        with gzip.open(reference_tsv_path, "rt") as f:
            header = f.readline().rstrip("\n").split("\t")
            locus_id_index, interval_index = (header.index(column) for column in REFERENCE_KEY_COLUMNS[table])
            trid_index = header.index(TRID_COLUMNS[table]) if TRID_COLUMNS[table] in header else None
            indexes_of_columns_the_live_table_holds, indexes_of_columns_only_in_the_reference_tsv = (
                [header.index(column) for column in columns] for columns in get_compared_columns(table, header))
            for line in f:
                rows_read += 1
                interval = line.split("\t", interval_index + 1)[interval_index]
                chrom, start = parse_interval(interval)
                if chrom not in digest_files or (
                        regions_by_chrom and not position_is_in_regions(start, regions_by_chrom[chrom])):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != len(header):
                    raise ValueError(f"{reference_tsv_path} has a row with {len(fields)} columns instead of "
                                     f"{len(header)}: {line[:200]}")
                rows_in_scope += 1
                trid = fields[trid_index] if trid_index is not None else ""
                digest = compute_row_digest([fields[i] for i in indexes_of_columns_the_live_table_holds],
                                            [fields[i] for i in indexes_of_columns_only_in_the_reference_tsv])
                digest_files[chrom].write(f"{fields[locus_id_index]}\t{interval}\t{trid}\t{digest.hex()}\n")
    finally:
        for digest_file in digest_files.values():
            digest_file.close()
    print(f"Read {rows_read:,d} rows of {reference_tsv_path.name}, {rows_in_scope:,d} of them in the checked "
          f"chromosomes and regions", flush=True)
    return table, digest_paths, rows_in_scope


def get_digests_as_tuple(digests):
    """Returns the digests of one table's reference rows for a key, stored as None, one digest or a tuple, as a
    tuple."""
    if digests is None:
        return ()
    return digests if isinstance(digests, tuple) else (digests,)


def load_reference_digests_of_chromosome(digest_path_by_table, tables_with_trid_column):
    """Loads one chromosome's reference digests.

    For a table with a TRID column, only the rows with the smallest TRID of their (LocusId, Interval) are kept, as its
    loader keeps them (bigquery-proxy/bigquery_loader_utils.py scan_for_smallest_trid).

    Args:
        digest_path_by_table (dict): table -> the chromosome's digest file written by
            write_reference_digests_by_chromosome.
        tables_with_trid_column (set): the tables whose reference TSV has a TRID column.

    Returns:
        tuple: ({"LocusId\\tInterval": [one entry per table in REFERENCE_TABLES order: None, a digest, or a tuple of
        digests when the loaded table holds several rows for the key]}, set of the keys that a reference TSV holds more
        than one row for)
    """
    digests_by_key = {}
    keys_with_several_reference_rows = set()
    for table_index, table in enumerate(REFERENCE_TABLES):
        smallest_trid_by_key = {}
        with gzip.open(digest_path_by_table[table], "rt") as f:
            for line in f:
                key, trid, digest_hex = line.rstrip("\n").rsplit("\t", 2)
                digest = bytes.fromhex(digest_hex)
                entry = digests_by_key.get(key)
                if entry is None:
                    entry = digests_by_key[key] = [None] * len(REFERENCE_TABLES)
                if entry[table_index] is None:
                    entry[table_index] = digest
                    if table in tables_with_trid_column:
                        smallest_trid_by_key[key] = trid
                    continue

                keys_with_several_reference_rows.add(key)
                if table in tables_with_trid_column:
                    if trid > smallest_trid_by_key[key]:
                        continue
                    if trid < smallest_trid_by_key[key]:
                        smallest_trid_by_key[key] = trid
                        entry[table_index] = digest
                        continue
                entry[table_index] = get_digests_as_tuple(entry[table_index]) + (digest,)
    return digests_by_key, keys_with_several_reference_rows


def read_sample_ids_from_per_sample_tsv_header(data_file_path):
    """Returns the sample ids in code order from the data file's header lines, checking its column names."""
    sample_ids = None
    with gzip.open(data_file_path, "rt") as f:
        for line in f:
            if line.startswith("##HPRC256_sample_ids_in_code_order="):
                sample_ids = line.rstrip("\n").split("=", 1)[1].split(",")
            elif line.startswith("##"):
                continue
            elif line.startswith("#"):
                columns = line[1:].rstrip("\n").split("\t")
                if columns != OUTPUT_COLUMNS:
                    raise ValueError(f"{data_file_path} has columns {columns}, expected {OUTPUT_COLUMNS}")
                break
            else:
                raise ValueError(f"{data_file_path} has no #chrom column header line")
    if not sample_ids:
        raise ValueError(f"{data_file_path} has no ##HPRC256_sample_ids_in_code_order= header line")
    return sample_ids


def read_first_data_row(data_file_path):
    """Returns the first row of the data file after its header lines, or None if it has no rows."""
    with gzip.open(data_file_path, "rt") as f:
        for line in f:
            if not line.startswith("#"):
                return line
    return None


def read_first_row_byte_offset_and_row_count_by_chromosome(row_index_path, data_file_name, sample_ids):
    """Returns {chrom: (byte offset of its first row in the data file, number of its rows)} from the row index.

    Raises:
        ValueError: if the row index's header lines name other samples or another data file.
    """
    first_row_byte_offset_by_chrom = {}
    row_count_by_chrom = collections.Counter()
    with gzip.open(row_index_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                if line.startswith("##HPRC256_sample_ids_in_code_order=") and \
                        line.rstrip("\n").split("=", 1)[1].split(",") != sample_ids:
                    raise ValueError(f"{row_index_path} lists other samples than the data file")
                if line.startswith("##data_file=") and line.rstrip("\n").split("=", 1)[1] != data_file_name:
                    raise ValueError(f"{row_index_path} is the row index of {line.rstrip().split('=', 1)[1]}, not "
                                     f"{data_file_name}")
                continue
            chrom = line[:line.index("\t")]
            row_byte_offset = int(line.rsplit("\t", 2)[1])
            row_count_by_chrom[chrom] += 1
            if chrom not in first_row_byte_offset_by_chrom or row_byte_offset < first_row_byte_offset_by_chrom[chrom]:
                first_row_byte_offset_by_chrom[chrom] = row_byte_offset
    return {chrom: (first_row_byte_offset_by_chrom[chrom], row_count_by_chrom[chrom])
            for chrom in first_row_byte_offset_by_chrom}


def parse_per_sample_row(line, sample_count):
    """Splits a data row of the per-sample TSV into its columns, and its per-sample entries into their fields.

    Returns:
        dict: the OUTPUT_COLUMNS values, with start_0based as an int, plus "entry_fields": {field name in
        PER_SAMPLE_ENTRY_FIELDS: tuple of each sample's value in code order}.

    Raises:
        ValueError: if the row doesn't have the expected columns, entries or entry fields.
    """
    columns = line.rstrip("\n").split("\t")
    if len(columns) != len(OUTPUT_COLUMNS):
        raise ValueError(f"A per-sample TSV row has {len(columns)} columns instead of {len(OUTPUT_COLUMNS)}: "
                         f"{line[:200]}")
    row = dict(zip(OUTPUT_COLUMNS, columns))
    if row["interval"] != f"{row['chrom']}:{row['start_0based']}-{row['end_1based']}":
        raise ValueError(f"The row of {row['LocusId']} has interval {row['interval']} but chrom, start and end "
                         f"{row['chrom']}, {row['start_0based']}, {row['end_1based']}")
    row["start_0based"] = int(row["start_0based"])
    entries = [entry.split("|") for entry in row.pop("per_sample_entries").split(";")]
    if len(entries) != sample_count or any(len(entry) != len(PER_SAMPLE_ENTRY_FIELDS) for entry in entries):
        raise ValueError(f"The row of {row['LocusId']} {row['interval']} doesn't have {sample_count} entries of "
                         f"{len(PER_SAMPLE_ENTRY_FIELDS)} fields")
    row["entry_fields"] = dict(zip(PER_SAMPLE_ENTRY_FIELDS, zip(*entries)))
    return row


def check_sample_codes_populations_and_sexes(codes, populations, sex_chromosomes):
    """Raises ValueError unless the codes are 00, 01, ... in order, and each population and sex is a known one."""
    if list(codes) != [f"{i:02x}" for i in range(len(codes))]:
        raise ValueError(f"The sample codes aren't 00, 01, ... in order: {codes[:5]}...")
    if set(populations) - POPULATIONS:
        raise ValueError(f"Unexpected populations: {sorted(set(populations) - POPULATIONS)}")
    if set(sex_chromosomes) - set(SEX_CHROMOSOMES_TO_SEX):
        raise ValueError(f"Unexpected sexes: {sorted(set(sex_chromosomes) - set(SEX_CHROMOSOMES_TO_SEX))}")


def build_strata(sample_ids, populations, sex_chromosomes):
    """Returns the sample strata of the two scripts that wrote the reference TSVs, run with --stratify-by-population
    and --stratify-by-sex.

    Args:
        sample_ids (list): sample ids in code order.
        populations (list): each sample's population.
        sex_chromosomes (list): each sample's "XX" or "XY".

    Returns:
        dict: "sample_id_to_sex" (sample id -> "female" or "male"), and for "converter" (the LPS converter) and
        "purity_script" each, a (sample id -> list of strata, sorted stratum labels) tuple.
    """
    sexes = [SEX_CHROMOSOMES_TO_SEX[value] for value in sex_chromosomes]

    # As main() of convert_multisample_LPS_table_to_allele_frequency_histograms.py builds them: each sample's Pop_Sex
    # cell plus its population and its sex
    converter_sample_id_to_strata = {
        sample_id: [f"{population}_{sex}", population, sex]
        for sample_id, population, sex in zip(sample_ids, populations, sexes)}
    converter_strata_labels = sorted({label for labels in converter_sample_id_to_strata.values() for label in labels})

    purity_sample_id_to_strata = build_sample_id_to_strata(
        pd.DataFrame({"SampleId": sample_ids, "Population": populations, "Sex": sexes}), sample_ids,
        stratify_by_population=True, stratify_by_sex=True)
    purity_strata_labels = sorted({label for labels in purity_sample_id_to_strata.values() for label in labels})

    return {
        "sample_id_to_sex": dict(zip(sample_ids, sexes)),
        "converter": (converter_sample_id_to_strata, converter_strata_labels),
        "purity_script": (purity_sample_id_to_strata, purity_strata_labels),
    }


def rebuild_allele_size_table_row(locus_id, interval, vc, trid, cells, sample_ids, strata):
    """Returns the row convert_multisample_LPS_table_to_allele_frequency_histograms.py writes for a LocusId whose
    input table row has these cells, or None if it writes no row.

    The loop over the cells repeats the one in that script's main(), which is not a function of its own.

    Args:
        locus_id (str): e.g. "4-93448788-93448861-CCCTT". Its motif is the motif of the input table row.
        interval (str): the record's interval.
        vc (str): the record's variation cluster span, or "".
        trid (str): the record's TRID.
        cells (tuple): each sample's cell (e.g. "9,15", "85", "15,.", "."), in the order of sample_ids, or "" for every
            sample when the LocusId has no input table row in this record.
        sample_ids (list): sample ids in code order.
        strata (dict): from build_strata.

    Returns:
        dict: column name -> the string the converter writes, or None.

    Raises:
        ValueError: if a cell isn't a list of integers and "." values.
    """
    if all(cell == "" for cell in cells):
        return None
    sample_id_to_strata, strata_labels = strata["converter"]

    alleles = []
    alleles_by_sample_id = collections.defaultdict(list)
    partially_called_sample_ids = set()
    stratum_alleles = collections.defaultdict(list)
    stratum_alleles_by_sample_id = collections.defaultdict(lambda: collections.defaultdict(list))
    for sample_id, allele_sizes in zip(sample_ids, cells):
        if allele_sizes == ".":
            continue
        for allele_size in allele_sizes.split(","):
            if allele_size == ".":
                partially_called_sample_ids.add(sample_id)
                continue
            try:
                allele_size = int(allele_size)
            except ValueError:
                raise ValueError(f"Expected an integer allele size, got {allele_size!r} for {sample_id} at {locus_id} "
                                 f"{interval}")
            alleles.append(allele_size)
            alleles_by_sample_id[sample_id].append(allele_size)
            for stratum in sample_id_to_strata[sample_id]:
                stratum_alleles[stratum].append(allele_size)
                stratum_alleles_by_sample_id[stratum][sample_id].append(allele_size)

    row = compute_row(locus_id, locus_id.rsplit("-", 1)[1], alleles, alleles_by_sample_id, interval=interval, vc=vc,
                      trid=trid, sample_id_to_sex=strata["sample_id_to_sex"],
                      partially_called_sample_ids=partially_called_sample_ids)
    if row is None:
        return None
    for label in strata_labels:
        allele_histogram, biallelic_histogram = compute_histograms(
            stratum_alleles.get(label, []), stratum_alleles_by_sample_id.get(label, {}), partially_called_sample_ids)
        row[f"AlleleSizeHistogram__{label}"] = allele_histogram
        row[f"BiallelicHistogram__{label}"] = biallelic_histogram
    return {column: str(value) for column, value in row.items()}


def rebuild_distribution_row(vc, trid, cell_fields, sample_ids, strata, column_prefix):
    """Returns the row compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py writes for a LocusId
    whose samples have these purity or methylation cells, or None if it writes no row.

    Args:
        vc (str): the record's variation cluster span, or "".
        trid (str): the record's TRID, for the trid column that the script writes today (the reference TSVs the live
            tables were loaded from predate it).
        cell_fields (tuple): each sample's cells, e.g. "17/0.92,89/0.4", or "" when it has none.
        sample_ids (list): sample ids in code order.
        strata (dict): from build_strata.
        column_prefix (str): "AlleleSizeAndPurityDistribution" or "AlleleSizeAndMethylationDistribution".

    Returns:
        dict: column name -> value, for "vc", "trid" and the distribution of each stratum, or None when every
        distribution is empty.
    """
    sample_id_to_strata, strata_labels = strata["purity_script"]
    counters = collections.defaultdict(collections.Counter)
    for sample_id, cell_field in zip(sample_ids, cell_fields):
        if not cell_field:
            continue
        sample_strata = sample_id_to_strata[sample_id]
        for cell in cell_field.split(","):
            repeat_count, _, binned_value = cell.partition("/")
            cell_key = (int(repeat_count), float(binned_value))
            for stratum in sample_strata:
                counters[stratum][cell_key] += 1

    values = [format_distribution(counters.get(label, collections.Counter())) for label in strata_labels]
    if not any(values):
        return None
    row = {"vc": vc, "trid": trid}
    for label, value in zip(strata_labels, values):
        row[f"{column_prefix}__{label}" if label else column_prefix] = value
    return row


def rebuild_reference_rows(row, sample_ids, strata):
    """Returns {table: the rebuilt reference row, or None} for one parsed per-sample TSV row."""
    entry_fields = row["entry_fields"]
    return {
        "lps": rebuild_allele_size_table_row(row["LocusId"], row["interval"], row["vc"], row["trid"],
                                             entry_fields["lps"], sample_ids, strata),
        "total_length": rebuild_allele_size_table_row(row["LocusId"], row["interval"], row["vc"], row["trid"],
                                                      entry_fields["total_length"], sample_ids, strata),
        "purity": rebuild_distribution_row(row["vc"], row["trid"], entry_fields["purity"], sample_ids, strata,
                                           DISTRIBUTION_COLUMN_PREFIXES["purity"]),
        "methylation": rebuild_distribution_row(row["vc"], row["trid"], entry_fields["methylation"], sample_ids, strata,
                                                DISTRIBUTION_COLUMN_PREFIXES["methylation"]),
    }


def get_values_of_compared_columns(table, rebuilt_row, compared_columns):
    """Returns the rebuilt row's values of the compared columns, in the reference TSV's column order."""
    missing_columns = [column for column in compared_columns if column not in rebuilt_row]
    if missing_columns:
        raise ValueError(f"The {table} reference TSV has columns that can't be rebuilt: {missing_columns[:5]}")
    return [rebuilt_row[column] for column in compared_columns]


def recount_unique_alleles_records(unique_alleles, row_id_fields):
    """Recounts each unique_alleles record from the samples' allele_sequence_row_ids fields.

    Args:
        unique_alleles (str): "seq|composition|count|isRef[|skipReason]" records joined by ";", or "".
        row_id_fields (tuple): each sample's allele_sequence_row_ids, e.g. "3,0", "1,.", "." or "".

    Returns:
        str: a description of the first problem found, or None when, for every record k, the number of alleles with
        row id k equals record k's count (and every field is empty when unique_alleles is).
    """
    if not unique_alleles:
        return None if not any(row_id_fields) else "allele_sequence_row_ids are filled in, but unique_alleles is empty"

    expected_counts = [int(record.split("|", 3)[2]) for record in unique_alleles.split(";")]
    observed_counts = [0] * len(expected_counts)
    for row_ids in row_id_fields:
        for row_id in row_ids.split(","):
            if row_id == ".":
                continue
            if not row_id.isdigit() or int(row_id) >= len(expected_counts):
                return f"allele_sequence_row_ids {row_ids!r} names no record of the {len(expected_counts)} records"
            observed_counts[int(row_id)] += 1
    if observed_counts != expected_counts:
        return f"allele counts from the row ids {observed_counts[:10]} differ from the records' counts " \
               f"{expected_counts[:10]}"
    return None


def get_status(rebuilt_digest, reference_digests):
    """Returns the status of one table for one (LocusId, Interval), or None when neither side has a row.

    Args:
        rebuilt_digest (bytes): compute_row_digest of the rebuilt row, or None when the per-sample TSV row gives no row.
        reference_digests (tuple): compute_row_digest of each loaded reference row. When there are several, matching
            any one of them is enough.
    """
    if rebuilt_digest is None:
        return ONLY_IN_REFERENCE_TSV if reference_digests else None
    if not reference_digests:
        return ONLY_IN_PER_SAMPLE_TSV
    if rebuilt_digest in reference_digests:
        return EQUAL
    if rebuilt_digest[:DIGEST_SIZE_IN_BYTES] in {digest[:DIGEST_SIZE_IN_BYTES] for digest in reference_digests}:
        return DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS
    return DIFFERENT


def iterate_data_rows_of_chromosome(data_file_path, first_row_byte_offset, chrom):
    """Yields the data rows of one chromosome, reading the data file from that chromosome's first row's gzip member.

    The rows of a chromosome are consecutive, so reading stops at the first row of another chromosome.
    """
    with open(data_file_path, "rb") as raw_file:
        raw_file.seek(first_row_byte_offset)
        with gzip.GzipFile(fileobj=raw_file, mode="rb") as gzip_file:
            for line in io.TextIOWrapper(gzip_file, encoding="utf-8"):
                if line[:line.index("\t")] != chrom:
                    return
                yield line


def check_rows_of_chromosome(chrom, data_file_path, first_row_byte_offset, row_count_in_row_index, regions,
                             digest_path_by_table, compared_columns_by_table, tables_with_trid_column, sample_ids,
                             populations, sex_chromosomes, mismatches_chunk_path, spot_check_count):
    """Compares one chromosome's per-sample TSV rows with the reference TSV rows of that chromosome.

    Args:
        chrom (str): chromosome without "chr".
        data_file_path (Path): the per-sample TSV data file.
        first_row_byte_offset (int): where the chromosome's first row starts in the data file, or None if the data
            file has no rows on it.
        row_count_in_row_index (int): how many rows the row index lists on this chromosome.
        regions (list): (start, end) regions; only rows whose start_0based lies in one are checked. Empty to check
            the whole chromosome.
        digest_path_by_table (dict): table -> the chromosome's reference digest file.
        compared_columns_by_table (dict): table -> the get_compared_columns tuple of its reference TSV.
        tables_with_trid_column (set): the tables whose reference TSV has a TRID column.
        sample_ids (list): sample ids in code order.
        populations (list): each sample's population, in code order.
        sex_chromosomes (list): each sample's "XX" or "XY", in code order.
        mismatches_chunk_path (Path): each mismatching (table, LocusId, Interval) is written here, with
            MISMATCHES_TSV_COLUMNS and no header.
        spot_check_count (int): how many spot-check candidates to return.

    Returns:
        dict: the counts and examples of the chromosome (see the code).

    Raises:
        ValueError: if a row is malformed, the rows aren't sorted or unique, or the number of rows read differs from
            the row index.
    """
    start_time = time.time()
    digests_by_key, keys_with_several_reference_rows = load_reference_digests_of_chromosome(
        digest_path_by_table, tables_with_trid_column)
    strata = build_strata(sample_ids, populations, sex_chromosomes)
    expected_codes = tuple(f"{i:02x}" for i in range(len(sample_ids)))
    expected_populations = tuple(populations)
    expected_sex_chromosomes = tuple(sex_chromosomes)

    status_counts = {table: collections.Counter() for table in REFERENCE_TABLES}
    first_differing_keys = {table: {status: [] for status in DIFFERING_STATUSES} for table in REFERENCE_TABLES}
    keys_with_several_reference_rows_and_their_statuses = []
    unique_alleles_counts = collections.Counter()
    unique_alleles_problems = []
    spot_check_candidates_heap = []
    rows_read = rows_checked = 0

    with open(mismatches_chunk_path, "wt") as mismatches_file:
        def record_statuses(key, statuses):
            """Counts the statuses of a (LocusId, Interval) and writes its mismatches."""
            has_several_reference_rows = key in keys_with_several_reference_rows
            if has_several_reference_rows:
                keys_with_several_reference_rows_and_their_statuses.append((key, statuses))
            for table, status in statuses.items():
                if status is None:
                    continue
                if not has_several_reference_rows:
                    status_counts[table][status] += 1
                if status != EQUAL:
                    mismatches_file.write(f"{table}\t{key}\t{status}\t{has_several_reference_rows}\n")
                if status in DIFFERING_STATUSES and not has_several_reference_rows and \
                        len(first_differing_keys[table][status]) < MAX_DIFFERING_ROWS_TO_PRINT_PER_TABLE_AND_STATUS:
                    first_differing_keys[table][status].append(key)

        if first_row_byte_offset is not None:
            previous_start = None
            keys_at_previous_start = set()
            for line in iterate_data_rows_of_chromosome(data_file_path, first_row_byte_offset, chrom):
                rows_read += 1
                row = parse_per_sample_row(line, len(sample_ids))
                if previous_start is not None and row["start_0based"] < previous_start:
                    raise ValueError(f"Chromosome {chrom} rows aren't sorted: {row['interval']} comes after start "
                                     f"{previous_start}")
                key = f"{row['LocusId']}\t{row['interval']}"
                if row["start_0based"] != previous_start:
                    keys_at_previous_start = set()
                if key in keys_at_previous_start:
                    raise ValueError(f"The per-sample TSV has two rows for {row['LocusId']} {row['interval']}")
                keys_at_previous_start.add(key)
                previous_start = row["start_0based"]
                if regions and not position_is_in_regions(row["start_0based"], regions):
                    continue
                rows_checked += 1

                entry_fields = row["entry_fields"]
                if (entry_fields["code"], entry_fields["population"], entry_fields["sex"]) != (
                        expected_codes, expected_populations, expected_sex_chromosomes):
                    raise ValueError(f"The row of {row['LocusId']} {row['interval']} has other sample codes, "
                                     f"populations or sexes than the data file's first row")

                rebuilt_rows = rebuild_reference_rows(row, sample_ids, strata)
                reference_entry = digests_by_key.pop(key, None)
                statuses = {}
                for table_index, table in enumerate(REFERENCE_TABLES):
                    rebuilt_digest = None if rebuilt_rows[table] is None else compute_row_digest(*(
                        get_values_of_compared_columns(table, rebuilt_rows[table], columns)
                        for columns in compared_columns_by_table[table]))
                    statuses[table] = get_status(
                        rebuilt_digest, get_digests_as_tuple(reference_entry[table_index] if reference_entry else None))
                record_statuses(key, statuses)

                problem = recount_unique_alleles_records(row["unique_alleles"], entry_fields["allele_sequence_row_ids"])
                unique_alleles_counts["rows_with_unique_alleles" if row["unique_alleles"]
                                      else "rows_without_unique_alleles"] += 1
                if problem:
                    unique_alleles_counts["rows_whose_counts_differ"] += 1
                    mismatches_file.write(f"{DECOMPOSED_ALLELES_TABLE}\t{key}\t{UNIQUE_ALLELES_COUNTS_DIFFER}\tFalse\n")
                    if len(unique_alleles_problems) < MAX_UNIQUE_ALLELES_PROBLEMS_TO_PRINT:
                        unique_alleles_problems.append(f"{row['LocusId']} {row['interval']}: {problem}")

                if spot_check_count:
                    # Keep the spot_check_count rows whose keys have the smallest hashes
                    rank = int.from_bytes(hashlib.blake2b(key.encode(), digest_size=8).digest(), "big")
                    heapq.heappush(spot_check_candidates_heap, (-rank, key, row["unique_alleles"]))
                    if len(spot_check_candidates_heap) > spot_check_count:
                        heapq.heappop(spot_check_candidates_heap)

        if rows_read != row_count_in_row_index:
            raise ValueError(f"Read {rows_read:,d} rows of chromosome {chrom} from the data file, but the row index "
                             f"lists {row_count_in_row_index:,d}")

        # The reference rows that no per-sample TSV row has the key of
        for key, reference_entry in digests_by_key.items():
            record_statuses(key, {table: ONLY_IN_REFERENCE_TSV if reference_entry[table_index] is not None else None
                                  for table_index, table in enumerate(REFERENCE_TABLES)})

    seconds = round(time.time() - start_time)
    print(f"Chromosome {chrom}: checked {rows_checked:,d} of {rows_read:,d} rows in {seconds:,d} seconds", flush=True)
    return {
        "chrom": chrom,
        "rows_read": rows_read,
        "rows_checked": rows_checked,
        "status_counts": status_counts,
        "first_differing_keys": first_differing_keys,
        "keys_with_several_reference_rows_and_their_statuses": keys_with_several_reference_rows_and_their_statuses,
        "unique_alleles_counts": unique_alleles_counts,
        "unique_alleles_problems": unique_alleles_problems,
        "spot_check_candidates": [(-negative_rank, key, unique_alleles)
                                  for negative_rank, key, unique_alleles in spot_check_candidates_heap],
        "peak_memory_bytes": get_peak_memory_bytes(),
        "seconds": seconds,
    }


def read_reference_rows_of_keys(table, reference_tsv_path, keys):
    """Returns {"LocusId\\tInterval": [row as a column -> value dict, ...]} for the reference TSV rows of these keys."""
    rows_by_key = collections.defaultdict(list)
    with gzip.open(reference_tsv_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        locus_id_index, interval_index = (header.index(column) for column in REFERENCE_KEY_COLUMNS[table])
        last_key_index = max(locus_id_index, interval_index)
        for line in f:
            fields = line.split("\t", last_key_index + 1)
            key = f"{fields[locus_id_index]}\t{fields[interval_index]}"
            if key in keys:
                rows_by_key[key].append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return dict(rows_by_key)


def keep_reference_rows_the_loader_kept(table, rows):
    """Returns the rows a loader kept of a table's reference rows for one key: those with the smallest TRID, when the
    TSV has a TRID column, else all of them."""
    trid_column = TRID_COLUMNS[table]
    if not rows or trid_column not in rows[0]:
        return rows
    smallest_trid = min(row[trid_column] for row in rows)
    return [row for row in rows if row[trid_column] == smallest_trid]


def iterate_per_sample_rows_of_locus_id(data_file, row_index, locus_id):
    """Yields (interval, row line) for each per-sample TSV row of a LocusId, read the way the lookup service reads
    them: the row index lines at the LocusId's first base whose LocusId matches, then each line's gzip member of the
    data file.

    Args:
        data_file (file): the data file, opened in binary mode.
        row_index (pysam.TabixFile): the row index.
        locus_id (str): e.g. "4-93448788-93448861-CCCTT".

    Raises:
        ValueError: if a row index line points to the row of another LocusId or interval.
    """
    chrom, locus_start, _, _ = parse_trid(locus_id)
    if chrom not in row_index.contigs:
        return
    for index_line in row_index.fetch(chrom, locus_start, locus_start + 1):
        index_fields = index_line.split("\t")
        if index_fields[3] != locus_id:
            continue
        data_file.seek(int(index_fields[5]))
        line = gzip.decompress(data_file.read(int(index_fields[6]))).decode()
        row_locus_id, row_interval = line.split("\t", 5)[3:5]
        if row_locus_id != locus_id or row_interval != index_fields[4]:
            raise ValueError(f"The row index line {index_line!r} points to the row of {row_locus_id} {row_interval}")
        yield index_fields[4], line


def read_per_sample_row_of_key(data_file, row_index, key):
    """Returns the per-sample TSV row line of a "LocusId\\tInterval" key, read through the row index, or None if the
    row index has no row for it.

    Args:
        data_file (file): the data file, opened in binary mode.
        row_index (pysam.TabixFile): the row index.
        key (str): "LocusId\\tInterval".
    """
    locus_id, interval = key.split("\t")
    return next((line for row_interval, line in iterate_per_sample_rows_of_locus_id(data_file, row_index, locus_id)
                 if row_interval == interval), None)


def truncate_value(value):
    """Returns a value shortened for printing."""
    return value if len(value) <= PRINTED_VALUE_MAX_LENGTH else value[:PRINTED_VALUE_MAX_LENGTH] + "..."


def print_differing_columns_of_first_differing_rows(table, keys, reference_rows_by_key, data_file, row_index,
                                                     compared_columns, sample_ids, strata):
    """Prints the differing columns of each differing row, then how many rows each column differs in.

    The per-sample TSV rows are read and rebuilt one at a time, since some are megabytes long.

    Args:
        table (str): one of REFERENCE_TABLES.
        keys (list): the "LocusId\\tInterval" keys of the differing rows.
        reference_rows_by_key (dict): key -> the table's reference TSV rows (as dicts) of the key.
        data_file (file): the per-sample TSV data file, opened in binary mode.
        row_index (pysam.TabixFile): its row index.
        compared_columns (tuple): the get_compared_columns tuple of the table's reference TSV.
        sample_ids (list): sample ids in code order.
        strata (dict): from build_strata.
    """
    compared_columns = compared_columns[0] + compared_columns[1]
    differing_row_count_by_column = collections.Counter()
    for key in keys:
        reference_rows = keep_reference_rows_the_loader_kept(table, reference_rows_by_key.get(key, []))
        line = read_per_sample_row_of_key(data_file, row_index, key)
        if line is None or not reference_rows:
            print(f"    {key.replace(chr(9), ' ')}: couldn't read its per-sample TSV row or reference TSV row")
            continue
        row = parse_per_sample_row(line, len(sample_ids))
        rebuilt_row = rebuild_reference_rows(row, sample_ids, strata)[table]
        rebuilt_values = get_values_of_compared_columns(table, rebuilt_row, compared_columns)
        reference_row = reference_rows[0]
        differing_columns = [column for column, rebuilt_value in zip(compared_columns, rebuilt_values)
                             if rebuilt_value != reference_row[column]]
        differing_row_count_by_column.update(differing_columns)
        print(f"    {key.replace(chr(9), ' ')}:")
        for column in differing_columns:
            print(f"        {column}: reference {truncate_value(reference_row[column])!r}, "
                  f"rebuilt {truncate_value(rebuilt_row[column])!r}")
    print(f"  Rows each column differs in, among these {len(keys):,d} rows:")
    for column, count in differing_row_count_by_column.most_common():
        print(f"    {column}: {count:,d}")


def build_live_table_query(table, locus_id, interval):
    """Returns the SQL and its (name, type, value) query parameters that select a live table's rows of one
    (LocusId, interval), filtering on the table's clustering columns."""
    table_reference = f"`{BIGQUERY_PROJECT}.{BIGQUERY_DATASET}.{LIVE_TABLE_IDS[table]}`"
    if table == DECOMPOSED_ALLELES_TABLE:
        # This table is also partitioned on chrom_index. `interval` is a reserved word in BigQuery SQL.
        sql = (f"SELECT locus_id, `interval`, allele_data FROM {table_reference} "
               f"WHERE chrom_index = @chrom_index AND locus_id = @locus_id AND `interval` = @interval")
        return sql, [("chrom_index", "INT64", str(chrom_to_index(parse_interval(interval)[0]))),
                     ("locus_id", "STRING", locus_id), ("interval", "STRING", interval)]
    locus_id_column, interval_column = REFERENCE_KEY_COLUMNS[table]
    sql = (f"SELECT * FROM {table_reference} "
           f"WHERE `{locus_id_column}` = @locus_id AND `{interval_column}` = @interval")
    return sql, [("locus_id", "STRING", locus_id), ("interval", "STRING", interval)]


def build_bq_query_command(sql, query_parameters):
    """Returns the bq command that runs a standard SQL query with named parameters and prints its rows as JSON."""
    return (["bq", "--quiet", "--headless", "--format=json", f"--location={BIGQUERY_LOCATION}",
             f"--project_id={BIGQUERY_PROJECT}", "query", "--nouse_legacy_sql",
             f"--maximum_bytes_billed={BIGQUERY_MAXIMUM_BYTES_BILLED}", "--max_rows=100"]
            + [f"--parameter={name}:{parameter_type}:{value}" for name, parameter_type, value in query_parameters]
            + [sql])


def parse_bq_json_rows(stdout):
    """Returns the rows that bq --format=json printed, as a list of column -> value dicts (values are strings or
    None). bq prints nothing, or [], when there are no rows."""
    stdout = stdout.strip()
    if not stdout:
        return []
    rows = json.loads(stdout)
    if not isinstance(rows, list):
        raise ValueError(f"bq printed {stdout[:200]!r} instead of a list of rows")
    return rows


def run_bq_query(command, run_command):
    """Runs a bq command, which inherits this process's environment (including CLOUDSDK_CORE_ACCOUNT), and returns its
    rows.

    Args:
        command (list): from build_bq_query_command.
        run_command (callable): subprocess.run or a replacement with the same signature.

    Raises:
        RuntimeError: if bq fails.
    """
    result = run_command(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(f"bq exited with code {result.returncode}: "
                           f"{(result.stderr or result.stdout).strip()[:2000]}")
    return parse_bq_json_rows(result.stdout)


def live_value_matches_reference_value(live_value, reference_value):
    """Returns True if a live table value equals the reference TSV value it was loaded from.

    The loaders turned empty numeric cells into NULL, and bq prints numbers in its own format (e.g. "17.5" for the
    TSV's "17.50"), so numbers are compared as numbers.
    """
    if live_value is None:
        return reference_value == ""
    live_value = str(live_value)
    if live_value == reference_value:
        return True
    try:
        return float(live_value) == float(reference_value)
    except ValueError:
        return False


def compare_live_rows_with_reference_rows(live_rows, reference_rows):
    """Returns (status, differing columns) for one (LocusId, Interval): "equal", "absent_from_both", "different" or
    "different_number_of_rows". Each live row must match a different reference row in every column they share."""
    if not live_rows and not reference_rows:
        return "absent_from_both", []
    if len(live_rows) != len(reference_rows):
        return "different_number_of_rows", [f"{len(live_rows)} live rows, {len(reference_rows)} reference rows"]
    unmatched_reference_rows = list(reference_rows)
    differing_columns = []
    for live_row in live_rows:
        differing_columns_by_reference_row = [
            [column for column, live_value in live_row.items()
             if column in reference_row and not live_value_matches_reference_value(live_value, reference_row[column])]
            for reference_row in unmatched_reference_rows]
        best_index = min(range(len(unmatched_reference_rows)),
                         key=lambda i: len(differing_columns_by_reference_row[i]))
        differing_columns += differing_columns_by_reference_row[best_index]
        unmatched_reference_rows.pop(best_index)
    return ("different", differing_columns) if differing_columns else ("equal", [])


def spot_check_against_live_tables(spot_check_keys, unique_alleles_by_key, reference_rows_by_table_and_key,
                                   run_command=subprocess.run):
    """Queries each live table for the spot-check keys and compares the live rows with the reference TSV rows.

    For the decomposed alleles table, the live allele_data must equal the per-sample TSV's unique_alleles (and there
    must be no live row when unique_alleles is empty).

    Args:
        spot_check_keys (list): "LocusId\\tInterval" keys.
        unique_alleles_by_key (dict): key -> the per-sample TSV row's unique_alleles.
        reference_rows_by_table_and_key (dict): table -> key -> the reference TSV rows (as dicts) of the key.
        run_command (callable): subprocess.run or a replacement with the same signature.

    Returns:
        dict: table -> list of (key, status, differing columns). A query that fails gets the status "query_failed",
        with its error message in place of the differing columns, so the other queries and the report still run.
    """
    results = {table: [] for table in REFERENCE_TABLES + [DECOMPOSED_ALLELES_TABLE]}
    for key in spot_check_keys:
        locus_id, interval = key.split("\t")
        for table in results:
            try:
                live_rows = run_bq_query(build_bq_query_command(*build_live_table_query(table, locus_id, interval)),
                                         run_command)
            except (OSError, RuntimeError, ValueError) as error:
                results[table].append((key, "query_failed", [f"the bq query failed: {error}"]))
                continue
            if table == DECOMPOSED_ALLELES_TABLE:
                expected_rows = [{"allele_data": unique_alleles_by_key[key]}] if unique_alleles_by_key[key] else []
                status, differing_columns = compare_live_rows_with_reference_rows(
                    [{"allele_data": live_row.get("allele_data")} for live_row in live_rows], expected_rows)
            else:
                reference_rows = keep_reference_rows_the_loader_kept(
                    table, reference_rows_by_table_and_key[table].get(key, []))
                status, differing_columns = compare_live_rows_with_reference_rows(live_rows, reference_rows)
            results[table].append((key, status, differing_columns))
    return results


def print_report(per_sample_tsv_path, regions, chromosomes, reference_tsv_paths, compared_columns_by_table,
                 results_by_chrom, digest_counts_by_table):
    """Prints the counts of each table.

    Args:
        per_sample_tsv_path (Path): the data file.
        regions (list): the --region strings.
        chromosomes (list): the checked chromosomes.
        reference_tsv_paths (dict): table -> reference TSV path.
        compared_columns_by_table (dict): table -> the get_compared_columns tuple of its reference TSV.
        results_by_chrom (dict): chrom -> the check_rows_of_chromosome result.
        digest_counts_by_table (dict): table -> how many reference rows are in the checked chromosomes and regions.

    Returns:
        tuple: (the number of problems: mismatches other than differences only in columns the live table lacks and
        other than those of pairs that a reference TSV holds several rows for, unique_alleles count mismatches, and a
        check with no rows; the number of rows that differ only in columns the live table lacks, over all tables)
    """
    rows_read = sum(result["rows_read"] for result in results_by_chrom.values())
    rows_checked = sum(result["rows_checked"] for result in results_by_chrom.values())
    print()
    print(f"Per-sample TSV: {per_sample_tsv_path}")
    print(f"Checked chromosomes {', '.join(chromosomes)}" + (f", regions {', '.join(regions)}" if regions else ""))
    print(f"Per-sample TSV rows: {rows_checked:,d} checked of {rows_read:,d} read")

    problem_count = 0 if rows_checked else 1
    rows_that_differ_only_in_columns_the_live_tables_lack = 0
    for table in REFERENCE_TABLES:
        counts = collections.Counter()
        for result in results_by_chrom.values():
            counts.update(result["status_counts"][table])
        problem_count += counts[DIFFERENT] + counts[ONLY_IN_PER_SAMPLE_TSV] + counts[ONLY_IN_REFERENCE_TSV]
        rows_that_differ_only_in_columns_the_live_tables_lack += counts[DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS]
        columns_the_live_table_lacks = compared_columns_by_table[table][1]
        print(f"Table {table} (reference {reference_tsv_paths[table].name}, "
              f"{digest_counts_by_table[table]:,d} rows in the checked chromosomes and regions):")
        print(f"    rows compared:                {sum(counts[status] for status in [EQUAL] + DIFFERING_STATUSES):,d}")
        print(f"    equal:                        {counts[EQUAL]:,d}")
        print(f"    different:                    {counts[DIFFERENT]:,d}")
        if columns_the_live_table_lacks:
            print(f"    different only in columns the live table lacks ({', '.join(columns_the_live_table_lacks)}; "
                  f"not counted as problems): {counts[DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS]:,d}")
        print(f"    only in the per-sample TSV:   {counts[ONLY_IN_PER_SAMPLE_TSV]:,d}")
        print(f"    only in the reference TSV:    {counts[ONLY_IN_REFERENCE_TSV]:,d}")

    unique_alleles_counts = collections.Counter()
    for result in results_by_chrom.values():
        unique_alleles_counts.update(result["unique_alleles_counts"])
    problem_count += unique_alleles_counts["rows_whose_counts_differ"]
    print(f"Table {DECOMPOSED_ALLELES_TABLE} (unique_alleles records recounted from allele_sequence_row_ids):")
    print(f"    rows with unique_alleles:     {unique_alleles_counts['rows_with_unique_alleles']:,d}")
    print(f"    rows whose counts differ:     {unique_alleles_counts['rows_whose_counts_differ']:,d}")
    print(f"    rows without unique_alleles:  {unique_alleles_counts['rows_without_unique_alleles']:,d}")
    unique_alleles_problems = [problem for result in results_by_chrom.values()
                               for problem in result["unique_alleles_problems"]]
    for problem in unique_alleles_problems[:MAX_UNIQUE_ALLELES_PROBLEMS_TO_PRINT]:
        print(f"    {problem}")

    keys_and_statuses = [key_and_statuses for result in results_by_chrom.values()
                         for key_and_statuses in result["keys_with_several_reference_rows_and_their_statuses"]]
    print(f"(LocusId, Interval) pairs that a reference TSV holds several rows for (from two VCF records with the same "
          f"span; not counted above): {len(keys_and_statuses):,d}")
    for key, statuses in keys_and_statuses:
        print(f"    {key.replace(chr(9), ' ')}: " + ", ".join(
            f"{table} {status}" for table, status in statuses.items() if status is not None))
    if not rows_checked:
        print("No per-sample TSV row was checked")
    return problem_count, rows_that_differ_only_in_columns_the_live_tables_lack


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--per-sample-tsv", type=Path,
                        default=DEFAULT_INPUT_DIR / "HPRC256_per_sample_values_and_allele_sequences_by_locus.tsv.gz",
                        help="The data file. Its row index (.tsv.gz replaced by .row_offsets.tsv.gz, with a .tbi) must "
                             "be next to it")
    parser.add_argument("--lps-reference-tsv", type=Path, default=DEFAULT_REFERENCE_TSV_PATHS["lps"])
    parser.add_argument("--total-length-reference-tsv", type=Path, default=DEFAULT_REFERENCE_TSV_PATHS["total_length"])
    parser.add_argument("--purity-reference-tsv", type=Path, default=DEFAULT_REFERENCE_TSV_PATHS["purity"])
    parser.add_argument("--methylation-reference-tsv", type=Path, default=DEFAULT_REFERENCE_TSV_PATHS["methylation"])
    parser.add_argument("--chromosomes",
                        help="Comma-separated chromosomes to check, e.g. 21,X. Default: 1 to 22, X, Y and M. Every "
                             "reference row of a checked chromosome needs a per-sample TSV row, so check only the "
                             "chromosomes the per-sample TSV was written for")
    parser.add_argument("--region", action="append", default=[],
                        help="Check only the rows whose interval starts in this chrom:start-end region (inclusive), "
                             "in both the per-sample TSV and the reference TSVs. Can be repeated")
    parser.add_argument("--mismatches-tsv", type=Path,
                        help="Where to write every mismatching (table, LocusId, Interval). Default: the per-sample TSV "
                             "path with .tsv.gz replaced by .mismatches_against_reference_tsvs.tsv")
    parser.add_argument("--spot-check-against-live-tables", type=int, default=0, metavar="N",
                        help="Query the 5 live BigQuery tables for N (LocusId, Interval) pairs of the per-sample TSV "
                             "and compare them with the reference TSV rows. bq runs as the account in the "
                             "CLOUDSDK_CORE_ACCOUNT environment variable, or the active gcloud account")
    parser.add_argument("--n-processes", type=int, default=3, help="How many chromosomes to check at once")
    parser.add_argument("--temp-dir", type=Path, help="Where to create the temporary directory for the reference "
                                                      "digests. Default: the system's temporary directory")
    args = parser.parse_args()

    reference_tsv_paths = {"lps": args.lps_reference_tsv, "total_length": args.total_length_reference_tsv,
                           "purity": args.purity_reference_tsv, "methylation": args.methylation_reference_tsv}
    data_file_path = args.per_sample_tsv
    row_index_path = get_row_index_path(data_file_path)
    mismatches_tsv_path = args.mismatches_tsv or data_file_path.with_name(
        data_file_path.name.removesuffix(".tsv.gz") + ".mismatches_against_reference_tsvs.tsv")
    regions_by_chrom = parse_regions(args.region)
    requested_chromosomes = [chrom.strip().removeprefix("chr") for chrom in args.chromosomes.split(",")] \
        if args.chromosomes else None
    chromosomes = choose_chromosomes_in_scope(requested_chromosomes, regions_by_chrom)

    sample_ids = read_sample_ids_from_per_sample_tsv_header(data_file_path)
    first_row_byte_offset_and_row_count_by_chrom = read_first_row_byte_offset_and_row_count_by_chromosome(
        row_index_path, data_file_path.name, sample_ids)
    first_data_row = read_first_data_row(data_file_path)
    if first_data_row is None:
        parser.error(f"{data_file_path} has no rows")
    entry_fields = parse_per_sample_row(first_data_row, len(sample_ids))["entry_fields"]
    check_sample_codes_populations_and_sexes(entry_fields["code"], entry_fields["population"], entry_fields["sex"])
    populations, sex_chromosomes = list(entry_fields["population"]), list(entry_fields["sex"])

    compared_columns_by_table = {}
    tables_with_trid_column = set()
    for table in REFERENCE_TABLES:
        header = read_reference_tsv_header(reference_tsv_paths[table])
        compared_columns_by_table[table] = get_compared_columns(table, header)
        if TRID_COLUMNS[table] in header:
            tables_with_trid_column.add(table)

    print(f"Checking chromosomes {', '.join(chromosomes)} of {data_file_path} ({len(sample_ids)} samples) against "
          f"{len(REFERENCE_TABLES)} reference TSVs")
    with tempfile.TemporaryDirectory(prefix="check_HPRC256_per_sample_values.", dir=args.temp_dir) as temp_dir, \
            multiprocessing.Pool(args.n_processes, maxtasksperchild=1) as pool:
        temp_dir = Path(temp_dir)
        digest_results = pool.starmap(write_reference_digests_by_chromosome, [
            (table, reference_tsv_paths[table], chromosomes, regions_by_chrom, temp_dir)
            for table in REFERENCE_TABLES], chunksize=1)
        digest_paths_by_table = {table: digest_paths for table, digest_paths, _ in digest_results}
        digest_counts_by_table = {table: rows_in_scope for table, _, rows_in_scope in digest_results}

        mismatches_chunk_paths = {chrom: temp_dir / f"mismatches.{chrom}.tsv" for chrom in chromosomes}
        arguments_for_each_chromosome = [
            (chrom, data_file_path, *first_row_byte_offset_and_row_count_by_chrom.get(chrom, (None, 0)),
             regions_by_chrom.get(chrom, []),
             {table: digest_paths_by_table[table][chrom] for table in REFERENCE_TABLES}, compared_columns_by_table,
             tables_with_trid_column, sample_ids, populations, sex_chromosomes, mismatches_chunk_paths[chrom],
             args.spot_check_against_live_tables)
            # Chromosomes with more rows first, so the last ones to finish are small
            for chrom in sorted(chromosomes,
                                key=lambda chrom: -first_row_byte_offset_and_row_count_by_chrom.get(chrom, (0, 0))[1])]
        results_by_chrom = {result["chrom"]: result for result in pool.starmap(
            check_rows_of_chromosome, arguments_for_each_chromosome, chunksize=1)}
        results_by_chrom = {chrom: results_by_chrom[chrom] for chrom in chromosomes}

        with open(mismatches_tsv_path, "wt") as mismatches_file:
            mismatches_file.write("\t".join(MISMATCHES_TSV_COLUMNS) + "\n")
            for chrom in chromosomes:
                with open(mismatches_chunk_paths[chrom]) as mismatches_chunk_file:
                    mismatches_file.writelines(mismatches_chunk_file)

        for chrom, result in results_by_chrom.items():
            print(f"Chromosome {chrom}: peak memory {result['peak_memory_bytes'] / 2**20:,.0f} MiB, "
                  f"{result['seconds']:,d} seconds")

        first_differing_keys_by_table_and_status = {
            table: {status: [key for result in results_by_chrom.values()
                             for key in result["first_differing_keys"][table][status]
                             ][:MAX_DIFFERING_ROWS_TO_PRINT_PER_TABLE_AND_STATUS]
                    for status in DIFFERING_STATUSES}
            for table in REFERENCE_TABLES}
        spot_check_candidates = sorted(candidate for result in results_by_chrom.values()
                                       for candidate in result["spot_check_candidates"])
        spot_check_candidates = spot_check_candidates[:args.spot_check_against_live_tables]
        spot_check_keys = [key for _, key, _ in spot_check_candidates]

        # A second pass over the reference TSVs reads the full rows of the keys printed or spot-checked
        keys_to_read_by_table = {
            table: set(spot_check_keys).union(*first_differing_keys_by_table_and_status[table].values())
            for table in REFERENCE_TABLES}
        tables_to_read = [table for table in REFERENCE_TABLES if keys_to_read_by_table[table]]
        reference_rows_by_table_and_key = dict(zip(tables_to_read, pool.starmap(read_reference_rows_of_keys, [
            (table, reference_tsv_paths[table], keys_to_read_by_table[table]) for table in tables_to_read],
            chunksize=1)))

    problem_count, rows_that_differ_only_in_columns_the_live_tables_lack = print_report(
        data_file_path, args.region, chromosomes, reference_tsv_paths, compared_columns_by_table, results_by_chrom,
        digest_counts_by_table)

    if any(keys for keys_by_status in first_differing_keys_by_table_and_status.values()
           for keys in keys_by_status.values()):
        strata = build_strata(sample_ids, populations, sex_chromosomes)
        row_index = pysam.TabixFile(str(row_index_path))
        with open(data_file_path, "rb") as data_file:
            for table in REFERENCE_TABLES:
                for status, keys in first_differing_keys_by_table_and_status[table].items():
                    if keys:
                        print(f"Differing columns of the first {len(keys):,d} rows of table {table} with status "
                              f"{status}:")
                        print_differing_columns_of_first_differing_rows(
                            table, keys, reference_rows_by_table_and_key[table], data_file, row_index,
                            compared_columns_by_table[table], sample_ids, strata)

    if spot_check_keys:
        print(f"Spot check of {len(spot_check_keys)} (LocusId, Interval) pairs against the live tables:")
        spot_check_results = spot_check_against_live_tables(
            spot_check_keys, {key: unique_alleles for _, key, unique_alleles in spot_check_candidates},
            {table: reference_rows_by_table_and_key.get(table, {}) for table in REFERENCE_TABLES})
        for table, table_results in spot_check_results.items():
            status_counts = collections.Counter(status for _, status, _ in table_results)
            print(f"    {LIVE_TABLE_IDS[table]}: " + ", ".join(
                f"{status} {count}" for status, count in sorted(status_counts.items())))
            for key, status, differing_columns in table_results:
                if status not in ("equal", "absent_from_both"):
                    problem_count += 1
                    print(f"        {key.replace(chr(9), ' ')}: {status} {', '.join(differing_columns)[:500]}")

    print(f"Wrote the mismatching (table, LocusId, Interval) keys to {mismatches_tsv_path}")
    if problem_count or rows_that_differ_only_in_columns_the_live_tables_lack:
        print(f"{problem_count:,d} problems" + (
            f" ({rows_that_differ_only_in_columns_the_live_tables_lack:,d} rows differ only in columns the live tables "
            f"lack, not counted)" if rows_that_differ_only_in_columns_the_live_tables_lack else ""))
    else:
        print("No differences")
    sys.exit(1 if problem_count else 0)


if __name__ == "__main__":
    main()
