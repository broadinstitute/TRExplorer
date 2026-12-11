"""Writes the Asm305 fixtures that the locus page tests replay: for each LocusId of the HPRC256 per-locus fixtures in
fixtures/hprc256/, the response the lookup service gives with source=asm305 (with each of the 305 genomes' entries),
and the locus's three Asm305 motif frequency catalog columns. Each goes to fixtures/asm305/<LocusId>.json.

Everything is read from the local copies of the Asm305 files, with no network request:
  - the allele sequences table with its motif_lps column, Asm305_allele_sequences_by_locus.with_motif_lps.tsv.gz,
    with its row index (.row_offsets.tsv.gz and .tbi), which have the format of the HPRC256 per-sample table. A
    locus's rows are read and turned into the lookup service's response with the functions that write the HPRC256
    fixtures
    (data-prep/hprc-lps/write_HPRC256_page_test_fixtures.py), which find them the way
    services/hprc256-locus-lookup-service/lookup.js does: the row index lines at the locus's first base that name its
    LocusId give the byte offset and length of each row's gzip member in the data file. The genome ids, in code order,
    come from the row index's ##Asm305_sample_ids_in_code_order= header line, as the lookup service reads them.
  - the motif frequencies TSV, Asm305_motif_frequencies_by_locus.tsv.gz, which the catalog's Asm305 motif frequency
    columns are filled from (a locus without a row there has NULLs). The tests read the other Asm305 catalog columns
    from the recorded catalog responses in fixtures/hprc256/main_catalog_responses/.

Run:
    python3 website/tests/write_asm305_lookup_service_fixtures.py
"""

import argparse
import gzip
import json
import sys
from pathlib import Path

import pysam

TESTS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TESTS_DIR.parent.parent
HPRC256_FIXTURES_DIR = TESTS_DIR / "fixtures" / "hprc256"
ASM305_FIXTURES_DIR = TESTS_DIR / "fixtures" / "asm305"
DEFAULT_ASM305_DATA_DIR = REPO_ROOT / "data-prep" / "assemblies" / "Asm305_data_for_each_locus_page"

# The HPRC256 fixture writer and the modules it reads rows with are in data-prep/hprc-lps
sys.path.append(str(REPO_ROOT / "data-prep" / "hprc-lps"))

from check_HPRC256_per_sample_values_against_bigquery_tables import (  # noqa: E402
    MOTIF_LPS_COLUMN, iterate_per_sample_rows_of_locus_id)
from write_HPRC256_page_test_fixtures import build_service_response  # noqa: E402
from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import OUTPUT_COLUMNS  # noqa: E402

# The allele sequences table with the motif_lps column that
# data-prep/hprc-lps/add_motif_lps_column_to_per_sample_data_file.py adds, which the lookup service reads
ASM305_ALLELE_SEQUENCES_FILE_NAME = "Asm305_allele_sequences_by_locus.with_motif_lps.tsv.gz"
ASM305_ROW_INDEX_FILE_NAME = "Asm305_allele_sequences_by_locus.with_motif_lps.row_offsets.tsv.gz"
ASM305_ALLELE_SEQUENCES_COLUMNS = OUTPUT_COLUMNS + [MOTIF_LPS_COLUMN]
ASM305_MOTIF_FREQUENCIES_FILE_NAME = "Asm305_motif_frequencies_by_locus.tsv.gz"

# The row index header line that lists the genome ids in code order
ASM305_SAMPLE_IDS_HEADER_PREFIX = "##Asm305_sample_ids_in_code_order="

# The catalog columns filled from the motif frequencies TSV, and whether each holds an integer
ASM305_CATALOG_COLUMN_IS_INTEGER = {
    "Asm305_MotifFrequencies": False,
    "Asm305_NumUniqueMotifs": True,
    "Asm305_NumHaplotypesCountedInMotifFrequencies": True,
}


def read_asm305_sample_ids_in_code_order(row_index_file):
    """Returns the genome ids that the row index's ##Asm305_sample_ids_in_code_order= header line lists.

    Args:
        row_index_file: the row index, a pysam.TabixFile

    Raises:
        ValueError: if the row index has no such header line.
    """
    for header_line in row_index_file.header:
        if header_line.startswith(ASM305_SAMPLE_IDS_HEADER_PREFIX):
            return header_line[len(ASM305_SAMPLE_IDS_HEADER_PREFIX):].rstrip("\n").split(",")
    raise ValueError(f"The row index has no {ASM305_SAMPLE_IDS_HEADER_PREFIX} header line")


def read_asm305_rows_of_locus(row_index_file, data_file, locus_id):
    """Returns the Asm305 table rows of a locus, each as {column: value} with the columns of
    ASM305_ALLELE_SEQUENCES_COLUMNS.

    Args:
        row_index_file: the row index, a pysam.TabixFile
        data_file: the data file, open in binary mode
        locus_id: the LocusId

    Raises:
        ValueError: if a row doesn't have one value per column, as lookup.js reads it.
    """
    rows = []
    for interval, line in iterate_per_sample_rows_of_locus_id(data_file, row_index_file, locus_id):
        row_fields = line.rstrip("\n").split("\t")
        if len(row_fields) != len(ASM305_ALLELE_SEQUENCES_COLUMNS):
            raise ValueError(f"The row of {locus_id} in {interval} has {len(row_fields)} columns, expected "
                             f"{len(ASM305_ALLELE_SEQUENCES_COLUMNS)}")
        rows.append(dict(zip(ASM305_ALLELE_SEQUENCES_COLUMNS, row_fields)))
    return rows


def read_asm305_catalog_columns(motif_frequencies_tsv_path, locus_ids):
    """Returns the three Asm305 catalog columns of each of the given LocusIds, as the BigQuery proxy returns them:
    integers for the counts, and None for each column of a locus that the TSV has no row for."""
    catalog_columns_by_locus_id = {
        locus_id: {column: None for column in ASM305_CATALOG_COLUMN_IS_INTEGER} for locus_id in locus_ids}
    with gzip.open(motif_frequencies_tsv_path, "rt") as tsv_file:
        header = tsv_file.readline().rstrip("\n").split("\t")
        if header != ["LocusId", *ASM305_CATALOG_COLUMN_IS_INTEGER]:
            raise ValueError(f"Unexpected header in {motif_frequencies_tsv_path}: {header}")
        for line in tsv_file:
            locus_id, *values = line.rstrip("\n").split("\t")
            if locus_id in catalog_columns_by_locus_id:
                catalog_columns_by_locus_id[locus_id] = {
                    column: int(value) if is_integer else value
                    for (column, is_integer), value in zip(ASM305_CATALOG_COLUMN_IS_INTEGER.items(), values)}
    return catalog_columns_by_locus_id


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--asm305-data-dir", type=Path, default=DEFAULT_ASM305_DATA_DIR,
                        help=f"the folder with {ASM305_ALLELE_SEQUENCES_FILE_NAME}, its row index and "
                             f"{ASM305_MOTIF_FREQUENCIES_FILE_NAME}")
    args = parser.parse_args()

    locus_ids = sorted(json.loads(path.read_text())["locusId"] for path in HPRC256_FIXTURES_DIR.glob("*.json"))
    catalog_columns_by_locus_id = read_asm305_catalog_columns(
        args.asm305_data_dir / ASM305_MOTIF_FREQUENCIES_FILE_NAME, locus_ids)
    ASM305_FIXTURES_DIR.mkdir(exist_ok=True)
    with pysam.TabixFile(str(args.asm305_data_dir / ASM305_ROW_INDEX_FILE_NAME)) as row_index_file, \
            open(args.asm305_data_dir / ASM305_ALLELE_SEQUENCES_FILE_NAME, "rb") as data_file:
        sample_ids = read_asm305_sample_ids_in_code_order(row_index_file)
        for locus_id in locus_ids:
            fixture_path = ASM305_FIXTURES_DIR / f"{locus_id}.json"
            rows = read_asm305_rows_of_locus(row_index_file, data_file, locus_id)
            fixture_path.write_text(json.dumps({
                "locusId": locus_id,
                "description": f"The lookup service's response to ?locusId={locus_id}&source=asm305, and the locus's "
                               f"Asm305 catalog columns, read from the local {ASM305_ALLELE_SEQUENCES_FILE_NAME} and "
                               f"{ASM305_MOTIF_FREQUENCIES_FILE_NAME}",
                # As from the service, the genome ids come even for a locus with no rows
                "serviceResponse": build_service_response(locus_id, sample_ids, rows),
                "catalogColumns": catalog_columns_by_locus_id[locus_id],
            }, indent=1) + "\n")
            print(f"Wrote {fixture_path}")


if __name__ == "__main__":
    main()
