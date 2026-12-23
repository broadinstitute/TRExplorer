"""Add or update the Pfam and MobiDB-lite columns of an existing catalog table, filling them from the per-locus TSV.

The columns are global_constants.PFAM_AND_MOBIDBLITE_COLUMN_NAMES: PfamDomains, MobiDBLiteDisorderedRegions,
PfamAndMobiDBLiteProteinId, PfamDomainDetails and MobiDBLiteDisorderedRegionDetails.

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which reads
the same TSV (--pfam-and-mobidblite-tsv). This script fills them in the live table instead, without a rebuild
(bigquery_loader_utils.add_or_update_catalog_table_columns_from_staging_rows):

  1. adds any of the columns the table does not have yet
  2. loads the TSV's rows into a temporary staging table, with the same values load_bigquery_main_table.py writes
     (bigquery_loader_utils.read_locus_id_to_column_values_lookup_from_tsv)
  3. in one MERGE statement, copies the staging table's values into the rows with the same LocusId and sets the
     columns to NULL in every other row that has a value; being one statement, it either applies fully or leaves the
     table unchanged
  4. deletes the staging table

The TSV is written by ../data-prep/protein_domains/build_pfam_and_mobidblite_annotations_for_catalog_loci.py. After
filling the columns, regenerate the website (`cd ../website && python3 generate_website.py`) if their descriptions in
global_constants.py changed.

With --check-only, nothing is changed: the script reports how many of the TSV's LocusIds are in the table, and the
table's current number of rows with a value in each column.

Usage:
    python3 add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py --check-only
    python3 add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py   # the table the website queries
    python3 add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py --table-id catalog_20261202_171722
"""

import argparse

from bigquery_loader_utils import add_or_update_catalog_table_columns_from_staging_rows, \
    read_locus_id_to_column_values_lookup_from_tsv
from global_constants import PFAM_AND_MOBIDBLITE_COLUMN_NAMES

DEFAULT_PFAM_AND_MOBIDBLITE_TSV = "../data-prep/protein_domains/TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pfam-and-mobidblite-tsv", default=DEFAULT_PFAM_AND_MOBIDBLITE_TSV,
                        help="Per-locus TSV written by ../data-prep/protein_domains/"
                             "build_pfam_and_mobidblite_annotations_for_catalog_loci.py")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report how many of the TSV's LocusIds are in the table, and the table's current "
                             "counts")
    args = parser.parse_args()

    rows = [{"LocusId": locus_id, **values}
            for locus_id, values in read_locus_id_to_column_values_lookup_from_tsv(
                args.pfam_and_mobidblite_tsv, PFAM_AND_MOBIDBLITE_COLUMN_NAMES).items()]
    print(f"Read {len(rows):,} loci from {args.pfam_and_mobidblite_tsv}")
    add_or_update_catalog_table_columns_from_staging_rows(
        rows, args.table_id, args.check_only, PFAM_AND_MOBIDBLITE_COLUMN_NAMES, "pfam_and_mobidblite_staging")


if __name__ == "__main__":
    main()
