"""Add or update the MotifAminoAcids column of an existing catalog table, filling it from the per-locus TSV written by
../data-prep/protein_domains/build_motif_amino_acids_for_catalog_loci.py.

The regular way to get this column is to rebuild the catalog table with `load_bigquery_main_table.py`, which reads the
same TSV (--motif-amino-acids-tsv). This script fills it in the live table instead, without a rebuild (see
bigquery_loader_utils.add_or_update_catalog_table_columns_from_staging_rows).

With --check-only, nothing is changed: the script reports how many of the TSV's LocusIds are in the table, and the
table's current number of rows with a value in the column.

Usage:
    python3 add_or_update_motif_amino_acids_column_in_catalog_table.py --check-only
    python3 add_or_update_motif_amino_acids_column_in_catalog_table.py   # the table the website queries
    python3 add_or_update_motif_amino_acids_column_in_catalog_table.py --table-id catalog_20261202_171722
"""

import argparse

from bigquery_loader_utils import add_or_update_catalog_table_columns_from_staging_rows, \
    read_locus_id_to_value_lookup_from_two_column_tsv
from global_constants import MOTIF_AMINO_ACIDS_COLUMN_NAMES


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--motif-amino-acids-tsv",
                        default="../data-prep/protein_domains/TRExplorer_v2.1_MotifAminoAcids_column.tsv.gz",
                        help="Per-locus TSV written by ../data-prep/protein_domains/"
                             "build_motif_amino_acids_for_catalog_loci.py")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report how many of the TSV's LocusIds are in the table, and the table's current "
                             "count")
    args = parser.parse_args()

    rows = [{"LocusId": locus_id, "MotifAminoAcids": value}
            for locus_id, value in read_locus_id_to_value_lookup_from_two_column_tsv(
                args.motif_amino_acids_tsv, "MotifAminoAcids").items()]
    print(f"Read {len(rows):,} loci from {args.motif_amino_acids_tsv}")
    add_or_update_catalog_table_columns_from_staging_rows(
        rows, args.table_id, args.check_only, MOTIF_AMINO_ACIDS_COLUMN_NAMES, "motif_amino_acids_staging")


if __name__ == "__main__":
    main()
