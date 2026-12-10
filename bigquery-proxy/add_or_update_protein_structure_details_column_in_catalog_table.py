"""Add or update the ProteinStructureDetails column of an existing catalog table, filling it from the per-locus TSV.

ProteinStructureDetails is a JSON value per locus in coding exons: the TR's place on the UniProt Swiss-Prot sequence of
its protein, and the experimental PDB structures whose resolved residues include part of the TR, which the locus page's
Protein Structure section draws.

The regular way to get this column is to rebuild the catalog table with `load_bigquery_main_table.py`, which reads the
same TSV (--protein-structure-details-tsv). This script fills it in the live table instead, without a rebuild
(bigquery_loader_utils.add_or_update_catalog_table_columns_from_staging_rows), loading the rows as JSON rows, since
the CSV fill path doesn't keep the quotes inside JSON values:

  1. adds the column if the table does not have it yet
  2. loads the TSV's rows into a temporary staging table
  3. in one MERGE statement, copies the staging table's values into the rows with the same LocusId and sets the column
     to NULL in every other row that has a value; being one statement, it either applies fully or leaves the table
     unchanged
  4. deletes the staging table

The TSV is written by ../data-prep/protein_domains/build_protein_structure_details_for_catalog_loci.py.

With --check-only, nothing is changed: the script reports how many of the TSV's LocusIds are in the table, and the
table's current number of rows with a value in the column.

Usage:
    python3 add_or_update_protein_structure_details_column_in_catalog_table.py --check-only
    python3 add_or_update_protein_structure_details_column_in_catalog_table.py   # the table the website queries
    python3 add_or_update_protein_structure_details_column_in_catalog_table.py --table-id catalog_20261202_171722
"""

import argparse

from bigquery_loader_utils import add_or_update_catalog_table_columns_from_staging_rows, \
    read_locus_id_to_value_lookup_from_two_column_tsv
from global_constants import PROTEIN_STRUCTURE_DETAILS_COLUMN_NAMES

DEFAULT_PROTEIN_STRUCTURE_DETAILS_TSV = \
    "../data-prep/protein_domains/TRExplorer_v2.1_ProteinStructureDetails_column.tsv.gz"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein-structure-details-tsv", default=DEFAULT_PROTEIN_STRUCTURE_DETAILS_TSV,
                        help="Per-locus TSV written by ../data-prep/protein_domains/"
                             "build_protein_structure_details_for_catalog_loci.py")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report how many of the TSV's LocusIds are in the table, and the table's current "
                             "count")
    args = parser.parse_args()

    rows = [{"LocusId": locus_id, "ProteinStructureDetails": value}
            for locus_id, value in read_locus_id_to_value_lookup_from_two_column_tsv(
                args.protein_structure_details_tsv, "ProteinStructureDetails").items()]
    print(f"Read {len(rows):,} loci from {args.protein_structure_details_tsv}")
    add_or_update_catalog_table_columns_from_staging_rows(
        rows, args.table_id, args.check_only, PROTEIN_STRUCTURE_DETAILS_COLUMN_NAMES, "protein_structure_details_staging")


if __name__ == "__main__":
    main()
