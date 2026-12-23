"""Add or update the MotifAminoAcids and AminoAcidPurity columns of an existing catalog table, filling them from the
per-locus TSV written by ../data-prep/protein_domains/build_motif_amino_acids_for_catalog_loci.py.

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which reads the
same TSV (--motif-amino-acids-tsv). This script fills them in the live table instead, without a rebuild (see
bigquery_loader_utils.run_script_that_fills_catalog_table_columns_from_tsv).

Usage:
    TSV=../data-prep/protein_domains/TRExplorer_v2.1_MotifAminoAcids_columns.tsv.gz
    python3 add_or_update_motif_amino_acids_columns_in_catalog_table.py $TSV --check-only
    python3 add_or_update_motif_amino_acids_columns_in_catalog_table.py $TSV   # the table the website queries
    python3 add_or_update_motif_amino_acids_columns_in_catalog_table.py $TSV --table-id catalog_20261202_171722
"""

from bigquery_loader_utils import run_script_that_fills_catalog_table_columns_from_tsv
from global_constants import MOTIF_AMINO_ACIDS_COLUMN_NAMES


if __name__ == "__main__":
    run_script_that_fills_catalog_table_columns_from_tsv(
        __doc__, MOTIF_AMINO_ACIDS_COLUMN_NAMES, "motif_amino_acids_staging")
