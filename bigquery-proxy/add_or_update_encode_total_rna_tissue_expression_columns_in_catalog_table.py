"""Adds the ENCODETotalRNA tissue expression columns (global_constants.ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_COLUMN_NAMES) to
a catalog table, or updates them, from the per-locus table written by
../data-prep/tissue_expression/compute_encode_tpm_of_transcripts_spanning_catalog_loci.py (see the README.md there).
Loci missing from the table (those with no GENCODE v29 transcript overlapping them or starting within 1,000 bp
downstream) end up NULL.

load_bigquery_main_table.py does not load these columns, so run this script on every newly built table before
publishing pages that use them.

Usage:
    python3 add_or_update_encode_total_rna_tissue_expression_columns_in_catalog_table.py \
        ../data-prep/tissue_expression/ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz --check-only
    python3 add_or_update_encode_total_rna_tissue_expression_columns_in_catalog_table.py \
        ../data-prep/tissue_expression/ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz [--table-id catalog_...]
"""

from bigquery_loader_utils import run_script_that_fills_catalog_table_columns_from_tsv
from global_constants import ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_COLUMN_NAMES

if __name__ == "__main__":
    run_script_that_fills_catalog_table_columns_from_tsv(
        __doc__, ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_COLUMN_NAMES, "encode_total_rna_tissue_expression_staging")
