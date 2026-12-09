"""Add the SpliceAI_* columns to an existing catalog table and fill them from the per-locus SpliceAI summary TSV.

The regular way to get these columns is to rebuild the catalog table with
`load_bigquery_main_table.py --spliceai-summary-tsv <tsv>`. This script fills them in the live table
instead, without a rebuild:

  1. adds any SpliceAI_* columns (global_constants.SPLICEAI_COLUMN_NAMES) the table does not have yet
  2. loads the TSV into a temporary staging table
  3. in one MERGE statement (bigquery_loader_utils.build_fill_sql, run by
     bigquery_loader_utils.fill_catalog_table_columns_from_tsv), copies the staging table's values into the rows
     with the same LocusId and sets the SpliceAI_* columns to NULL in every other row that has a value (so loci
     missing from the TSV end up NULL, even after an earlier fill); being one statement, it either applies fully or
     leaves the table unchanged
  4. deletes the staging table
  5. checks that the table's count of non-NULL values in each column matches the TSV's

The TSV comes from summarize_full_run_spliceai_scores_per_locus.py in ../data-prep/splicing_prediction/
(see the README.md there). After
filling the columns, regenerate the website (`cd ../website && python3 generate_website.py`) so its
filters and export dialog list them.

With --check-only, nothing is changed: the script only reports how many of the TSV's first
10,000 LocusIds are in the table, and the table's current counts.

Usage:
    python3 add_spliceai_columns_to_catalog_table.py TRExplorer_SpliceAI_summary.basic.tsv.gz --check-only
    python3 add_spliceai_columns_to_catalog_table.py TRExplorer_SpliceAI_summary.basic.tsv.gz             # the table the website queries
    python3 add_spliceai_columns_to_catalog_table.py TRExplorer_SpliceAI_summary.basic.tsv.gz --table-id catalog_20260918_132438
"""

from bigquery_loader_utils import run_script_that_fills_catalog_table_columns_from_tsv
from global_constants import SPLICEAI_COLUMN_NAMES

if __name__ == "__main__":
    run_script_that_fills_catalog_table_columns_from_tsv(__doc__, SPLICEAI_COLUMN_NAMES, "spliceai_summary_staging")
