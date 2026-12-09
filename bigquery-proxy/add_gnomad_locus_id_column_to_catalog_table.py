"""Add the GnomADLocusId column to an existing catalog table and fill it from the per-locus TSV.

GnomADLocusId is the gnomAD long-read (gnomAD-LR) locus that best matches each catalog locus, which the locus page links
to. The TSV is written by ../data-prep/gnomad_lr_locus_matching/match_catalog_loci_to_gnomad_lr_loci.py.

The regular way to get this column is to rebuild the catalog table with `load_bigquery_main_table.py`, which reads the
same TSV (--gnomad-locus-id-tsv). This script fills it in the live table instead, without a rebuild:

  1. adds the column if the table does not have it yet
  2. loads the TSV into a temporary staging table
  3. in one MERGE statement (bigquery_loader_utils.build_fill_sql, run by
     bigquery_loader_utils.fill_catalog_table_columns_from_tsv), copies the staging table's values into the rows with
     the same LocusId and sets the column to NULL in every other row that has a value (so loci missing from the TSV end
     up NULL, even after an earlier fill); being one statement, it either applies fully or leaves the table unchanged
  4. deletes the staging table
  5. checks that the table's count of non-NULL values matches the TSV's

After filling the column, regenerate the website (`cd ../website && python3 generate_website.py`) so its filters and
export dialog list it.

With --check-only, nothing is changed: the script only reports how many of the TSV's first 10,000 LocusIds are in the
table, and the table's current count.

Usage:
    python3 add_gnomad_locus_id_column_to_catalog_table.py ../data-prep/gnomad_lr_locus_matching/TRExplorer_v2.1_GnomADLocusId_column.tsv.gz --check-only
    python3 add_gnomad_locus_id_column_to_catalog_table.py ../data-prep/gnomad_lr_locus_matching/TRExplorer_v2.1_GnomADLocusId_column.tsv.gz   # the table the website queries
"""

from bigquery_loader_utils import run_script_that_fills_catalog_table_columns_from_tsv
from global_constants import GNOMAD_LOCUS_ID_COLUMN_NAMES

if __name__ == "__main__":
    run_script_that_fills_catalog_table_columns_from_tsv(__doc__, GNOMAD_LOCUS_ID_COLUMN_NAMES, "gnomad_locus_id_staging")
