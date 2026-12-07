"""Add or update the short-allele and hemizygous columns of the AoU2High and AoU2HighTotalLength datasets in an existing
catalog table, from the per-locus tables written by ../data-prep/reformat_AoU_phase2_tables.py.

load_bigquery_main_table.py writes these columns on every full reload, from the same tables (--aou2-high-tsv and
--aou2-high-total-length-tsv). This script fills them in an existing table instead, without a rebuild:

  1. adds the columns the table does not have yet
  2. loads LocusId and the columns from the two tables into a temporary staging table
  3. in one MERGE statement (bigquery_loader_utils.build_fill_sql), copies the staging table's values into the rows
     with the same LocusId and sets the columns to NULL in every other row that has a value; being one statement, it
     either applies fully or leaves the table unchanged
  4. deletes the staging table

After filling the columns, regenerate the website (`cd ../website && python3 generate_website.py`) so its filters and
export dialog list them. This script fills only the AoU2High_ and AoU2HighTotalLength_ short-allele and hemizygous
columns, while the locus page also queries columns that only a full reload writes (e.g. the HPRC256_ and
HPRC256TotalLength_ short-allele and hemizygous statistics, and the *_VariationClusterSpan columns of the AoU
datasets). A table that lacks any of them makes the locus page's query fail, so publish the regenerated website only for
a table that has all the columns in global_constants.MAIN_BIGQUERY_TABLE_COLUMNS.

Usage:
    python3 add_or_update_aou2_short_and_hemizygous_allele_columns_in_catalog_table.py   # the table the website queries
    python3 add_or_update_aou2_short_and_hemizygous_allele_columns_in_catalog_table.py --table-id catalog_20261201_182838
"""

import argparse
import tempfile

import pandas as pd
from google.cloud import bigquery

from bigquery_loader_utils import DATASET_ID, PROJECT_ID, SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS, \
    SHORT_AND_HEMIZYGOUS_ALLELES, count_catalog_table_rows_with_a_value_in_each_column, \
    fill_catalog_table_columns_from_tsv, print_counts_of_rows_with_a_value_in_each_column, read_website_table_id

# The columns of the per-locus tables that are filled, under each dataset's column prefix
SHORT_AND_HEMIZYGOUS_ALLELE_COLUMNS = [
    f"{allele_column_prefix}{statistic}" for _, allele_column_prefix in SHORT_AND_HEMIZYGOUS_ALLELES
    for statistic in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS]
INTEGER_COLUMNS = {f"{allele_column_prefix}{statistic}" for _, allele_column_prefix in SHORT_AND_HEMIZYGOUS_ALLELES
                   for statistic, (_, statistic_type) in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS.items()
                   if statistic_type is int}


def read_staging_table(tsv_path_by_column_prefix, column_names, integer_column_names=()):
    """Returns one row per locus with a value in any of the columns: its LocusId and the columns of every dataset.

    Args:
        tsv_path_by_column_prefix: {column prefix, e.g. "AoU2High_": per-locus table of that dataset}
        column_names: the columns of the per-locus tables to read, e.g. SHORT_AND_HEMIZYGOUS_ALLELE_COLUMNS
        integer_column_names: the ones that hold integers

    Returns:
        DataFrame with LocusId and <prefix><column> for each prefix and column.
    """
    staging_table = None
    for column_prefix, tsv_path in tsv_path_by_column_prefix.items():
        print(f"Reading {tsv_path}")
        # float_precision="round_trip" reads each number the way Python's float() does, as load_bigquery_main_table.py
        # does. pandas' default parser can differ in the last digits (0.0013113339851077385 -> 0.0013113339851077).
        df = pd.read_table(tsv_path, usecols=["LocusId"] + list(column_names),
                           dtype={column: "Int64" for column in integer_column_names}, float_precision="round_trip")
        df = df.rename(columns={column: f"{column_prefix}{column}" for column in column_names})
        staging_table = df if staging_table is None else staging_table.merge(
            df, on="LocusId", how="outer", validate="one_to_one")  # ANALYSIS_OK[join]: a locus missing from one table gets NULLs for that dataset
    value_columns = [column for column in staging_table.columns if column != "LocusId"]
    return staging_table.dropna(how="all", subset=value_columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--aou2-high-tsv", default="../data-prep/AoU_phase2_from_Danzi/AoU2High.per_locus.tsv.gz")
    parser.add_argument("--aou2-high-total-length-tsv",
                        default="../data-prep/AoU_phase2_from_Danzi/AoU2HighTotalLength.per_locus.tsv.gz")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    args = parser.parse_args()

    staging_rows = read_staging_table({"AoU2High_": args.aou2_high_tsv,
                                       "AoU2HighTotalLength_": args.aou2_high_total_length_tsv},
                                      SHORT_AND_HEMIZYGOUS_ALLELE_COLUMNS, INTEGER_COLUMNS)
    column_names = [column for column in staging_rows.columns if column != "LocusId"]
    print_counts_of_rows_with_a_value_in_each_column(
        f"Loci with a value in the per-locus tables ({len(staging_rows):,} in total)", staging_rows[column_names].count().to_dict())

    client = bigquery.Client(project=PROJECT_ID)
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{args.table_id or read_website_table_id()}"
    print(f"Catalog table: {catalog_table}")
    with tempfile.NamedTemporaryFile(suffix=".tsv") as staging_tsv:
        staging_rows.to_csv(staging_tsv.name, sep="\t", index=False, na_rep="")
        fill_catalog_table_columns_from_tsv(client, catalog_table, staging_tsv.name, len(staging_rows), column_names,
                                            "aou2_short_and_hemizygous_allele_staging")

    print_counts_of_rows_with_a_value_in_each_column(
        "Rows of the catalog table with a value",
        count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, column_names))
    print("Next: regenerate the website so its filters and export dialog list the new columns: "
          "cd ../website && python3 generate_website.py")


if __name__ == "__main__":
    main()
