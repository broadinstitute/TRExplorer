"""Add or update the AoU2MidTotalLength_VariationClusterSpan and AoU2HighTotalLength_VariationClusterSpan columns of an
existing catalog table, from the per-locus tables written by ../data-prep/reformat_AoU_phase2_tables.py.

A locus's AoU2 total length statistics come from the narrowest variation cluster that contains it, when there is one,
and these columns hold that cluster's span, which the locus page shows next to the AoU2Mid:Length and AoU2High:Length
rows of its summary statistics table. load_bigquery_main_table.py writes them on every full reload, from the same tables
(--aou2-mid-total-length-tsv and --aou2-high-total-length-tsv). This script fills them in an existing table instead, the
way add_or_update_aou2_short_and_hemizygous_allele_columns_in_catalog_table.py fills the AoU2High short-allele and
hemizygous columns: it adds the columns the table does not have yet, and copies the values in with one MERGE statement
that either applies fully or leaves the table unchanged.

The locus page queries these columns, so fill them in the table the website queries before publishing a regenerated
index.html and locus.html.

Usage:
    python3 add_or_update_aou2_total_length_variation_cluster_span_columns_in_catalog_table.py --check-only
    python3 add_or_update_aou2_total_length_variation_cluster_span_columns_in_catalog_table.py
"""

import argparse
import tempfile

from google.cloud import bigquery

from add_or_update_aou2_short_and_hemizygous_allele_columns_in_catalog_table import read_staging_table
from bigquery_loader_utils import DATASET_ID, PROJECT_ID, count_catalog_table_rows_with_a_value_in_each_column, \
    fill_catalog_table_columns_from_tsv, print_counts_of_rows_with_a_value_in_each_column, read_website_table_id


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--aou2-mid-total-length-tsv",
                        default="../data-prep/AoU_phase2_from_Danzi/AoU2MidTotalLength.per_locus.tsv.gz")
    parser.add_argument("--aou2-high-total-length-tsv",
                        default="../data-prep/AoU_phase2_from_Danzi/AoU2HighTotalLength.per_locus.tsv.gz")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true", help="Only report the counts that would be written")
    args = parser.parse_args()

    staging_rows = read_staging_table({"AoU2MidTotalLength_": args.aou2_mid_total_length_tsv,
                                       "AoU2HighTotalLength_": args.aou2_high_total_length_tsv},
                                      ["VariationClusterSpan"])
    column_names = [column for column in staging_rows.columns if column != "LocusId"]
    print_counts_of_rows_with_a_value_in_each_column(
        f"Loci with a value in the per-locus tables ({len(staging_rows):,} in total)",
        staging_rows[column_names].count().to_dict())

    client = bigquery.Client(project=PROJECT_ID)
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{args.table_id or read_website_table_id()}"
    print(f"Catalog table: {catalog_table}")
    if args.check_only:
        print("Nothing was changed")
        return

    with tempfile.NamedTemporaryFile(suffix=".tsv") as staging_tsv:
        staging_rows.to_csv(staging_tsv.name, sep="\t", index=False, na_rep="")
        fill_catalog_table_columns_from_tsv(client, catalog_table, staging_tsv.name, len(staging_rows), column_names,
                                            "aou2_total_length_variation_cluster_span_staging")

    print_counts_of_rows_with_a_value_in_each_column(
        "Rows of the catalog table with a value",
        count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, column_names))
    print("Next: regenerate the website so the locus page queries the new columns: "
          "cd ../website && python3 generate_website.py")


if __name__ == "__main__":
    main()
