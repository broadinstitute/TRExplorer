"""Add or update the Asm305_MotifFrequencies, Asm305_NumUniqueMotifs and Asm305_NumHaplotypesCountedInMotifFrequencies
columns of an existing catalog table.

  Asm305_MotifFrequencies: the motifs found in each locus's allele sequences in the Asm305 assemblies, and how many
      times each occurs
  Asm305_NumUniqueMotifs: the number of different motifs that make up at least 0.15% of the counted pieces (0.2% when
      rounded to 0.1%), not counting "other"
  Asm305_NumHaplotypesCountedInMotifFrequencies: the number of Asm305 haplotypes whose alleles were counted

The values come from the TSV written by
../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
concatenate-chromosomes, which has one row per LocusId. A locus with no row gets NULLs.

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which loads
them the same way. This script fills them in the live table instead, without a rebuild:

  1. reads the motif frequencies TSV (bigquery_loader_utils.parse_asm305_motif_frequencies_tsv)
  2. reads every LocusId of the table, and reports how many of the TSV's loci it has
  3. fills the three columns with bigquery_loader_utils.fill_catalog_table_columns: one MERGE statement that either
     applies fully or leaves the table unchanged

The website reads these columns, so run this script on the table the website queries before publishing a regenerated
index.html and locus.html. When the Asm305 data changes, rerun the combine script above, then rerun this script.

With --check-only, nothing is changed: the script reports the counts it would write.

Usage:
    python3 add_or_update_asm305_motif_frequencies_columns_in_catalog_table.py --check-only
    python3 add_or_update_asm305_motif_frequencies_columns_in_catalog_table.py
"""

import argparse

from google.cloud import bigquery

from bigquery_loader_utils import DATASET_ID, PROJECT_ID, count_catalog_table_rows_with_a_value_in_each_column, \
    count_staging_rows_with_a_value_in_each_column, fill_catalog_table_columns, parse_asm305_motif_frequencies_tsv, \
    read_website_table_id
from global_constants import ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES

DEFAULT_ASM305_MOTIF_FREQUENCIES_TSV = \
    "../data-prep/assemblies/Asm305_data_for_each_locus_page/Asm305_motif_frequencies_by_locus.tsv.gz"

MAX_EXAMPLES_TO_PRINT = 5


def read_locus_ids_from_catalog_table(client, catalog_table):
    """Returns the set of LocusIds of the catalog table."""
    return {row["LocusId"] for row in client.query(f"SELECT LocusId FROM `{catalog_table}`").result()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--asm305-motif-frequencies-tsv", default=DEFAULT_ASM305_MOTIF_FREQUENCIES_TSV,
                        help="the Asm305 motif frequencies TSV written by ../data-prep/assemblies/"
                             "combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true", help="Only report the counts that would be written")
    args = parser.parse_args()

    client = bigquery.Client(project=PROJECT_ID)
    table_id = args.table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    motif_frequencies_by_locus = parse_asm305_motif_frequencies_tsv(args.asm305_motif_frequencies_tsv)
    catalog_locus_ids = read_locus_ids_from_catalog_table(client, catalog_table)
    print(f"Read {len(catalog_locus_ids):,} LocusIds from {table_id}")
    locus_ids_not_in_catalog_table = sorted(set(motif_frequencies_by_locus) - catalog_locus_ids)
    print(f"{len(motif_frequencies_by_locus) - len(locus_ids_not_in_catalog_table):,} of the "
          f"{len(motif_frequencies_by_locus):,} loci in the TSV are in {table_id}")
    if locus_ids_not_in_catalog_table:
        print(f"WARNING: {len(locus_ids_not_in_catalog_table):,} loci of the TSV are not in {table_id} and will be "
              f"left out, e.g. {locus_ids_not_in_catalog_table[:MAX_EXAMPLES_TO_PRINT]}")

    rows = [{"LocusId": locus_id, **motif_frequencies_by_locus[locus_id]}
            for locus_id in sorted(motif_frequencies_by_locus) if locus_id in catalog_locus_ids]
    staging_counts = count_staging_rows_with_a_value_in_each_column(rows, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES)
    print(f"Counts to write: {staging_counts}")
    # Every search that shows the "Motifs (Asm305)" column reads this column, so its size adds to the cost of searches
    print(f"Total length of the Asm305_MotifFrequencies values to write: "
          f"{sum(len(row['Asm305_MotifFrequencies']) for row in rows):,} characters")

    if args.check_only:
        print("Nothing was changed")
        return

    fill_catalog_table_columns(client, catalog_table, rows, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES,
                               "asm305_motif_frequencies_staging")
    table_counts = count_catalog_table_rows_with_a_value_in_each_column(
        client, catalog_table, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES)
    print(f"Counts in {table_id} after the update: {table_counts}")
    if table_counts != staging_counts:
        print("WARNING: these differ from the counts that were written")


if __name__ == "__main__":
    main()
