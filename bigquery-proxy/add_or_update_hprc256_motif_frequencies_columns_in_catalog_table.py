"""Add or update the HPRC256_MotifFrequencies, HPRC256_NumUniqueMotifs and
HPRC256_NumHaplotypesCountedInMotifFrequencies columns of an existing catalog table.

  HPRC256_MotifFrequencies: the motifs found in each locus's HPRC256 allele sequences, and how many times each occurs
  HPRC256_NumUniqueMotifs: the number of different motifs that make up at least 0.15% of the counted pieces (0.2%
      when rounded to 0.1%), not counting "other"
  HPRC256_NumHaplotypesCountedInMotifFrequencies: the number of HPRC256 haplotypes whose alleles were counted

The values come from the TSV written by
../data-prep/hprc-lps/compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py, which has one row per
(LocusId, interval). Each locus gets the values of its row at its HPRC256_NarrowestInterval, the interval that the
catalog table's HPRC256 longest pure segment (LPS) statistics come from. A locus with no row there gets NULLs.

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which loads
them the same way. This script fills them in the live table instead, without a rebuild:

  1. reads every locus's HPRC256_NarrowestInterval, VariationCluster and VariationClusterMotifs from the table
  2. picks each locus's row of the motif frequencies TSV (bigquery_loader_utils.parse_hprc256_motif_frequencies_tsv)
  3. reports how many of these loci get the footnote that the website's HPRC256 motif table shows when the counts
     cover a whole variation cluster with several motifs
  4. fills the three columns with bigquery_loader_utils.fill_catalog_table_columns: one MERGE statement that either
     applies fully or leaves the table unchanged

The website reads these columns, so run this script on the table the website queries before publishing a regenerated
index.html and locus.html. When the HPRC256 data changes, rerun the data-prep script above, then rerun this script.

With --check-only, nothing is changed: the script reports the counts it would write, and the footnote check.

Usage:
    python3 add_or_update_hprc256_motif_frequencies_columns_in_catalog_table.py --check-only
    python3 add_or_update_hprc256_motif_frequencies_columns_in_catalog_table.py
"""

import argparse
import collections

from google.cloud import bigquery

from bigquery_loader_utils import DATASET_ID, PROJECT_ID, count_catalog_table_rows_with_a_value_in_each_column, \
    count_staging_rows_with_a_value_in_each_column, fill_catalog_table_columns, parse_hprc256_motif_frequencies_tsv, \
    read_website_table_id
from global_constants import HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES

DEFAULT_HPRC256_MOTIF_FREQUENCIES_TSV = \
    "../data-prep/hprc-lps_2026-05-19/HPRC256_motif_frequencies_by_locus_and_interval.tsv.gz"

# How a locus's HPRC256_NarrowestInterval relates to its own interval and to its variation cluster, as returned by
# classify_hprc256_narrowest_interval_for_motif_table_footnote
NARROWEST_INTERVAL_EQUALS_LOCUS_INTERVAL = "equals the locus's own interval"
NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_2_OR_MORE_MOTIFS = \
    "equals the locus's variation cluster, which has 2 or more motifs"
NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_FEWER_THAN_2_MOTIFS = \
    "equals the locus's variation cluster, which has fewer than 2 motifs"
NARROWEST_INTERVAL_DIFFERS_FROM_LOCUS_INTERVAL_AND_VARIATION_CLUSTER = \
    "differs from both the locus's own interval and its variation cluster"

MAX_EXAMPLES_TO_PRINT = 5


def read_hprc256_loci_from_catalog_table(client, catalog_table):
    """Returns the LocusId, HPRC256_NarrowestInterval, VariationCluster and VariationClusterMotifs of every catalog
    table row that has an HPRC256_NarrowestInterval, in genome order."""
    query = (f"SELECT LocusId, HPRC256_NarrowestInterval, VariationCluster, VariationClusterMotifs "
             f"FROM `{catalog_table}` WHERE HPRC256_NarrowestInterval IS NOT NULL "
             f"ORDER BY chrom_index, start_0based, LocusId")
    return [dict(row) for row in client.query(query).result()]


def classify_hprc256_narrowest_interval_for_motif_table_footnote(
        locus_id, narrowest_interval, variation_cluster, variation_cluster_motifs):
    """Returns how a locus's HPRC256_NarrowestInterval relates to its own interval and to its variation cluster.

    The website's HPRC256 motif table shows a footnote saying that the counts cover the whole variation cluster when
    the narrowest interval differs from the locus's own interval, equals its variation cluster, and the cluster has 2 or
    more different motifs. That is the NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_2_OR_MORE_MOTIFS case.

    Args:
        locus_id (str): "chrom-start_0based-end_1based-motif", e.g. "4-93448788-93448861-CCCTT", whose interval is
            "4:93448788-93448861"
        narrowest_interval (str): the locus's HPRC256_NarrowestInterval, e.g. "4:93448783-93448949"
        variation_cluster (str): the locus's VariationCluster, e.g. "chr4:93448783-93448949", or None
        variation_cluster_motifs (str): the locus's VariationClusterMotifs, comma-separated, or None

    Returns:
        str: NARROWEST_INTERVAL_EQUALS_LOCUS_INTERVAL, NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_2_OR_MORE_MOTIFS,
            NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_FEWER_THAN_2_MOTIFS or
            NARROWEST_INTERVAL_DIFFERS_FROM_LOCUS_INTERVAL_AND_VARIATION_CLUSTER
    """
    chrom, start_0based, end_1based, _ = locus_id.split("-", 3)
    if narrowest_interval == f"{chrom}:{start_0based}-{end_1based}":
        return NARROWEST_INTERVAL_EQUALS_LOCUS_INTERVAL
    if not variation_cluster or narrowest_interval != variation_cluster.removeprefix("chr"):
        return NARROWEST_INTERVAL_DIFFERS_FROM_LOCUS_INTERVAL_AND_VARIATION_CLUSTER
    different_variation_cluster_motifs = {
        motif.strip() for motif in (variation_cluster_motifs or "").split(",") if motif.strip()}
    if len(different_variation_cluster_motifs) >= 2:
        return NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_2_OR_MORE_MOTIFS
    return NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_FEWER_THAN_2_MOTIFS


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hprc256-motif-frequencies-tsv", default=DEFAULT_HPRC256_MOTIF_FREQUENCIES_TSV,
                        help="the HPRC256 motif frequencies TSV written by ../data-prep/hprc-lps/"
                             "compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report the counts that would be written and the footnote check")
    args = parser.parse_args()

    client = bigquery.Client(project=PROJECT_ID)
    table_id = args.table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    hprc256_loci = read_hprc256_loci_from_catalog_table(client, catalog_table)
    print(f"Read {len(hprc256_loci):,} loci with an HPRC256_NarrowestInterval from {table_id}")

    motif_frequencies_by_locus = parse_hprc256_motif_frequencies_tsv(
        args.hprc256_motif_frequencies_tsv,
        {locus["LocusId"]: locus["HPRC256_NarrowestInterval"] for locus in hprc256_loci})

    rows = [{"LocusId": locus_id, **motif_frequencies_by_locus[locus_id]}
            for locus_id in sorted(motif_frequencies_by_locus)]
    staging_counts = count_staging_rows_with_a_value_in_each_column(rows, HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES)
    print(f"Counts to write: {staging_counts}")
    # Every search that shows the "Motifs (HPRC256)" column reads this column, so its size adds to the cost of searches
    print(f"Total length of the HPRC256_MotifFrequencies values to write: "
          f"{sum(len(row['HPRC256_MotifFrequencies']) for row in rows):,} characters")

    # The loci whose motif counts the website's HPRC256 motif table shows with the footnote about variation clusters
    num_loci_by_narrowest_interval_class = collections.Counter()
    loci_whose_narrowest_interval_differs_from_their_interval_and_variation_cluster = []
    for locus in hprc256_loci:
        if locus["LocusId"] not in motif_frequencies_by_locus:
            continue
        narrowest_interval_class = classify_hprc256_narrowest_interval_for_motif_table_footnote(
            locus["LocusId"], locus["HPRC256_NarrowestInterval"], locus["VariationCluster"],
            locus["VariationClusterMotifs"])
        num_loci_by_narrowest_interval_class[narrowest_interval_class] += 1
        if narrowest_interval_class == NARROWEST_INTERVAL_DIFFERS_FROM_LOCUS_INTERVAL_AND_VARIATION_CLUSTER:
            loci_whose_narrowest_interval_differs_from_their_interval_and_variation_cluster.append(locus)

    num_loci_that_get_the_footnote = \
        num_loci_by_narrowest_interval_class[NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_2_OR_MORE_MOTIFS]
    num_loci_matching_their_variation_cluster = num_loci_that_get_the_footnote + \
        num_loci_by_narrowest_interval_class[NARROWEST_INTERVAL_EQUALS_VARIATION_CLUSTER_WITH_FEWER_THAN_2_MOTIFS]
    num_loci_differing_from_both = len(loci_whose_narrowest_interval_differs_from_their_interval_and_variation_cluster)
    print(f"Of the {len(rows):,} loci with values to write, "
          f"{num_loci_matching_their_variation_cluster + num_loci_differing_from_both:,} have an "
          f"HPRC256_NarrowestInterval that differs from their own interval. Of those:")
    print(f"  {num_loci_matching_their_variation_cluster:10,d} equal their VariationCluster, and "
          f"{num_loci_that_get_the_footnote:,} of these get the website's footnote, since their cluster has 2 or more "
          f"motifs")
    print(f"  {num_loci_differing_from_both:10,d} differ from their VariationCluster too, so they can never get the "
          f"footnote")
    for locus in loci_whose_narrowest_interval_differs_from_their_interval_and_variation_cluster[:MAX_EXAMPLES_TO_PRINT]:
        print(f"      e.g. {locus['LocusId']}: HPRC256_NarrowestInterval {locus['HPRC256_NarrowestInterval']}, "
              f"VariationCluster {locus['VariationCluster']}")

    if args.check_only:
        print("Nothing was changed")
        return

    fill_catalog_table_columns(client, catalog_table, rows, HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES,
                               "hprc256_motif_frequencies_staging")
    table_counts = count_catalog_table_rows_with_a_value_in_each_column(
        client, catalog_table, HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES)
    print(f"Counts in {table_id} after the update: {table_counts}")
    if table_counts != staging_counts:
        print("WARNING: these differ from the counts that were written")


if __name__ == "__main__":
    main()
