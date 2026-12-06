"""Add or update the 57 Asm305 columns of an existing catalog table: the 3 motif frequency columns, the 48 allele size
statistics columns and the 6 standard deviation rank columns.

  Asm305_MotifFrequencies: the motifs found in each locus's allele sequences in the Asm305 assemblies, and how many
      times each occurs
  Asm305_NumUniqueMotifs: the number of different motifs that make up at least 0.15% of the counted pieces (0.2% when
      rounded to 0.1%), not counting "other"
  Asm305_NumHaplotypesCountedInMotifFrequencies: the number of Asm305 haplotypes whose alleles were counted
  Asm305_AlleleHistogram, Asm305_BiallelicHistogram, Asm305_MinAllele, Asm305_ModeAllele, Asm305_Stdev and the other
      Asm305_ statistics of global_constants.ASM305_ALLELE_SIZE_COLUMN_NAMES, including the shorter-allele
      (ShortAllele*) and male-only (HemiAllele*) ones: the statistics of the alleles' longest pure segment (LPS), the
      longest run of exact copies of the motif, that HPRC256 has
  Asm305TotalLength_AlleleHistogram and the other Asm305TotalLength_ statistics: the same for the alleles' total lengths
      divided by the motif length, rounded down
  Asm305_StdevRankByMotif, Asm305_StdevRankTotalNumberByMotif, Asm305_StdevRankPercentile and the same 3
      Asm305TotalLength_ columns: the rank of the locus's standard deviation among the loci with the same motif (1 for
      the highest), the number of those loci, and the fraction of them whose standard deviation is equal or lower

The values come from two TSVs written by
../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
concatenate-chromosomes, each with one row per LocusId: the motif frequencies TSV and the allele size histograms and
statistics TSV. The ranks are computed from the second one's standard deviations when it is read. A locus with no row in
one of them gets NULLs in that TSV's columns.

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which loads
them the same way. This script fills them in the live table instead, without a rebuild:

  1. reads the two TSVs (bigquery_loader_utils.parse_asm305_motif_frequencies_tsv and
     bigquery_loader_utils.parse_asm305_allele_size_histograms_and_statistics_tsv, which also computes the ranks, over
     every locus of the TSV, as load_bigquery_main_table.py does)
  2. reads every LocusId of the table, reports how many of the TSVs' loci it has, and prints the table's current
     counts of the columns it already has
  3. writes the 57 values of each of those loci to a temporary uncompressed TSV (about 1.9 GB on disk), and fills the 57
     columns from it with bigquery_loader_utils.fill_catalog_table_columns_from_tsv: one MERGE statement that either
     applies fully or leaves the table unchanged

The rows are loaded from a file rather than with fill_catalog_table_columns, which builds the JSON text of every row in
memory: for the 5.6 million Asm305 loci that took about 15 GB at its peak with only 9 columns (scaled up from 500,000
rows). This script mostly needs the 4.5 GB that the two TSVs take once read (2.2 GB for the motif frequencies, scaled up
from 500,000 rows, and 2.3 GB for the 48 statistics and the ranks of each locus, measured), plus about 1 GB for the
sets of LocusIds.

The website reads these columns, so run this script on the table the website queries before publishing a regenerated
index.html and locus.html. When the Asm305 data changes, rerun the combine script above, then rerun this script.

With --check-only, nothing is changed: the script reports the counts it would write.

Usage:
    python3 add_or_update_asm305_columns_in_catalog_table.py --check-only
    python3 add_or_update_asm305_columns_in_catalog_table.py
"""

import argparse
import tempfile

from google.cloud import bigquery

from bigquery_loader_utils import DATASET_ID, PROJECT_ID, convert_asm305_allele_size_values, \
    count_catalog_table_rows_with_a_value_in_each_column, fill_catalog_table_columns_from_tsv, \
    parse_asm305_allele_size_histograms_and_statistics_tsv, parse_asm305_motif_frequencies_tsv, \
    print_counts_of_rows_with_a_value_in_each_column, read_website_table_id
from global_constants import ASM305_ALLELE_SIZE_COLUMN_NAMES, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, \
    ASM305_STDEV_RANK_COLUMN_NAMES

DEFAULT_ASM305_DATA_DIR = "../data-prep/assemblies/Asm305_data_for_each_locus_page"
DEFAULT_ASM305_MOTIF_FREQUENCIES_TSV = f"{DEFAULT_ASM305_DATA_DIR}/Asm305_motif_frequencies_by_locus.tsv.gz"
DEFAULT_ASM305_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_TSV = \
    f"{DEFAULT_ASM305_DATA_DIR}/Asm305_allele_size_histograms_and_statistics_by_locus.tsv.gz"

# The columns of a parse_asm305_allele_size_histograms_and_statistics_tsv lookup, in its order
ASM305_ALLELE_SIZE_AND_STDEV_RANK_COLUMN_NAMES = ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES

# The columns this script fills, in the order of the staging TSV's columns after LocusId
ASM305_COLUMN_NAMES = ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES + ASM305_ALLELE_SIZE_AND_STDEV_RANK_COLUMN_NAMES

MAX_EXAMPLES_TO_PRINT = 5


def read_locus_ids_from_catalog_table(client, catalog_table):
    """Returns the set of LocusIds of the catalog table."""
    return {row["LocusId"] for row in client.query(f"SELECT LocusId FROM `{catalog_table}`").result()}


def get_asm305_column_values_of_locus(locus_id, motif_frequencies_by_locus, allele_size_values_text_by_locus):
    """Returns a locus's values of ASM305_COLUMN_NAMES, in that order.

    Args:
        locus_id (str): the LocusId
        motif_frequencies_by_locus (dict): from parse_asm305_motif_frequencies_tsv
        allele_size_values_text_by_locus (dict): from parse_asm305_allele_size_histograms_and_statistics_tsv

    Returns:
        list: the 57 values, with None for the columns of a TSV that has no row for the locus, and for the values that
            convert_asm305_allele_size_values found empty
    """
    motif_frequencies = motif_frequencies_by_locus.get(locus_id, {})
    allele_size_columns = (convert_asm305_allele_size_values(allele_size_values_text_by_locus[locus_id])
                           if locus_id in allele_size_values_text_by_locus else {})
    return ([motif_frequencies.get(column_name) for column_name in ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES]
            + [allele_size_columns.get(column_name) for column_name in ASM305_ALLELE_SIZE_AND_STDEV_RANK_COLUMN_NAMES])


def count_loci_with_a_value_in_each_column(locus_ids, motif_frequencies_by_locus, allele_size_values_text_by_locus):
    """Returns {column name: how many of these loci have a value in that column} for ASM305_COLUMN_NAMES."""
    counts = dict.fromkeys(ASM305_COLUMN_NAMES, 0)
    for locus_id in locus_ids:
        for column_name, value in zip(ASM305_COLUMN_NAMES, get_asm305_column_values_of_locus(
                locus_id, motif_frequencies_by_locus, allele_size_values_text_by_locus)):
            if value is not None:
                counts[column_name] += 1
    return counts


def write_staging_tsv(staging_tsv_file, locus_ids, motif_frequencies_by_locus, allele_size_values_text_by_locus):
    """Writes the TSV that fill_catalog_table_columns_from_tsv loads into the staging table: a header line, then one
    line per locus with its LocusId and its values of ASM305_COLUMN_NAMES, in that order. A None value is written as an
    empty value, which BigQuery loads as NULL.

    Args:
        staging_tsv_file (file): a text file open for writing
        locus_ids (list): the loci to write, in the order to write them
        motif_frequencies_by_locus (dict): from parse_asm305_motif_frequencies_tsv
        allele_size_values_text_by_locus (dict): from parse_asm305_allele_size_histograms_and_statistics_tsv
    """
    staging_tsv_file.write("\t".join(["LocusId"] + ASM305_COLUMN_NAMES) + "\n")
    for locus_id in locus_ids:
        values = get_asm305_column_values_of_locus(locus_id, motif_frequencies_by_locus,
                                                   allele_size_values_text_by_locus)
        staging_tsv_file.write("\t".join([locus_id] + ["" if value is None else str(value) for value in values]) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--asm305-motif-frequencies-tsv", default=DEFAULT_ASM305_MOTIF_FREQUENCIES_TSV,
                        help="the Asm305 motif frequencies TSV written by ../data-prep/assemblies/"
                             "combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py")
    parser.add_argument("--asm305-allele-size-histograms-and-statistics-tsv",
                        default=DEFAULT_ASM305_ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_TSV,
                        help="the Asm305 allele size histograms and statistics TSV written by the same script")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true", help="Only report the counts that would be written")
    args = parser.parse_args()

    client = bigquery.Client(project=PROJECT_ID)
    table_id = args.table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    motif_frequencies_by_locus = parse_asm305_motif_frequencies_tsv(args.asm305_motif_frequencies_tsv)
    allele_size_values_text_by_locus = parse_asm305_allele_size_histograms_and_statistics_tsv(
        args.asm305_allele_size_histograms_and_statistics_tsv)
    tsv_locus_ids = set(motif_frequencies_by_locus) | set(allele_size_values_text_by_locus)
    catalog_locus_ids = read_locus_ids_from_catalog_table(client, catalog_table)
    print(f"Read {len(catalog_locus_ids):,} LocusIds from {table_id}")
    locus_ids_not_in_catalog_table = sorted(tsv_locus_ids - catalog_locus_ids)
    print(f"{len(tsv_locus_ids) - len(locus_ids_not_in_catalog_table):,} of the {len(tsv_locus_ids):,} loci in the "
          f"TSVs are in {table_id}")
    if locus_ids_not_in_catalog_table:
        print(f"WARNING: {len(locus_ids_not_in_catalog_table):,} loci of the TSVs are not in {table_id} and will be "
              f"left out, e.g. {locus_ids_not_in_catalog_table[:MAX_EXAMPLES_TO_PRINT]}")

    locus_ids_to_write = sorted(tsv_locus_ids & catalog_locus_ids)
    staging_counts = count_loci_with_a_value_in_each_column(
        locus_ids_to_write, motif_frequencies_by_locus, allele_size_values_text_by_locus)
    print_counts_of_rows_with_a_value_in_each_column("Counts to write", staging_counts)
    # Every search that shows the "Motifs (Asm305)" column reads this column, so its size adds to the cost of searches
    total_length_of_motif_frequencies_values = sum(
        len(motif_frequencies_by_locus[locus_id]["Asm305_MotifFrequencies"])
        for locus_id in locus_ids_to_write if locus_id in motif_frequencies_by_locus)
    print(f"Total length of the Asm305_MotifFrequencies values to write: "
          f"{total_length_of_motif_frequencies_values:,} characters")

    columns_in_catalog_table = {field.name for field in client.get_table(catalog_table).schema}
    existing_asm305_column_names = [c for c in ASM305_COLUMN_NAMES if c in columns_in_catalog_table]
    if existing_asm305_column_names:
        print_counts_of_rows_with_a_value_in_each_column(
            f"Current counts in {table_id}",
            count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, existing_asm305_column_names))
    missing_asm305_column_names = [c for c in ASM305_COLUMN_NAMES if c not in columns_in_catalog_table]
    if missing_asm305_column_names:
        print(f"Columns that {table_id} doesn't have yet: {', '.join(missing_asm305_column_names)}")

    if args.check_only:
        print("Nothing was changed")
        return

    with tempfile.NamedTemporaryFile("wt", suffix=".tsv") as staging_tsv_file:
        write_staging_tsv(staging_tsv_file, locus_ids_to_write, motif_frequencies_by_locus,
                          allele_size_values_text_by_locus)
        staging_tsv_file.flush()
        fill_catalog_table_columns_from_tsv(client, catalog_table, staging_tsv_file.name, len(locus_ids_to_write),
                                            ASM305_COLUMN_NAMES, "asm305_columns_staging")
    table_counts = count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, ASM305_COLUMN_NAMES)
    print_counts_of_rows_with_a_value_in_each_column(f"Counts in {table_id} after the update", table_counts)
    if table_counts != staging_counts:
        print("WARNING: these differ from the counts that were written")


if __name__ == "__main__":
    main()
