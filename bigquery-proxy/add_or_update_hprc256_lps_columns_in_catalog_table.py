"""Add or update the 28 HPRC256 longest pure segment (LPS) columns of an existing catalog table
(global_constants.HPRC256_LPS_COLUMN_NAMES):

  HPRC256_AlleleHistogram, HPRC256_BiallelicHistogram, HPRC256_MinAllele, HPRC256_ModeAllele, HPRC256_Stdev and the
      other allele size statistics, including the shorter-allele (ShortAllele*) and male-only (HemiAllele*) ones: the
      statistics of the HPRC256 alleles' LPS at each locus's HPRC256_NarrowestInterval
  HPRC256_StdevRankByMotif, HPRC256_StdevRankTotalNumberByMotif, HPRC256_StdevRankPercentile: the rank of the locus's
      standard deviation among the loci with the same motif (1 for the highest), the number of those loci, and the
      fraction of them whose standard deviation is equal or lower
  HPRC256_ReferenceLPSRepeatCount: the LPS of the motif in the hg38 reference allele of HPRC256_NarrowestInterval,
      counted the same way as the alleles, which is where the HPRC256:LPS allele histograms mark the reference allele

An allele's LPS is the largest number of consecutive exact copies of the motif in it, counted using strict-lps
(../data-prep/hprc-lps/run_strict_lps_on_HPRC256_TRGT_vcf.sh). The values come from the per-locus TSV that
str-analysis's convert_multisample_LPS_table_to_allele_frequency_histograms.py writes from the strict-lps table (see
../data-prep/generate_lps_tables.sh), which has a row per (LocusId, TRGT interval).

The regular way to get these columns is to rebuild the catalog table with `load_bigquery_main_table.py`, which loads
them the same way: bigquery_loader_utils.parse_allele_histograms_from_tsv keeps each locus's narrowest interval and
ranks the standard deviations over every locus of the TSV, and
bigquery_loader_utils.get_allele_size_statistics_and_stdev_rank_column_values gives each locus's values. This script
fills them in the live table instead, without a rebuild:

  1. reads the TSV, and computes each locus's HPRC256_ReferenceLPSRepeatCount from the reference genome
  2. reads every row's LocusId, HPRC256_NarrowestInterval, HPRC256_NumIntervalsThatIncludeThisLocusId and current
     values of the 28 columns, and reports
       - the loci whose narrowest interval or number of intervals differs from the TSV's. This script doesn't fill
         those two columns, so the new values of these loci would describe another interval than the one the table
         names. The script stops if there are any.
       - the loci that have a value in one of the 28 columns but no row in the TSV, which the fill would set to NULL.
         The script stops if there are any, unless --allow-setting-loci-without-a-tsv-row-to-null is given.
       - for each column, the number of loci whose value changes, and how often the mode allele equals the reference
         LPS before and after
  3. writes the 28 values of each locus of the table that the TSV has to a temporary uncompressed TSV, and fills the
     28 columns from it with bigquery_loader_utils.fill_catalog_table_columns_from_tsv: one MERGE statement that either
     applies fully or leaves the table unchanged

The locus page compares HPRC256_AlleleHistogram and HPRC256_BiallelicHistogram with the HPRC256 per-sample data from
the hprc256-locus-lookup service, and turns off the sample selection and the Population and Sex views of a chart whose
values differ. So switch the lookup service to the per-sample data made from the same strict-lps table right after
running this script.

With --check-only, nothing is changed: the script stops after step 2.

Usage:
    python3 add_or_update_hprc256_lps_columns_in_catalog_table.py --check-only
    python3 add_or_update_hprc256_lps_columns_in_catalog_table.py
"""

import argparse
import collections
import sys
import tempfile

from google.cloud import bigquery

from bigquery_loader_utils import DATASET_ID, PROJECT_ID, compute_hprc256_reference_lps_repeat_count_by_locus, \
    count_catalog_table_rows_with_a_value_in_each_column, fill_catalog_table_columns_from_tsv, \
    get_allele_size_statistics_and_stdev_rank_column_values, parse_allele_histograms_from_tsv, \
    print_counts_of_rows_with_a_value_in_each_column, read_website_table_id
from global_constants import HPRC256_LPS_COLUMN_NAMES

DEFAULT_HPRC256_TSV = \
    "../data-prep/hprc-lps_2026-05-19/hprc-strict-lps.unique_trids.per_locus_and_motif.256_samples.tsv.gz"

# The two HPRC256 columns that describe the interval the 28 columns' values come from, which this script reads but
# doesn't fill
HPRC256_INTERVAL_COLUMN_NAMES = ["HPRC256_NarrowestInterval", "HPRC256_NumIntervalsThatIncludeThisLocusId"]

MAX_EXAMPLES_TO_PRINT = 5


def get_hprc256_lps_column_values(hprc256_lookup_record, reference_lps_repeat_count):
    """Returns a locus's values of HPRC256_LPS_COLUMN_NAMES, as the staging TSV holds them.

    Args:
        hprc256_lookup_record (dict): the locus's value in the lookup from parse_allele_histograms_from_tsv
        reference_lps_repeat_count (int): the locus's HPRC256_ReferenceLPSRepeatCount

    Returns:
        dict: column name -> value, in the order of HPRC256_LPS_COLUMN_NAMES, with None for a missing or empty value,
            since the staging TSV writes both as an empty value, which BigQuery loads as NULL
    """
    column_values = get_allele_size_statistics_and_stdev_rank_column_values(hprc256_lookup_record, "HPRC256_")
    column_values["HPRC256_ReferenceLPSRepeatCount"] = reference_lps_repeat_count
    return {column_name: None if column_values[column_name] == "" else column_values[column_name]
            for column_name in HPRC256_LPS_COLUMN_NAMES}


def write_staging_tsv_header(staging_tsv_file):
    """Writes the header line of the TSV that fill_catalog_table_columns_from_tsv loads into the staging table."""
    staging_tsv_file.write("\t".join(["LocusId"] + HPRC256_LPS_COLUMN_NAMES) + "\n")


def write_staging_tsv_row(staging_tsv_file, locus_id, column_values):
    """Writes a locus's line of the staging TSV: its LocusId and its values from get_hprc256_lps_column_values, in that
    order, with an empty value for None, which BigQuery loads as NULL."""
    staging_tsv_file.write("\t".join(
        [locus_id] + ["" if column_values[column_name] is None else str(column_values[column_name])
                      for column_name in HPRC256_LPS_COLUMN_NAMES]) + "\n")


def iterate_over_hprc256_columns_of_catalog_table(client, catalog_table):
    """Yields every row of the catalog table with its LocusId and its values of HPRC256_INTERVAL_COLUMN_NAMES and
    HPRC256_LPS_COLUMN_NAMES, as a google.cloud.bigquery.Row, which can be read like a dict. The rows are read a page at
    a time, so they are never all in memory. Prints the GB that the query scanned once every row has been read."""
    columns = ", ".join(["LocusId"] + HPRC256_INTERVAL_COLUMN_NAMES + HPRC256_LPS_COLUMN_NAMES)
    job = client.query(f"SELECT {columns} FROM `{catalog_table}`")
    yield from job.result()
    print(f"Read every row of {catalog_table} ({job.total_bytes_processed / 1e9:.2f} GB scanned)")


def compare_catalog_table_rows_with_new_values(table_rows, hprc256_lookup, reference_lps_repeat_count_by_locus,
                                               staging_tsv_file=None):
    """Compares each catalog table row's HPRC256 values with the ones the TSV gives it, and writes the new values of the
    loci the TSV has to the staging TSV.

    Args:
        table_rows (iterable): rows that can be read like dicts, with LocusId and the columns of
            HPRC256_INTERVAL_COLUMN_NAMES and HPRC256_LPS_COLUMN_NAMES, e.g. from
            iterate_over_hprc256_columns_of_catalog_table
        hprc256_lookup (dict): LocusId -> lookup record, from parse_allele_histograms_from_tsv
        reference_lps_repeat_count_by_locus (dict): LocusId -> HPRC256_ReferenceLPSRepeatCount, for every LocusId of
            hprc256_lookup
        staging_tsv_file (file): a text file open for writing, which gets the staging TSV's header line and then a line
            for each row of the table that hprc256_lookup has, or None to write nothing

    Returns:
        dict: with
            "counts": a collections.Counter of
                "table_rows": the rows of the table
                "loci_to_write": the rows of the table that hprc256_lookup has
                "loci_whose_interval_differs": the rows whose HPRC256_NarrowestInterval or
                    HPRC256_NumIntervalsThatIncludeThisLocusId differs from the TSV's (or that has one but no row in
                    the TSV, or none but a row in the TSV)
                "loci_that_would_be_set_to_null": the rows that hprc256_lookup doesn't have, but that have a value in
                    one of the HPRC256_LPS_COLUMN_NAMES columns
                "loci_with_a_changed_value": the rows where at least one of those columns changes
                "loci_with_a_mode_allele_and_a_reference_lps_before" and "..._after": the rows where both
                    HPRC256_ModeAllele and HPRC256_ReferenceLPSRepeatCount have a value, in the table and after the fill
                "loci_where_the_mode_allele_equals_the_reference_lps_before" and "..._after": those where the two are
                    equal
            "num_changed_values_by_column": {column name: the number of rows whose value changes}
            "num_values_to_write_by_column": {column name: the number of staging TSV lines with a value}, which the
                table's counts should equal after the fill
            "examples_of_loci_whose_interval_differs": up to MAX_EXAMPLES_TO_PRINT (LocusId, the table's interval and
                number of intervals, the TSV's) tuples
            "examples_of_loci_that_would_be_set_to_null": up to MAX_EXAMPLES_TO_PRINT LocusIds
    """
    counts = collections.Counter()
    num_changed_values_by_column = dict.fromkeys(HPRC256_LPS_COLUMN_NAMES, 0)
    num_values_to_write_by_column = dict.fromkeys(HPRC256_LPS_COLUMN_NAMES, 0)
    examples_of_loci_whose_interval_differs = []
    examples_of_loci_that_would_be_set_to_null = []
    if staging_tsv_file is not None:
        write_staging_tsv_header(staging_tsv_file)

    for table_row in table_rows:
        counts["table_rows"] += 1
        locus_id = table_row["LocusId"]
        hprc256_lookup_record = hprc256_lookup.get(locus_id)
        if hprc256_lookup_record is None:
            new_values = dict.fromkeys(HPRC256_LPS_COLUMN_NAMES)
            new_interval_and_number_of_intervals = (None, None)
        else:
            new_values = get_hprc256_lps_column_values(hprc256_lookup_record,
                                                       reference_lps_repeat_count_by_locus[locus_id])
            new_interval_and_number_of_intervals = (hprc256_lookup_record["narrowest_interval"],
                                                    hprc256_lookup_record["num_intervals_that_include_this_locus_id"])

        table_interval_and_number_of_intervals = tuple(table_row[c] for c in HPRC256_INTERVAL_COLUMN_NAMES)
        if table_interval_and_number_of_intervals != new_interval_and_number_of_intervals:
            counts["loci_whose_interval_differs"] += 1
            if len(examples_of_loci_whose_interval_differs) < MAX_EXAMPLES_TO_PRINT:
                examples_of_loci_whose_interval_differs.append(
                    (locus_id, table_interval_and_number_of_intervals, new_interval_and_number_of_intervals))

        if hprc256_lookup_record is None and any(table_row[c] is not None for c in HPRC256_LPS_COLUMN_NAMES):
            counts["loci_that_would_be_set_to_null"] += 1
            if len(examples_of_loci_that_would_be_set_to_null) < MAX_EXAMPLES_TO_PRINT:
                examples_of_loci_that_would_be_set_to_null.append(locus_id)

        changed_column_names = [c for c in HPRC256_LPS_COLUMN_NAMES if table_row[c] != new_values[c]]
        for column_name in changed_column_names:
            num_changed_values_by_column[column_name] += 1
        if changed_column_names:
            counts["loci_with_a_changed_value"] += 1

        for when, values in (("before", table_row), ("after", new_values)):
            if values["HPRC256_ModeAllele"] is not None and values["HPRC256_ReferenceLPSRepeatCount"] is not None:
                counts[f"loci_with_a_mode_allele_and_a_reference_lps_{when}"] += 1
                if values["HPRC256_ModeAllele"] == values["HPRC256_ReferenceLPSRepeatCount"]:
                    counts[f"loci_where_the_mode_allele_equals_the_reference_lps_{when}"] += 1

        if hprc256_lookup_record is not None:
            counts["loci_to_write"] += 1
            for column_name, value in new_values.items():
                if value is not None:
                    num_values_to_write_by_column[column_name] += 1
            if staging_tsv_file is not None:
                write_staging_tsv_row(staging_tsv_file, locus_id, new_values)

    return {
        "counts": counts,
        "num_changed_values_by_column": num_changed_values_by_column,
        "num_values_to_write_by_column": num_values_to_write_by_column,
        "examples_of_loci_whose_interval_differs": examples_of_loci_whose_interval_differs,
        "examples_of_loci_that_would_be_set_to_null": examples_of_loci_that_would_be_set_to_null,
    }


def describe_fraction(numerator, denominator):
    """Returns e.g. "12,345 of 67,890 (18.2%)"."""
    return f"{numerator:,} of {denominator:,} ({numerator / denominator:.1%})" if denominator else f"{numerator:,} of 0"


def print_comparison(comparison, num_tsv_loci, table_id):
    """Prints what compare_catalog_table_rows_with_new_values found."""
    counts = comparison["counts"]
    print(f"{counts['loci_to_write']:,} of the TSV's {num_tsv_loci:,} loci are in {table_id}, which has "
          f"{counts['table_rows']:,} rows")
    print(f"Loci whose HPRC256_NarrowestInterval or HPRC256_NumIntervalsThatIncludeThisLocusId differs from the TSV's: "
          f"{counts['loci_whose_interval_differs']:,}")
    for locus_id, table_values, tsv_values in comparison["examples_of_loci_whose_interval_differs"]:
        print(f"  {locus_id}: {table_values} in {table_id}, {tsv_values} in the TSV")
    print(f"Loci that have a value in these columns but no row in the TSV, which the fill would set to NULL: "
          f"{counts['loci_that_would_be_set_to_null']:,}")
    for locus_id in comparison["examples_of_loci_that_would_be_set_to_null"]:
        print(f"  {locus_id}")
    print(f"Loci whose value would change, by column (of the {counts['table_rows']:,} rows of {table_id}):")
    for column_name, n in comparison["num_changed_values_by_column"].items():
        print(f"  {n:10,d}  {column_name}")
    print(f"Loci with at least one changed value: {counts['loci_with_a_changed_value']:,}")
    for when in "before", "after":
        num_loci_where_they_are_equal = counts[f"loci_where_the_mode_allele_equals_the_reference_lps_{when}"]
        num_loci_with_both = counts[f"loci_with_a_mode_allele_and_a_reference_lps_{when}"]
        print(f"The mode allele equals the reference LPS {when} the fill at "
              f"{describe_fraction(num_loci_where_they_are_equal, num_loci_with_both)} loci that have both")
    print_counts_of_rows_with_a_value_in_each_column("Counts to write", comparison["num_values_to_write_by_column"])


def list_problems_that_stop_the_fill(comparison, allow_setting_loci_without_a_tsv_row_to_null):
    """Returns the reasons not to fill the columns, from compare_catalog_table_rows_with_new_values's counts."""
    counts = comparison["counts"]
    problems = []
    if counts["loci_whose_interval_differs"]:
        problems.append(f"{counts['loci_whose_interval_differs']:,} loci have another HPRC256_NarrowestInterval or "
                        f"HPRC256_NumIntervalsThatIncludeThisLocusId in the TSV than in the table, so their new values "
                        f"would describe another interval than the one the table names.")
    if counts["loci_that_would_be_set_to_null"] and not allow_setting_loci_without_a_tsv_row_to_null:
        problems.append(f"{counts['loci_that_would_be_set_to_null']:,} loci have values in these columns but no row in "
                        f"the TSV, so the fill would set them to NULL. Pass "
                        f"--allow-setting-loci-without-a-tsv-row-to-null if that is intended.")
    return problems


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--hprc256-tsv", default=DEFAULT_HPRC256_TSV,
                        help="the per-locus HPRC256 LPS TSV that convert_multisample_LPS_table_to_allele_frequency_"
                             "histograms.py writes without stratification from the strict-lps table")
    parser.add_argument("--reference-fasta", default="~/hg38.fa", help="hg38 reference genome FASTA, indexed")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--allow-setting-loci-without-a-tsv-row-to-null", action="store_true",
                        help="Fill the columns even if some loci of the table have values in them but no row in the "
                             "TSV, which the fill sets to NULL")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report how the values would change, and the problems that would stop the fill")
    args = parser.parse_args()

    hprc256_lookup = parse_allele_histograms_from_tsv(args.hprc256_tsv, "HPRC256")
    print(f"Read {len(hprc256_lookup):,} loci from {args.hprc256_tsv}")
    reference_lps_repeat_count_by_locus = compute_hprc256_reference_lps_repeat_count_by_locus(
        {locus_id: record["narrowest_interval"] for locus_id, record in hprc256_lookup.items()}, args.reference_fasta)

    client = bigquery.Client(project=PROJECT_ID)
    table_id = args.table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    with tempfile.NamedTemporaryFile("wt", suffix=".tsv") as staging_tsv_file:
        comparison = compare_catalog_table_rows_with_new_values(
            iterate_over_hprc256_columns_of_catalog_table(client, catalog_table), hprc256_lookup,
            reference_lps_repeat_count_by_locus, staging_tsv_file=None if args.check_only else staging_tsv_file)
        print_comparison(comparison, len(hprc256_lookup), table_id)
        problems = list_problems_that_stop_the_fill(comparison, args.allow_setting_loci_without_a_tsv_row_to_null)
        if problems:
            sys.exit("ERROR: " + " ".join(problems) + " Nothing was changed.")
        if args.check_only:
            print("Nothing was changed")
            return

        staging_tsv_file.flush()
        fill_catalog_table_columns_from_tsv(client, catalog_table, staging_tsv_file.name,
                                            comparison["counts"]["loci_to_write"], HPRC256_LPS_COLUMN_NAMES,
                                            "hprc256_lps_columns_staging")
    table_counts = count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, HPRC256_LPS_COLUMN_NAMES)
    print_counts_of_rows_with_a_value_in_each_column(f"Counts in {table_id} after the update", table_counts)
    if table_counts != comparison["num_values_to_write_by_column"]:
        print("WARNING: these differ from the counts that were written")


if __name__ == "__main__":
    main()
