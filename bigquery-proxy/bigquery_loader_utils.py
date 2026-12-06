"""Helpers shared by the scripts that load or fill tables in BigQuery."""

import argparse
from array import array
import collections
import datetime
import gzip
import itertools
import json
import math
import os
import re

import ijson
from google.cloud import bigquery
import pandas as pd
from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif

from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count
from global_constants import ASM305_ALLELE_SIZE_COLUMN_NAMES, ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, \
    ASM305_STDEV_RANK_COLUMN_NAMES, HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, MAIN_BIGQUERY_TABLE_COLUMNS
from stdev_rank_by_motif import rank_stdev_among_loci_with_the_same_motif

PROJECT_ID = "cmg-analysis"
DATASET_ID = "tandem_repeat_explorer"


def read_website_table_id():
    """Returns the catalog table the website queries: the TABLE_ID constant in ../website/header_template.html."""
    header_template = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "website", "header_template.html")
    with open(header_template) as f:
        match = re.search(r"const TABLE_ID\s*=\s*'(catalog[^']*)'", f.read())
    if not match:
        raise SystemExit(f"No TABLE_ID constant found in {header_template}; pass --table-id")
    return match.group(1)


def read_lookup_json(lookup_path):
    """Returns a lookup JSON (LocusId -> lookup entry) such as those in ../data-prep/literature_review/, which can be
    gzipped, and prints its number of loci."""
    lookup_path = os.path.expanduser(lookup_path)
    with (gzip.open if lookup_path.endswith("gz") else open)(lookup_path, "rt") as f:
        lookup = json.load(f)
    print(f"Read {len(lookup):,d} loci from {lookup_path}")
    return lookup


def read_staging_rows_from_annotated_catalog_field(catalog_json_path, field_name):
    """Returns one staging table row for each annotated catalog locus where a field has a value: its LocusId and that
    value, under the field's name.

    Args:
        catalog_json_path (str): path of the annotated catalog JSON file, which can be gzipped
        field_name (str): the field, which every record must have (with None for loci without a value), and the name
            of the catalog table column it fills

    Returns:
        list: {"LocusId": ..., field_name: value} dicts, in catalog order, with decimal numbers read as floats

    Raises:
        SystemExit: if some records lack the field, or a LocusId with a value appears more than once
    """
    rows = []
    num_records = 0
    num_records_with_field = 0
    with (gzip.open if catalog_json_path.endswith("gz") else open)(catalog_json_path, "rb") as f:
        for record in ijson.items(f, "item", use_float=True):
            num_records += 1
            if field_name not in record:
                continue
            num_records_with_field += 1
            if record[field_name] is not None and record[field_name] != "":
                rows.append({"LocusId": record["LocusId"], field_name: record[field_name]})

    if num_records_with_field < num_records:
        raise SystemExit(f"{num_records - num_records_with_field:,} of the {num_records:,} records in "
                         f"{catalog_json_path} have no {field_name} field. Pass an annotated catalog built after "
                         f"the field was added.")

    duplicate_locus_ids = [locus_id for locus_id, count in collections.Counter(
        row["LocusId"] for row in rows).items() if count > 1]
    if duplicate_locus_ids:
        raise SystemExit(f"{len(duplicate_locus_ids):,} LocusIds appear more than once in {catalog_json_path}, "
                         f"eg. {duplicate_locus_ids[:3]}")

    return rows


def get_catalog_column_schema_fields(column_names):
    """Returns the SchemaFields of these catalog table columns, with the types declared in MAIN_BIGQUERY_TABLE_COLUMNS."""
    types = {c["name"]: c["type"] for c in MAIN_BIGQUERY_TABLE_COLUMNS}
    return [bigquery.SchemaField(name, types[name]) for name in column_names]


def build_staging_rows(lookup, column_names, get_column_values):
    """Returns one staging table row per locus in a lookup JSON: its LocusId and its values for these columns.

    Args:
        lookup (dict): LocusId -> lookup entry, as read from the lookup JSON
        column_names (list): the catalog table columns to fill
        get_column_values (function): returns {column name: value} for a lookup entry, the same values
            load_bigquery_main_table.py writes

    Returns:
        list: dicts with LocusId and every column in column_names

    Raises:
        SystemExit: if the values of an entry don't cover exactly the columns in column_names
    """
    rows = []
    for locus_id, entry in lookup.items():
        column_values = get_column_values(entry)
        if set(column_values) != set(column_names):
            raise SystemExit(f"The values {sorted(column_values)} don't match the columns declared in "
                             f"global_constants.py: {column_names}")
        rows.append({"LocusId": locus_id, **column_values})
    return rows


def build_fill_sql(catalog_table, staging_table, column_names):
    """Returns one MERGE statement that copies the staging table's values of these columns into the rows with the same
    LocusId and sets the columns to NULL in every other row that has a value. A single statement either applies fully
    or not at all, so a failure never leaves the live table with the columns cleared but not refilled."""
    copy = ", ".join(f"T.{c} = S.{c}" for c in column_names)
    clear = ", ".join(f"T.{c} = NULL" for c in column_names)
    has_value = " OR ".join(f"T.{c} IS NOT NULL" for c in column_names)
    return (f"MERGE `{catalog_table}` T USING `{staging_table}` S ON T.LocusId = S.LocusId "
            f"WHEN MATCHED THEN UPDATE SET {copy} "
            f"WHEN NOT MATCHED BY SOURCE AND ({has_value}) THEN UPDATE SET {clear}")


def count_locus_ids_in_catalog_table(client, catalog_table, locus_ids):
    """Returns how many of these LocusIds are in the catalog table, and the GB that the query scanned."""
    job = client.query(f"SELECT COUNT(*) AS n FROM `{catalog_table}` WHERE LocusId IN UNNEST(@locus_ids)",
                       job_config=bigquery.QueryJobConfig(query_parameters=[
                           bigquery.ArrayQueryParameter("locus_ids", "STRING", locus_ids)]))
    return list(job.result())[0]["n"], job.total_bytes_processed / 1e9


def add_missing_catalog_table_columns(client, catalog_table, column_names):
    """Adds the columns that the catalog table does not have yet, with the types declared in MAIN_BIGQUERY_TABLE_COLUMNS.

    Args:
        client (google.cloud.bigquery.Client): the BigQuery client
        catalog_table (str): the catalog table, as project.dataset.table
        column_names (list): the columns the table should have
    """
    table = client.get_table(catalog_table)
    existing_columns = {field.name for field in table.schema}
    new_fields = [field for field in get_catalog_column_schema_fields(column_names) if field.name not in existing_columns]
    if new_fields:
        table.schema = list(table.schema) + new_fields
        client.update_table(table, ["schema"])
        print(f"Added columns: {', '.join(field.name for field in new_fields)}")


def fill_catalog_table_columns(client, catalog_table, rows, column_names, staging_table_prefix):
    """Fills these columns of an existing catalog table from staging rows, without rebuilding the table:

      1. adds the columns the table does not have yet
      2. loads the rows into a temporary staging table
      3. runs the build_fill_sql MERGE, which copies the staging table's values into the rows with the same LocusId and
         sets the columns to NULL in every other row that has a value
      4. deletes the staging table

    Args:
        client (google.cloud.bigquery.Client): the BigQuery client
        catalog_table (str): the catalog table to fill, as project.dataset.table
        rows (list): staging rows (dicts with LocusId and every column in column_names), eg. returned by
            build_staging_rows or read_staging_rows_from_annotated_catalog_field
        column_names (list): the columns to fill
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
    """
    fill_catalog_table_columns_using_a_staging_table(
        client, catalog_table, column_names, staging_table_prefix, len(rows),
        lambda staging_table, schema: client.load_table_from_json(
            rows, staging_table, job_config=bigquery.LoadJobConfig(schema=schema)).result())


def fill_catalog_table_columns_from_tsv(client, catalog_table, tsv_path, num_rows, column_names, staging_table_prefix):
    """Fills these columns of an existing catalog table from an uncompressed TSV file, the way fill_catalog_table_columns
    does from staging rows.

    Args:
        client (google.cloud.bigquery.Client): the BigQuery client
        catalog_table (str): the catalog table to fill, as project.dataset.table
        tsv_path (str): uncompressed TSV with a header line and the columns LocusId and column_names, in that order;
            an empty value is NULL
        num_rows (int): the number of rows in the TSV, for the printed count of loaded rows
        column_names (list): the columns to fill
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
    """
    def load_staging_table(staging_table, schema):
        with open(tsv_path, "rb") as f:
            client.load_table_from_file(f, staging_table, job_config=bigquery.LoadJobConfig(
                source_format=bigquery.SourceFormat.CSV, field_delimiter="\t", skip_leading_rows=1, schema=schema,
            )).result()

    fill_catalog_table_columns_using_a_staging_table(
        client, catalog_table, column_names, staging_table_prefix, num_rows, load_staging_table)


def fill_catalog_table_columns_using_a_staging_table(client, catalog_table, column_names, staging_table_prefix,
                                                     num_rows, load_staging_table):
    """Adds the columns the catalog table does not have yet, loads a temporary staging table, copies its values into
    the catalog table with the build_fill_sql MERGE, and deletes the staging table.

    Args:
        client (google.cloud.bigquery.Client): the BigQuery client
        catalog_table (str): the catalog table to fill, as project.dataset.table
        column_names (list): the columns to fill
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
        num_rows (int): the number of rows being loaded, for the printed count of loaded rows
        load_staging_table (function): (staging table, schema) -> loads the rows into the staging table and waits
    """
    add_missing_catalog_table_columns(client, catalog_table, column_names)

    dataset_ref = catalog_table.rsplit(".", 1)[0]
    staging_table = f"{dataset_ref}.{staging_table_prefix}_{datetime.datetime.now().strftime('%Y%m%d_%H%M%S')}"
    try:
        load_staging_table(staging_table, [bigquery.SchemaField("LocusId", "STRING", mode="REQUIRED")]
                                          + get_catalog_column_schema_fields(column_names))
        print(f"Loaded {client.get_table(staging_table).num_rows:,} of {num_rows:,} rows into {staging_table}")
        client.query(build_fill_sql(catalog_table, staging_table, column_names)).result()
    finally:
        client.delete_table(staging_table, not_found_ok=True)


def count_staging_rows_with_a_value_in_each_column(rows, column_names):
    """Returns {column name: number of staging rows with a value in that column} for these columns."""
    return {c: sum(row[c] is not None for row in rows) for c in column_names}


def count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, column_names):
    """Returns {column name: number of rows of the catalog table with a value in that column} for these columns."""
    counts = ", ".join(f"COUNTIF({c} IS NOT NULL) AS {c}" for c in column_names)
    row = list(client.query(f"SELECT {counts} FROM `{catalog_table}`").result())[0]
    return {c: row[c] for c in column_names}


def print_counts_of_rows_with_a_value_in_each_column(title, counts):
    """Prints {column name: number of rows with a value in that column}."""
    print(f"{title}:")
    for column_name, n in counts.items():
        print(f"  {n:10,d}  {column_name}")


def add_or_update_catalog_table_columns_from_lookup_json(
        lookup_path, table_id, check_only, column_names, get_column_values, staging_table_prefix,
        count_values_in_staging_rows=None, count_values_in_catalog_table=None, print_counts=None,
        max_locus_ids_to_check=None):
    """The steps of the add_or_update_*_columns_in_catalog_table.py scripts: fills these columns of a catalog table from
    a lookup JSON with add_or_update_catalog_table_columns_from_staging_rows.

    Args:
        lookup_path (str): the lookup JSON (LocusId -> lookup entry), which can be gzipped
        table_id (str): see add_or_update_catalog_table_columns_from_staging_rows
        check_only (bool): see add_or_update_catalog_table_columns_from_staging_rows
        column_names (list): the columns to fill
        get_column_values (function): returns {column name: value} for a lookup entry
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
        count_values_in_staging_rows (function): see add_or_update_catalog_table_columns_from_staging_rows
        count_values_in_catalog_table (function): see add_or_update_catalog_table_columns_from_staging_rows
        print_counts (function): see add_or_update_catalog_table_columns_from_staging_rows
        max_locus_ids_to_check (int): see add_or_update_catalog_table_columns_from_staging_rows
    """
    add_or_update_catalog_table_columns_from_staging_rows(
        build_staging_rows(read_lookup_json(lookup_path), column_names, get_column_values), table_id, check_only,
        column_names, staging_table_prefix, count_values_in_staging_rows=count_values_in_staging_rows,
        count_values_in_catalog_table=count_values_in_catalog_table, print_counts=print_counts,
        max_locus_ids_to_check=max_locus_ids_to_check)


def add_or_update_catalog_table_columns_from_staging_rows(
        rows, table_id, check_only, column_names, staging_table_prefix, count_values_in_staging_rows=None,
        count_values_in_catalog_table=None, print_counts=None, max_locus_ids_to_check=None):
    """Fills these columns of a catalog table from staging rows with fill_catalog_table_columns, then checks that the
    table's counts match the input file's. With check_only, nothing is changed: it only reports how many of the input
    file's LocusIds are in the table, and the table's current counts.

    Args:
        rows (list): staging rows (dicts with LocusId and every column in column_names) read from the input file
        table_id (str): the catalog table to fill, or None for the one the website queries (read_website_table_id)
        check_only (bool): only report on the table, without changing it
        column_names (list): the columns to fill
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
        count_values_in_staging_rows (function): returns a dict of counts that summarizes the staging rows (default:
            the number of rows with a value in each column)
        count_values_in_catalog_table (function): (client, catalog_table) -> the same counts for the table's values
            (default: the number of rows with a value in each column)
        print_counts (function): (title, counts) -> prints the counts (default: one line per column)
        max_locus_ids_to_check (int): with check_only, how many of the input file's LocusIds to look for in the table
            (default: all of them)
    """
    if count_values_in_staging_rows is None:
        count_values_in_staging_rows = lambda rows: count_staging_rows_with_a_value_in_each_column(rows, column_names)
    if count_values_in_catalog_table is None:
        count_values_in_catalog_table = lambda client, catalog_table: \
            count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, column_names)
    if print_counts is None:
        print_counts = print_counts_of_rows_with_a_value_in_each_column

    input_file_counts = count_values_in_staging_rows(rows)
    print_counts("Counts in the input file", input_file_counts)

    client = bigquery.Client(project=PROJECT_ID)
    table_id = table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    if check_only:
        locus_ids = [row["LocusId"] for row in rows[:max_locus_ids_to_check]]
        n_found, gb_scanned = count_locus_ids_in_catalog_table(client, catalog_table, locus_ids)
        print(f"{n_found:,} of the input file's first {len(locus_ids):,} LocusIds are in {table_id} "
              f"({gb_scanned:.2f} GB scanned)")
        if set(column_names) <= {field.name for field in client.get_table(catalog_table).schema}:
            print_counts(f"Current counts in {table_id}", count_values_in_catalog_table(client, catalog_table))
        else:
            print(f"{table_id} doesn't have all of these columns yet: {', '.join(column_names)}")
        print("Nothing was changed")
        return

    fill_catalog_table_columns(client, catalog_table, rows, column_names, staging_table_prefix)
    table_counts = count_values_in_catalog_table(client, catalog_table)
    print_counts(f"Counts in {table_id} after the update", table_counts)
    if table_counts != input_file_counts:
        print(f"WARNING: these differ from the counts in the input file, which means some of its LocusIds are not "
              f"in {table_id}")


def run_script_that_fills_catalog_table_column_from_annotated_catalog_field(
        script_docstring, column_name, staging_table_prefix, **fill_options):
    """The command line of the add_*_column_to_catalog_table.py scripts that fill one catalog table column from the field
    of the same name in an annotated catalog: parses the arguments (the annotated catalog, --table-id and --check-only),
    reads the loci that have a value with read_staging_rows_from_annotated_catalog_field, and fills the column with
    add_or_update_catalog_table_columns_from_staging_rows.

    Args:
        script_docstring (str): the script's docstring, shown by --help
        column_name (str): the annotated catalog field, and the catalog table column it fills
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
        **fill_options: passed on to add_or_update_catalog_table_columns_from_staging_rows (count_values_in_staging_rows,
            count_values_in_catalog_table, print_counts, max_locus_ids_to_check)
    """
    parser = argparse.ArgumentParser(description=script_docstring, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("catalog_json", help=f"Annotated catalog JSON file that has the {column_name} field")
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true",
                        help="Only report how many of the catalog's LocusIds that have a value are in the table")
    args = parser.parse_args()

    rows = read_staging_rows_from_annotated_catalog_field(os.path.expanduser(args.catalog_json), column_name)
    print(f"Read {len(rows):,} loci that have a {column_name} value from {args.catalog_json}")
    add_or_update_catalog_table_columns_from_staging_rows(
        rows, args.table_id, args.check_only, [column_name], staging_table_prefix, **fill_options)


def create_or_replace_keep_best_non_overlapping_loci_function(client, project_id, dataset_id):
    """Creates the stored BigQuery function that the website's "longest" and "purest" export options call.

    The function gets the loci of one overlap group (one OverlapGroupId), ordered best first, and returns the ids of
    the loci to export: each locus that doesn't overlap a locus it already kept. An overlap group is a chain of loci
    (A overlaps B and B overlaps C, even when A and C don't touch), so keeping just the best locus of each group would
    also leave out loci that overlap nothing that was kept. The export query can't define this function itself,
    because the proxy (main.py) wraps that query in EXPORT DATA ... AS <query>, which accepts only a single query.

    Args:
        client (google.cloud.bigquery.Client): the BigQuery client
        project_id (str): the BigQuery project
        dataset_id (str): the dataset that holds the catalog tables
    """
    # BigQuery passes INT64 values to JavaScript as strings, hence Number(), which is exact for integers up to 2^53
    client.query(f'''
        CREATE OR REPLACE FUNCTION `{project_id}.{dataset_id}.keep_best_non_overlapping_loci`(
            loci ARRAY<STRUCT<id INT64, start_0based INT64, end_1based INT64>>)
        RETURNS ARRAY<INT64>
        LANGUAGE js AS r"""
            const kept = [];
            for (const locus of loci) {{
                const start = Number(locus.start_0based), end = Number(locus.end_1based);
                if (kept.every(k => start >= k.end || end <= k.start)) {{
                    kept.push({{id: Number(locus.id), start: start, end: end}});
                }}
            }}
            return kept.map(k => k.id);
        """
    ''').result()


def get_tanudisastro_2024_column_values(tanudisastro_2024_lookup_entry):
    """Returns the Tanudisastro2024_* column values for one locus of the Tanudisastro lookup JSON.

    Both load_bigquery_main_table.py and add_or_update_tanudisastro_2024_columns_in_catalog_table.py use this, so a
    table filled either way holds the same values.

    Args:
        tanudisastro_2024_lookup_entry (dict): the lookup's entry for the locus, written by
            ../data-prep/literature_review/Tanudisastro_2024/generate_Tanudisastro_2024_lookup_json.py

    Returns:
        dict: column name -> value, with Tanudisastro2024_Details as a JSON string
    """
    return {
        "Tanudisastro2024_SignificantCellTypes": tanudisastro_2024_lookup_entry["SignificantCellTypes"],
        "Tanudisastro2024_MinPvalue": tanudisastro_2024_lookup_entry["MinPvalue"],
        "Tanudisastro2024_Details": json.dumps(tanudisastro_2024_lookup_entry["Details"]),
        "Tanudisastro2024_FineMappingMaxPIP": tanudisastro_2024_lookup_entry["FineMappingMaxPIP"],
        "Tanudisastro2024_ChromatinAccessibilityCellTypes": tanudisastro_2024_lookup_entry["ChromatinAccessibilityCellTypes"],
    }


def get_zhang_2025_column_values(zhang_2025_lookup_entry):
    """Returns the Zhang2025_* column values for one locus of the Zhang 2025 lookup JSON.

    Both load_bigquery_main_table.py and add_or_update_zhang_2025_columns_in_catalog_table.py use this, so a table
    filled either way holds the same values.

    Args:
        zhang_2025_lookup_entry (dict): the lookup's entry for the locus, written by
            ../data-prep/literature_review/Zhang_2025/generate_Zhang_2025_lookup_json.py

    Returns:
        dict: column name -> value, with Zhang2025_Details as a JSON string
    """
    return {
        "Zhang2025_LengthEffectTestResult": zhang_2025_lookup_entry["LengthEffectTestResult"],
        "Zhang2025_LengthEffectSlope": zhang_2025_lookup_entry["LengthEffectSlope"],
        "Zhang2025_LengthEffectFDR": zhang_2025_lookup_entry["LengthEffectFDR"],
        "Zhang2025_Details": json.dumps(zhang_2025_lookup_entry["Details"]),
    }


def get_garg_2019_and_2020_column_values(garg_lookup_entry):
    """Returns the Garg2019_* and Garg2020_* column values for one locus of the Garg 2019 and 2020 DMR lookup JSON.

    Both load_bigquery_main_table.py and add_or_update_garg_2019_and_2020_columns_in_catalog_table.py use this, so a
    table filled either way holds the same values.

    Args:
        garg_lookup_entry (dict): the lookup's entry for the locus, written by
            ../data-prep/literature_review/Garg_2019_and_2020/generate_Garg_2019_and_2020_DMR_lookup_json.py, with a
            list of DMRs for each of Garg2019_AutismDMRs, Garg2019_SchizophreniaDMRs and Garg2020_DMRs that the locus
            matched

    Returns:
        dict: column name -> value, with the *Details columns as JSON strings, and None for the columns of a dataset
            the locus didn't match
    """
    def get_methylation_change(dmrs):
        return ",".join(sorted({dmr["methylationChange"] for dmr in dmrs})) if dmrs else None

    autism_dmrs = garg_lookup_entry.get("Garg2019_AutismDMRs")
    schizophrenia_dmrs = garg_lookup_entry.get("Garg2019_SchizophreniaDMRs")
    garg_2020_dmrs = garg_lookup_entry.get("Garg2020_DMRs")
    return {
        "Garg2019_AutismDMRMethylationChange": get_methylation_change(autism_dmrs),
        "Garg2019_AutismDMRDetails": json.dumps(autism_dmrs) if autism_dmrs else None,
        "Garg2019_SchizophreniaDMRMethylationChange": get_methylation_change(schizophrenia_dmrs),
        "Garg2019_SchizophreniaDMRDetails": json.dumps(schizophrenia_dmrs) if schizophrenia_dmrs else None,
        "Garg2020_NumIndividualsWithDMR": max(
            dmr["numIndividualsWithDMR"] for dmr in garg_2020_dmrs) if garg_2020_dmrs else None,
        "Garg2020_DMRDetails": json.dumps(garg_2020_dmrs) if garg_2020_dmrs else None,
    }


def compute_interval_span(interval_str):
    """Returns ``end - start`` for an "{chrom}:{start}-{end}" interval, or a large
    sentinel for malformed/missing values so they sort last when picking narrowest."""
    if not isinstance(interval_str, str) or not interval_str or ":" not in interval_str:
        return float("inf")
    _, range_part = interval_str.split(":", 1)
    if "-" not in range_part:
        return float("inf")
    start_s, end_s = range_part.split("-", 1)
    try:
        return int(end_s) - int(start_s)
    except ValueError:
        return float("inf")


def parse_all_samples_distribution_column(tsv_path, expected_column, narrowest_interval_by_locus=None):
    """Read the bare 'All samples' distribution column (named `expected_column`) from a
    stratified TSV produced by compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py.

    The TSV emits multiple rows per locus_id (one per TRGT interval). When
    ``narrowest_interval_by_locus`` is provided (a ``{locus_id: interval}`` map
    typically built from the LPS stratified TSV), this function pins each locus to
    that interval so the main catalog row's HPRC256_NarrowestInterval,
    HPRC256_AlleleHistogram, HPRC256_AlleleSizeAndPurityDistribution, and
    HPRC256_AlleleSizeAndMethylationDistribution all reflect the same TRGT
    interval. If the map is missing a locus, or the locus's narrowest interval is
    absent from this TSV, the function falls back to picking the narrowest
    interval present in this TSV (deterministic tie-break on interval string).

    Returns a {locus_id: {"distribution": distribution_string, "interval": interval_string}} dict (skipping rows where
    the column is empty), where "interval" is the TRGT interval the distribution came from.
    """
    print(f"Parsing {expected_column} from {tsv_path}")
    result = {}
    best_key = {}  # locus_id -> (preference_rank, span, interval_str) for deterministic tie-break
    pinned_count = 0
    fallback_count = 0
    with gzip.open(os.path.expanduser(tsv_path), "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if expected_column not in header:
            raise ValueError(
                f"Column '{expected_column}' not found in {tsv_path}. "
                f"Header: {header[:5]}..."
            )
        col_idx = header.index(expected_column)
        # The compute_allele_size_purity script writes columns in order:
        # locus_id, interval, vc, trid, AlleleSizeAndPurityDistribution, ...
        # Fall back to col 0 if 'interval' isn't present (older format).
        interval_col_idx = header.index("interval") if "interval" in header else None
        # Same tie-break as the LPS table: two records can share an interval and differ only in TRID.
        trid_col_idx = header.index("trid") if "trid" in header else None
        for line in f:
            fields = line.rstrip("\n").split("\t")
            value = fields[col_idx] if col_idx < len(fields) else ""
            if not value:
                continue
            locus_id = fields[0]
            interval_str = ""
            if interval_col_idx is not None and interval_col_idx < len(fields):
                interval_str = fields[interval_col_idx]
            # Preference rank: 0 = matches the LPS narrowest pin; 1 = pinned but
            # we haven't matched the exact interval yet (treat like fallback);
            # 2 = no pin provided. Lower rank wins.
            preferred = (
                narrowest_interval_by_locus is not None
                and locus_id in narrowest_interval_by_locus
                and interval_str == narrowest_interval_by_locus[locus_id]
            )
            if preferred:
                preference_rank = 0
            elif narrowest_interval_by_locus is not None and locus_id in narrowest_interval_by_locus:
                preference_rank = 1
            else:
                preference_rank = 2
            trid_str = ""
            if trid_col_idx is not None and trid_col_idx < len(fields):
                trid_str = fields[trid_col_idx]
            # Deterministic tie-break: (rank, span, interval_str, trid_str) ascending.
            key = (preference_rank, compute_interval_span(interval_str), interval_str, trid_str)
            current = best_key.get(locus_id)
            if current is None or key < current:
                result[locus_id] = {"distribution": value, "interval": interval_str}
                best_key[locus_id] = key
        # Count which loci ended up pinned (rank 0) vs fallback for telemetry.
        for locus_id, key in best_key.items():
            if key[0] == 0:
                pinned_count += 1
            else:
                fallback_count += 1
    print(
        f"Parsed {len(result):,d} records from {tsv_path}"
        + (f" ({pinned_count:,d} pinned to LPS narrowest, {fallback_count:,d} fell back)"
           if narrowest_interval_by_locus is not None else "")
    )
    return result


def parse_hprc256_motif_frequencies_tsv(tsv_path, narrowest_interval_by_locus):
    """Returns each locus's HPRC256 motif frequency columns, from its row of the HPRC256 motif frequencies TSV at its
    HPRC256_NarrowestInterval.

    The TSV, written by ../data-prep/hprc-lps/compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py,
    has the columns LocusId, interval and HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, and one row per (LocusId, interval),
    so a LocusId that HPRC256 genotyped in several TRGT intervals has several rows. Keeping only the row at the locus's
    narrowest interval makes these columns describe the same interval as the catalog row's HPRC256 longest pure segment
    (LPS) statistics. Its total-length statistics (HPRC256TotalLength_Interval) and methylation distribution
    (HPRC256_MethylationInterval) can come from other intervals.

    Only the kept rows are checked for duplicates: a LocusId has one narrowest interval, so a second kept row for it is
    a second row with the same (LocusId, interval). Checking every row would mean holding millions of keys in memory,
    and duplicates among the rows that aren't kept can't change the result.

    Args:
        tsv_path (str): the gzipped TSV
        narrowest_interval_by_locus (dict): LocusId -> HPRC256_NarrowestInterval

    Returns:
        dict: LocusId -> {column name: value} for the columns in HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, with ints for
            HPRC256_NumUniqueMotifs and HPRC256_NumHaplotypesCountedInMotifFrequencies. Loci that are not in
            narrowest_interval_by_locus, or that have no row at their narrowest interval, are left out.

    Raises:
        SystemExit: if the header is not exactly LocusId, interval and HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES, or if a
            (LocusId, interval) that is kept appears more than once
    """
    expected_header = ["LocusId", "interval"] + HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES
    motif_frequencies_column, num_unique_motifs_column, num_haplotypes_column = HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES
    print(f"Parsing HPRC256 motif frequencies from {tsv_path}")
    motif_frequencies_by_locus = {}
    num_rows_read = 0
    with gzip.open(os.path.expanduser(tsv_path), "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != expected_header:
            raise SystemExit(f"The header of {tsv_path} is {header}, but should be {expected_header}")
        for line in f:
            num_rows_read += 1
            locus_id, interval, motif_frequencies, num_unique_motifs, num_haplotypes = line.rstrip("\n").split("\t")
            if interval != narrowest_interval_by_locus.get(locus_id):
                continue
            if locus_id in motif_frequencies_by_locus:
                raise SystemExit(f"{tsv_path} has more than one row for LocusId {locus_id} and interval {interval}")
            motif_frequencies_by_locus[locus_id] = {
                motif_frequencies_column: motif_frequencies,
                num_unique_motifs_column: int(num_unique_motifs),
                num_haplotypes_column: int(num_haplotypes),
            }
    print(f"Read {num_rows_read:,d} rows from {tsv_path}, and kept the row at the HPRC256_NarrowestInterval of "
          f"{len(motif_frequencies_by_locus):,d} of the {len(narrowest_interval_by_locus):,d} loci with an "
          f"HPRC256_NarrowestInterval")
    return motif_frequencies_by_locus


def parse_asm305_motif_frequencies_tsv(tsv_path):
    """Returns each locus's Asm305 motif frequency columns.

    The TSV, written by ../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
    concatenate-chromosomes, has the columns LocusId and ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, and one row per locus
    with at least one counted motif piece. Its counts cover the locus's own interval.

    Args:
        tsv_path (str): the gzipped TSV

    Returns:
        dict: LocusId -> {column name: value} for the columns in ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, with ints for
            Asm305_NumUniqueMotifs and Asm305_NumHaplotypesCountedInMotifFrequencies

    Raises:
        SystemExit: if the header is not exactly LocusId and ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES, or if a LocusId
            appears more than once
    """
    expected_header = ["LocusId"] + ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES
    motif_frequencies_column, num_unique_motifs_column, num_haplotypes_column = ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES
    print(f"Parsing Asm305 motif frequencies from {tsv_path}")
    motif_frequencies_by_locus = {}
    with gzip.open(os.path.expanduser(tsv_path), "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != expected_header:
            raise SystemExit(f"The header of {tsv_path} is {header}, but should be {expected_header}")
        for line in f:
            locus_id, motif_frequencies, num_unique_motifs, num_haplotypes = line.rstrip("\n").split("\t")
            if locus_id in motif_frequencies_by_locus:
                raise SystemExit(f"{tsv_path} has more than one row for LocusId {locus_id}")
            motif_frequencies_by_locus[locus_id] = {
                motif_frequencies_column: motif_frequencies,
                num_unique_motifs_column: int(num_unique_motifs),
                num_haplotypes_column: int(num_haplotypes),
            }
    print(f"Read {len(motif_frequencies_by_locus):,d} rows from {tsv_path}")
    return motif_frequencies_by_locus


# The Asm305 standard deviation columns that ASM305_STDEV_RANK_COLUMN_NAMES rank, in its order: each one's
# RankByMotif, RankTotalNumberByMotif and RankPercentile columns
ASM305_STDEV_COLUMN_NAMES = ["Asm305_Stdev", "Asm305TotalLength_Stdev"]


def rank_asm305_stdev_values_among_loci_with_the_same_motif(stdev_values, canonical_motifs):
    """Ranks each locus's Asm305 standard deviation among the loci with the same canonical motif, the way
    load_bigquery_main_table.py ranks the HPRC256 ones: with
    stdev_rank_by_motif.rank_stdev_among_loci_with_the_same_motif, over every locus that has a standard deviation.

    Args:
        stdev_values (sequence): each locus's standard deviation (float), or NaN for a locus without one, which is left
            out of the ranking and of the totals
        canonical_motifs (list): each locus's canonical motif (compute_canonical_motif of its LocusId's motif), in the
            same order

    Returns:
        tuple: (rank, total, percentile) numpy arrays of floats with one value per locus, in the same order: the values
            of rank_stdev_among_loci_with_the_same_motif, or NaN for a locus without a standard deviation
    """
    stdev = pd.Series(stdev_values, dtype=float)
    has_stdev = stdev.notna()
    rank, total, percentile = rank_stdev_among_loci_with_the_same_motif(
        stdev[has_stdev], pd.Series(canonical_motifs, dtype=object)[has_stdev])
    return tuple(values.reindex(stdev.index).to_numpy(dtype=float) for values in (rank, total, percentile))


def format_asm305_stdev_rank_values_text(rank, total, percentile):
    """Returns a locus's rank, total and percentile from rank_asm305_stdev_values_among_loci_with_the_same_motif as
    "{rank}\\t{total}\\t{percentile}", with the percentile written so that float() gives it back exactly, or "\\t\\t"
    (3 empty values) for a locus without a standard deviation."""
    if math.isnan(rank):
        return "\t\t"
    return f"{int(rank)}\t{int(total)}\t{float(percentile)!r}"


def iterate_over_asm305_allele_size_histograms_and_statistics_tsv(tsv_path):
    """Yields the header of the Asm305 allele size histograms and statistics TSV, then each row's fields.

    Raises:
        SystemExit: if the header doesn't start with LocusId or lacks a column of ASM305_ALLELE_SIZE_COLUMN_NAMES, or if
            a row doesn't have as many columns as the header
    """
    with gzip.open(os.path.expanduser(tsv_path), "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        missing_columns = [c for c in ASM305_ALLELE_SIZE_COLUMN_NAMES if c not in header]
        if header[0] != "LocusId" or missing_columns:
            raise SystemExit(f"The header of {tsv_path} should start with LocusId and have the columns "
                             f"{ASM305_ALLELE_SIZE_COLUMN_NAMES}, but it starts with {header[0]} and lacks "
                             f"{missing_columns}")
        yield header
        for line_number, line in enumerate(f, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise SystemExit(f"Line {line_number:,d} of {tsv_path} has {len(fields)} columns instead of "
                                 f"{len(header)}")
            yield fields


def parse_asm305_allele_size_histograms_and_statistics_tsv(tsv_path):
    """Returns each locus's Asm305 allele size columns: the 48 allele size statistics (24 of the longest pure segment
    (LPS) sizes and 24 of the total length sizes) and the ranks of the two standard deviations among the loci with the
    same motif.

    The TSV, written by ../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
    concatenate-chromosomes, has the columns LocusId and 48 allele size statistics named like the HPRC256_ and
    HPRC256TotalLength_ catalog columns, with the prefixes Asm305_ and Asm305TotalLength_, and one row per locus with at
    least one called haplotype. The columns in ASM305_ALLELE_SIZE_COLUMN_NAMES (all 48) are kept. The ranks
    (ASM305_STDEV_RANK_COLUMN_NAMES) are computed here by rank_asm305_stdev_values_among_loci_with_the_same_motif over
    every locus of the TSV that has the standard deviation, so that load_bigquery_main_table.py and
    add_or_update_asm305_columns_in_catalog_table.py both get them from this one place.

    The values are kept as text, which convert_asm305_allele_size_values converts, since dicts of the converted values
    of the 5.6 million Asm305 loci would take more than twice the memory. The TSV is read twice: first to rank the
    standard deviations, then to build each locus's text with its ranks. Appending the ranks to text built in one pass
    would make every string again, and the replaced strings' memory mostly stays with the process (with 6 of the 48
    statistics, that raised the peak from 2.0 to 3.6 GiB). For the 5.6 million loci, the returned dict holds 2.2 GiB
    (0.3 GiB of it the ranks), and reading takes about 40 seconds (measured on 2026-12-05).

    Args:
        tsv_path (str): the gzipped TSV

    Returns:
        dict: LocusId -> the tab-separated values of the columns in ASM305_ALLELE_SIZE_COLUMN_NAMES and then
            ASM305_STDEV_RANK_COLUMN_NAMES, in that order, with an empty value where the TSV's value is empty and for
            the ranks of an empty standard deviation

    Raises:
        SystemExit: if the header doesn't start with LocusId or lacks a column of ASM305_ALLELE_SIZE_COLUMN_NAMES, if a
            row doesn't have as many columns as the header, or if a LocusId appears more than once
    """
    print(f"Parsing Asm305 allele size histograms and statistics from {tsv_path}")

    # First pass: each locus's canonical motif and standard deviations (NaN where empty), in the TSV's order. An array
    # of floats takes 8 bytes per locus, where a list of Python floats would take 32.
    canonical_motifs = []
    canonical_motif_by_motif = {}
    stdev_values_by_column = [array("d") for _ in ASM305_STDEV_COLUMN_NAMES]
    rows = iterate_over_asm305_allele_size_histograms_and_statistics_tsv(tsv_path)
    header = next(rows)
    stdev_column_indices = [header.index(column_name) for column_name in ASM305_STDEV_COLUMN_NAMES]
    for fields in rows:
        # About 260,000 distinct motifs, so each one's canonical motif is computed once
        motif = fields[0].rsplit("-", 1)[-1]
        if motif not in canonical_motif_by_motif:
            canonical_motif_by_motif[motif] = compute_canonical_motif(motif)
        canonical_motifs.append(canonical_motif_by_motif[motif])
        for stdev_values, column_index in zip(stdev_values_by_column, stdev_column_indices):
            stdev_values.append(float(fields[column_index]) if fields[column_index] else math.nan)

    rank_total_and_percentile_by_stdev_column = []
    for stdev_column_name, stdev_values in zip(ASM305_STDEV_COLUMN_NAMES, stdev_values_by_column):
        print(f"Ranking {stdev_column_name} among the loci with the same motif")
        rank_total_and_percentile_by_stdev_column.append(
            rank_asm305_stdev_values_among_loci_with_the_same_motif(stdev_values, canonical_motifs))

    # Second pass: each locus's kept values and ranks, as one string. The rows are in the same order as in the first
    # pass, so a row's position gives its ranks.
    allele_size_values_text_by_locus = {}
    rows = iterate_over_asm305_allele_size_histograms_and_statistics_tsv(tsv_path)
    header = next(rows)
    kept_column_indices = [header.index(column_name) for column_name in ASM305_ALLELE_SIZE_COLUMN_NAMES]
    for position, fields in enumerate(rows):
        locus_id = fields[0]
        if locus_id in allele_size_values_text_by_locus:
            raise SystemExit(f"{tsv_path} has more than one row for LocusId {locus_id}")
        allele_size_values_text_by_locus[locus_id] = "\t".join(
            [fields[i] for i in kept_column_indices] + [
                format_asm305_stdev_rank_values_text(rank[position], total[position], percentile[position])
                for rank, total, percentile in rank_total_and_percentile_by_stdev_column])
    print(f"Read {len(allele_size_values_text_by_locus):,d} rows from {tsv_path}")
    return allele_size_values_text_by_locus


# Each Asm305 allele size and rank column, in the order of the values of a
# parse_asm305_allele_size_histograms_and_statistics_tsv lookup, with the function that converts its text value to the
# type declared in MAIN_BIGQUERY_TABLE_COLUMNS
ASM305_ALLELE_SIZE_AND_STDEV_RANK_COLUMN_NAMES_AND_CONVERTERS = [
    (field.name, {"STRING": str, "FLOAT": float, "INTEGER": int}[field.field_type])
    for field in get_catalog_column_schema_fields(ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES)]


def convert_asm305_allele_size_values(values_text):
    """Returns {column name: value} for the columns in ASM305_ALLELE_SIZE_COLUMN_NAMES and ASM305_STDEV_RANK_COLUMN_NAMES
    from a value of a parse_asm305_allele_size_histograms_and_statistics_tsv lookup, with the types declared in
    MAIN_BIGQUERY_TABLE_COLUMNS (strings for the histograms, and ints or floats for the other statistics and the ranks),
    and None for the empty values."""
    return {column_name: convert(value) if value else None
            for (column_name, convert), value in zip(ASM305_ALLELE_SIZE_AND_STDEV_RANK_COLUMN_NAMES_AND_CONVERTERS,
                                                     values_text.split("\t"))}


def compute_reference_lps_repeat_count_in_interval(chrom_sequence, interval, motif):
    """Returns the longest pure segment of a motif in the reference sequence of a TRGT interval.

    Args:
        chrom_sequence (str): the reference sequence of the interval's chromosome
        interval (str): "{chrom}:{start_0based}-{end_1based}", as in HPRC256_NarrowestInterval
        motif (str): the repeat motif

    Returns:
        int: the number of copies (see compute_longest_pure_segment_repeat_count)
    """
    start_0based, end_1based = map(int, interval.split(":", 1)[1].split("-"))
    return compute_longest_pure_segment_repeat_count(chrom_sequence[start_0based:end_1based], motif)


def describe_hprc256_per_sample_data_tsv(per_sample_data_tsv):
    """Returns the lines at the top of a reference allele trgt-lps TSV that name the HPRC256 per-sample data file it
    was built from, and that file's size in bytes, which changes whenever the file is written again from new data.
    """
    return [f"##source_per_sample_data_tsv_name={os.path.basename(per_sample_data_tsv)}",
            f"##source_per_sample_data_tsv_size_in_bytes={os.path.getsize(os.path.expanduser(per_sample_data_tsv))}"]


def check_that_hprc256_reference_allele_trgt_lps_tsv_matches_the_per_sample_data(tsv_path, per_sample_data_tsv):
    """Exits with a message unless the reference allele trgt-lps TSV was built from this HPRC256 per-sample data file.

    The TSV lists only the reference alleles whose trgt-lps value differs from the strict count, so a TSV built from
    older HPRC256 data would apply stale values without any other error.

    Args:
        tsv_path (str): the TSV that read_hprc256_reference_allele_trgt_lps_values reads
        per_sample_data_tsv (str): the HPRC256 per-sample data file of the HPRC256 data being loaded
    """
    with gzip.open(os.path.expanduser(tsv_path), "rt") as tsv_file:
        source_lines = [line.rstrip("\n") for line in itertools.takewhile(lambda line: line.startswith("##"), tsv_file)]
    expected_source_lines = describe_hprc256_per_sample_data_tsv(per_sample_data_tsv)
    if source_lines != expected_source_lines:
        comparison_script = os.path.abspath(os.path.join(
            os.path.dirname(__file__), "..", "data-prep", "hprc-lps",
            "compare_trgt_lps_values_to_lps_recomputed_from_HPRC256_allele_sequences.py"))
        raise SystemExit(
            f"ERROR: {tsv_path} was not built from {per_sample_data_tsv}: it names {source_lines or 'no source file'}, "
            f"but the per-sample data file is {expected_source_lines}. Rebuild it (about 26 minutes) with\n"
            f"  python3 {comparison_script} --per-sample-data-tsv {os.path.abspath(os.path.expanduser(per_sample_data_tsv))} "
            f"--reference-allele-trgt-lps-values-tsv {os.path.abspath(os.path.expanduser(tsv_path))} "
            f"--output-prefix <folder for its reports>/all_rows")


def read_hprc256_reference_allele_trgt_lps_values(tsv_path):
    """Returns {(LocusId, interval): the trgt-lps value of the reference allele} from the TSV that
    data-prep/hprc-lps/compare_trgt_lps_values_to_lps_recomputed_from_HPRC256_allele_sequences.py writes, which lists
    only the (LocusId, interval) pairs where that value differs from compute_longest_pure_segment_repeat_count's.
    """
    reference_allele_trgt_lps_values = {}
    with gzip.open(os.path.expanduser(tsv_path), "rt") as tsv_file:
        # Skips the lines that name the per-sample data file it was built from (see
        # check_that_hprc256_reference_allele_trgt_lps_tsv_matches_the_per_sample_data)
        header = next(line for line in tsv_file if not line.startswith("##")).rstrip("\n").split("\t")
        if header != ["LocusId", "interval", "reference_allele_strict_lps", "reference_allele_trgt_lps"]:
            raise SystemExit(f"Unexpected header in {tsv_path}: {header}")
        for line in tsv_file:
            locus_id, interval, _, trgt_lps_value = line.rstrip("\n").split("\t")
            reference_allele_trgt_lps_values[(locus_id, interval)] = int(trgt_lps_value)
    print(f"Read {len(reference_allele_trgt_lps_values):,d} rows from {tsv_path}")
    return reference_allele_trgt_lps_values


def compute_hprc256_reference_lps_repeat_count(chrom_sequence, interval, locus_id, reference_allele_trgt_lps_values):
    """Returns HPRC256_ReferenceLPSRepeatCount: the reference allele's value on the HPRC256 LPS histograms of a locus.

    The histograms count trgt-lps values, so this is the trgt-lps value of the HPRC256 samples that carry the
    reference allele at the interval. trgt-lps gives most alleles the largest number of consecutive copies of the motif
    (compute_longest_pure_segment_repeat_count), but it joins two long runs across a small interruption, leaves out a
    copy followed by an extra base, and counts some short runs as 0, so reference_allele_trgt_lps_values holds the
    reference alleles whose trgt-lps value differs from that count. Every other locus, including one where no sample
    carries the reference allele, gets the count from the reference sequence.

    Args:
        chrom_sequence (str): the reference sequence of the interval's chromosome
        interval (str): "{chrom}:{start_0based}-{end_1based}", as in HPRC256_NarrowestInterval
        locus_id (str): the LocusId, e.g. "4-93448788-93448861-CCCTT"
        reference_allele_trgt_lps_values (dict): from read_hprc256_reference_allele_trgt_lps_values

    Returns:
        int: the number of copies
    """
    trgt_lps_value = reference_allele_trgt_lps_values.get((locus_id, interval))
    if trgt_lps_value is not None:
        return trgt_lps_value
    return compute_reference_lps_repeat_count_in_interval(chrom_sequence, interval, locus_id.split("-")[-1])
