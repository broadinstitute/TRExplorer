"""Helpers shared by the scripts that load or fill tables in BigQuery."""

import argparse
from array import array
import collections
import datetime
import gzip
import json
import math
import os
import re
import shutil
import tempfile

import ijson
from google.cloud import bigquery
import pandas as pd
import pyfaidx
from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif
import tqdm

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
    report_on_or_fill_catalog_table_columns(
        table_id, check_only, column_names, input_file_counts, [row["LocusId"] for row in rows[:max_locus_ids_to_check]],
        lambda client, catalog_table: fill_catalog_table_columns(client, catalog_table, rows, column_names,
                                                                 staging_table_prefix),
        count_values_in_catalog_table, print_counts)


def report_on_or_fill_catalog_table_columns(table_id, check_only, column_names, input_file_counts, locus_ids_to_check,
                                            fill_columns, count_values_in_catalog_table, print_counts):
    """The part of the add_or_update_*_columns_in_catalog_table.py scripts that acts on the table. With check_only, it
    reports how many of locus_ids_to_check are in the table and the table's current counts, and changes nothing.
    Otherwise it fills the columns and checks that the table's counts match input_file_counts.

    Args:
        table_id (str): the catalog table, or None for the one the website queries (read_website_table_id)
        check_only (bool): only report on the table, without changing it
        column_names (list): the columns to fill
        input_file_counts (dict): the input file's counts, as count_values_in_catalog_table returns them for the table
        locus_ids_to_check (list): with check_only, the input file's LocusIds to look for in the table
        fill_columns (function): (client, catalog_table) -> fills the columns
        count_values_in_catalog_table (function): (client, catalog_table) -> the table's counts
        print_counts (function): (title, counts) -> prints the counts
    """
    client = bigquery.Client(project=PROJECT_ID)
    table_id = table_id or read_website_table_id()
    catalog_table = f"{PROJECT_ID}.{DATASET_ID}.{table_id}"
    print(f"Catalog table: {catalog_table}")

    if check_only:
        n_found, gb_scanned = count_locus_ids_in_catalog_table(client, catalog_table, locus_ids_to_check)
        print(f"{n_found:,} of the input file's first {len(locus_ids_to_check):,} LocusIds are in {table_id} "
              f"({gb_scanned:.2f} GB scanned)")
        if set(column_names) <= {field.name for field in client.get_table(catalog_table).schema}:
            print_counts(f"Current counts in {table_id}", count_values_in_catalog_table(client, catalog_table))
        else:
            print(f"{table_id} doesn't have all of these columns yet: {', '.join(column_names)}")
        print("Nothing was changed")
        return

    fill_columns(client, catalog_table)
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


def run_script_that_fills_catalog_table_columns_from_tsv(script_docstring, column_names, staging_table_prefix,
                                                         check_only_max_loci=10000):
    """The command line of the add_or_update_*_columns_in_catalog_table.py scripts that fill columns from a gzipped
    per-locus TSV with the header LocusId + column_names: parses the arguments (the TSV, --table-id and --check-only),
    counts the TSV's rows and its non-empty values per column while checking its header, and with --check-only only
    reports how many of its first check_only_max_loci LocusIds are in the table. Otherwise it decompresses the TSV to a
    temporary file, fills the columns with fill_catalog_table_columns_from_tsv (which makes loci missing from the TSV
    NULL), and checks that the table's counts of non-NULL values per column match the TSV's.

    Args:
        script_docstring (str): the script's docstring, shown by --help
        column_names (list): the columns to fill, in the TSV's order
        staging_table_prefix (str): name of the staging table, before the timestamp that makes it unique
        check_only_max_loci (int): with --check-only, how many of the TSV's LocusIds to look for in the table
    """
    parser = argparse.ArgumentParser(description=script_docstring, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tsv", help="Gzipped per-locus TSV with the columns LocusId and " + ", ".join(column_names))
    parser.add_argument("--table-id", help="catalog table to fill (default: the one the website queries, i.e. the "
                                           "TABLE_ID in ../website/header_template.html)")
    parser.add_argument("--check-only", action="store_true", help="Only report how many of the TSV's LocusIds are in "
                                                                  "the table, and the table's current counts")
    args = parser.parse_args()

    tsv_path = os.path.expanduser(args.tsv)
    tsv_counts = {c: 0 for c in column_names}
    locus_ids_to_check = []
    n_tsv_loci = 0
    with gzip.open(tsv_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != ["LocusId"] + column_names:
            raise SystemExit(f"{tsv_path} header {header} does not match LocusId + {column_names}")
        for line in f:
            fields = line.rstrip("\n").split("\t")
            for column_name, value in zip(column_names, fields[1:]):
                tsv_counts[column_name] += value != ""
            if n_tsv_loci < check_only_max_loci:
                locus_ids_to_check.append(fields[0])
            n_tsv_loci += 1
    print(f"Read {n_tsv_loci:,} loci from {tsv_path}")
    print_counts_of_rows_with_a_value_in_each_column("Counts in the input file", tsv_counts)

    def fill_columns_from_the_tsv(client, catalog_table):
        with tempfile.NamedTemporaryFile(suffix=".tsv") as uncompressed:
            with gzip.open(tsv_path, "rb") as f:
                shutil.copyfileobj(f, uncompressed)
            uncompressed.flush()
            fill_catalog_table_columns_from_tsv(client, catalog_table, uncompressed.name, n_tsv_loci, column_names,
                                                staging_table_prefix)

    report_on_or_fill_catalog_table_columns(
        args.table_id, args.check_only, column_names, tsv_counts, locus_ids_to_check, fill_columns_from_the_tsv,
        lambda client, catalog_table: count_catalog_table_rows_with_a_value_in_each_column(client, catalog_table, column_names),
        print_counts_of_rows_with_a_value_in_each_column)
    if not args.check_only:
        print("Next: regenerate the website so its filters and export dialog list the columns: "
              "cd ../website && python3 generate_website.py")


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


def read_locus_id_to_column_values_lookup_from_tsv(tsv_path, column_names):
    """Reads a per-locus TSV with LocusId and several catalog table columns, such as the Pfam and MobiDB-lite columns and
    the motif amino acids columns written by the scripts in ../data-prep/protein_domains.

    load_bigquery_main_table.py and add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py use this.

    Args:
        tsv_path (str): the TSV, which can be gzipped. Its columns are LocusId and column_names, in that order.
        column_names (list): the names of the catalog table columns

    Returns:
        dict: LocusId -> {column name: value}, with a float for a FLOAT column and None for an empty value

    Raises:
        SystemExit: if the header isn't LocusId followed by column_names, or a LocusId repeats
    """
    float_columns = {column["name"] for column in MAIN_BIGQUERY_TABLE_COLUMNS if column["type"] == "FLOAT"}
    lookup = {}
    with (gzip.open if tsv_path.endswith("gz") else open)(tsv_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != ["LocusId"] + column_names:
            raise SystemExit(f"Unexpected header in {tsv_path}: {header}")
        for line in f:
            locus_id, *values = line.rstrip("\n").split("\t")
            if locus_id in lookup:
                raise SystemExit(f"{tsv_path} has more than one row for {locus_id}")
            lookup[locus_id] = {
                column: (float(value) if column in float_columns else value) if value else None
                for column, value in zip(column_names, values)}
    return lookup


def read_locus_id_to_value_lookup_from_two_column_tsv(tsv_path, value_column_name):
    """Reads a per-locus TSV with two columns, LocusId and one catalog table column, such as the ENCODE4 and gnomAD
    long-read locus id TSVs that load_bigquery_main_table.py loads.

    Args:
        tsv_path (str): the TSV, which can be gzipped
        value_column_name (str): the name of its second column

    Returns:
        dict: LocusId -> value

    Raises:
        ValueError: if the header isn't LocusId followed by value_column_name
    """
    tsv_path = os.path.expanduser(tsv_path)
    lookup = {}
    with (gzip.open if tsv_path.endswith("gz") else open)(tsv_path, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
        if header != ["LocusId", value_column_name]:
            raise ValueError(f"Unexpected header in {tsv_path}: {header}")
        for line in f:
            locus_id, value = line.rstrip("\n").split("\t")
            lookup[locus_id] = value
    return lookup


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


def population_data_sanity_check(row, dataset_name):
    """Perform consistency checks on the population data for a single locus. Compare the following columns:

    min_allele
    mode_allele
    median
    99th_percentile
    max_allele

    stdev
    unique_allele_lengths
    num_called_alleles
    stdev_rank_by_motif
    stdev_rank_total_number_by_motif
    """

    errors = []
    if row["min_allele"] > row["mode_allele"]:
        errors.append((f"{dataset_name}: min_allele > mode_allele", f"{row['locus_id']}: min_allele == {row['min_allele']} and mode_allele == {row['mode_allele']}"))
    if row["min_allele"] > row["median"]:
        errors.append((f"{dataset_name}: min_allele > median", f"{row['locus_id']}: min_allele == {row['min_allele']} and median == {row['median']}"))
    if row["mode_allele"] > row["max_allele"]:
        errors.append((f"{dataset_name}: mode_allele > max_allele", f"{row['locus_id']}: mode_allele == {row['mode_allele']} and max_allele == {row['max_allele']}"))
    if row["median"] > row["99th_percentile"]:
        errors.append((f"{dataset_name}: median > 99th_percentile", f"{row['locus_id']}: median == {row['median']} and 99thPercentile == {row['99th_percentile']}"))
    if row["99th_percentile"] > row["max_allele"]:
        errors.append((f"{dataset_name}: 99th_percentile > max_allele", f"{row['locus_id']}: 99th_percentile == {row['99th_percentile']} and max_allele == {row['max_allele']}"))

    if not pd.isna(row.get("unique_allele_lengths")) and (row["unique_allele_lengths"] > row["max_allele"] - row["min_allele"] + 1):
        errors.append((f"{dataset_name}: unique_allele_lengths > max_allele - min_allele + 1", f"{row['locus_id']}: min_allele == {row['min_allele']}, max_allele == {row['max_allele']}, and unique_allele_lengths == {row['unique_allele_lengths']}"))

    if row["stdev_rank_by_motif"] > row["stdev_rank_total_number_by_motif"]:
        errors.append((f"{dataset_name}: stdev_rank_by_motif > stdev_rank_total_number_by_motif", f"{row['locus_id']}: stdev_rank_by_motif == {row['stdev_rank_by_motif']} and stdev_rank_total_number_by_motif == {row['stdev_rank_total_number_by_motif']}"))

    allele_set = set([row["min_allele"], row["mode_allele"], row["max_allele"]])
    if not pd.isna(row.get("unique_allele_lengths")) and (row["unique_allele_lengths"] < len(allele_set)):
        errors.append((f"{dataset_name}: unique_allele_lengths < len(allele_set)", f"{row['locus_id']}: unique_allele_lengths == {row['unique_allele_lengths']}"))
    if not pd.isna(row.get("unique_allele_lengths")) and (row["num_called_alleles"] < row["unique_allele_lengths"]):
        errors.append((f"{dataset_name}: num_called_alleles < unique_allele_lengths", f"{row['locus_id']}: num_called_alleles == {row['num_called_alleles']}, unique_allele_lengths == {row['unique_allele_lengths']}"))
    if row["stdev"] > 0 and row["num_called_alleles"] == 1:
        errors.append((f"{dataset_name}: stdev > 0 and num_called_alleles == 1", f"{row['locus_id']}: stdev == {row['stdev']}, num_called_alleles == {row['num_called_alleles']}"))
    if len(allele_set) > 1 and row["stdev"] == 0:
        errors.append((f"{dataset_name}: len(allele_set) > 1 and stdev == 0", f"{row['locus_id']}: len({allele_set}) == {len(allele_set)}, stdev == {row['stdev']}"))

    return errors


def count_sanity_check_errors(errors, error_counter, error_examples, max_examples_per_error_type):
    """Adds population_data_sanity_check errors to the counts per error type, keeping up to
    max_examples_per_error_type examples of each type."""
    for error_type, error_detail in errors:
        error_counter[error_type] += 1
        if len(error_examples[error_type]) < max_examples_per_error_type:
            error_examples[error_type].append(error_detail)


def print_sanity_check_errors(dataset_name, error_counter, error_examples, total_records):
    """Prints how many of the dataset's total_records had each type of sanity check error, with the examples kept."""
    if error_counter:
        print(f"\n{dataset_name} sanity check errors:")
        for error_type, count in error_counter.most_common():
            print(f"  {count:,d} out of {total_records:,d} ({count/total_records:.1%}): {error_type}")
            for example in error_examples[error_type]:
                print(f"      {example}")


# The ShortAllele* and HemiAllele* statistics of the TenK10K and HPRC256 per-locus tables: {column name suffix: (column
# name suffix in snake case, type)}. Every table that has them has the 99th percentile and max; the TenK10K table and
# HPRC256 tables made before December 2026 have only those two.
SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS = {
    "Min": ("min", int), "Mode": ("mode", int), "Stdev": ("stdev", float), "Median": ("median", float),
    "99thPercentile": ("99th_percentile", float), "Max": ("max", int), "NumCalledAlleles": ("num_called_alleles", int),
}
# The two kinds of alleles these statistics describe, as (snake case column name prefix, column name prefix)
SHORT_AND_HEMIZYGOUS_ALLELES = (("short_allele", "ShortAllele"), ("hemi_allele", "HemiAllele"))

_PASCALCASE_TO_SNAKE_CASE = {
    "LocusId": "locus_id",
    "Motif": "motif",
    "Interval": "interval",
    "VC": "vc",
    "TRID": "trid",
    "AlleleSizeHistogram": "allele_size_histogram",
    "BiallelicHistogram": "biallelic_histogram",
    "Min": "min_allele",
    "Mode": "mode_allele",
    "Mean": "mean",
    "Stdev": "stdev",
    "Median": "median",
    "99thPercentile": "99th_percentile",
    "Max": "max_allele",
    **{f"{column_prefix}{statistic}": f"{allele}_{snake_case_suffix}"
       for allele, column_prefix in SHORT_AND_HEMIZYGOUS_ALLELES
       for statistic, (snake_case_suffix, _) in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS.items()},
    "UniqueAlleleLengths": "unique_allele_lengths",
    "NumCalledAlleles": "num_called_alleles",
}


def parse_allele_histograms_from_tsv(tsv_path, dataset_name):
    """Parse a per-locus TSV (tenk10k or HPRC256 format) and build a {locus_id: row_dict} lookup.

    The HPRC256 TSV (produced by convert_multisample_LPS_table_to_allele_frequency_histograms.py)
    uses PascalCase column names and emits multiple rows per LocusId — one per TRGT
    interval (Interval column). When the input has an Interval column, this function
    keeps only the **narrowest** interval per LocusId (smallest end-start span), so the
    main catalog table's HPRC256_* summary columns reflect the most-localized genotyping
    of each locus. The tenk10k TSV uses snake_case column names and has one row per
    locus, so no per-locus filtering is needed.
    """

    lookup = {}
    error_counter = collections.Counter()
    error_examples = collections.defaultdict(list)

    df = pd.read_table(tsv_path)
    # Normalize PascalCase (HPRC256) to snake_case (tenk10k convention used by the
    # rest of this function). Columns not in the map are left as-is.
    df = df.rename(columns={k: v for k, v in _PASCALCASE_TO_SNAKE_CASE.items() if k in df.columns})
    num_intervals_by_locus = None
    if "interval" in df.columns:
        # Count distinct (locus_id, interval) pairs per locus_id BEFORE collapsing
        # to one row per locus_id. This becomes the value of
        # HPRC256_NumIntervalsThatIncludeThisLocusId on the catalog row.
        num_intervals_by_locus = (
            df.drop_duplicates(subset=["locus_id", "interval"])
              .groupby("locus_id")
              .size()
              .to_dict()
        )
        df["_interval_span"] = df["interval"].apply(compute_interval_span)
        # Narrowest span first; ties broken by interval string for determinism.
        # The same (span, interval) ordering is used by parse_all_samples_distribution_column
        # so the LPS / purity / methylation loaders pick the *same* row per locus.
        # Two VCF records can cover the same repeat over the same span under different TRIDs,
        # which ties on every other sort key, so break that tie on trid when the column is there.
        sort_columns = ["locus_id", "_interval_span", "interval"] + (["trid"] if "trid" in df.columns else [])
        df = df.sort_values(sort_columns).drop_duplicates(
            subset="locus_id", keep="first"
        ).drop(columns=["_interval_span"])
    # ANALYSIS_OK[imputation]: some TenK10K loci (31,671 in the current TSV) have no histogram; "" keeps a float NaN out of the STRING *_AlleleHistogram columns
    df["allele_size_histogram"] = df["allele_size_histogram"].fillna("")
    df["canonical_motif"] = df["motif"].apply(compute_canonical_motif)
    df["stdev_rank_by_motif"], df["stdev_rank_total_number_by_motif"], df["stdev_rank_percentile"] = \
        rank_stdev_among_loci_with_the_same_motif(df["stdev"], df["canonical_motif"])

    # Not every TSV this function parses has these columns (e.g. older snapshots), and even
    # when present short_allele_* can be blank per-row for TenK10K loci with no biallelic
    # histogram, and hemi_allele_* is only populated for chrX/chrY loci — both need the
    # per-row NaN check below.
    has_short_allele_cols = "short_allele_99th_percentile" in df.columns
    has_hemi_allele_cols = "hemi_allele_99th_percentile" in df.columns
    if dataset_name == "HPRC256":
        if not has_short_allele_cols:
            print(f"WARNING: {tsv_path} has no ShortAllele99thPercentile/ShortAlleleMax columns — HPRC256_ShortAllele* will be blank until this TSV is regenerated.")
        if not has_hemi_allele_cols:
            print(f"WARNING: {tsv_path} has no HemiAllele99thPercentile/HemiAlleleMax columns — HPRC256_HemiAllele* will be blank until this TSV is regenerated.")

    # {"short_allele" or "hemi_allele": its columns, e.g. "short_allele_min", in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS order}
    short_and_hemizygous_allele_column_names = {
        allele: [f"{allele}_{snake_case_suffix}" for snake_case_suffix, _ in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS.values()]
        for allele, _ in SHORT_AND_HEMIZYGOUS_ALLELES
    }
    total_records = len(df)
    for _, row in tqdm.tqdm(df.iterrows(), unit=" loci", unit_scale=True, total=total_records):
        locus_id = row["locus_id"]
        lookup[locus_id] = {
            "locus_id": locus_id,
            "allele_size_histogram": row["allele_size_histogram"],
            "min_allele": int(row["min_allele"]),
            "mode_allele": int(row["mode_allele"]),
            "stdev": float(row["stdev"]),
            "median": float(row["median"]),
            "99th_percentile": float(row["99th_percentile"]),
            "max_allele": int(row["max_allele"]),
            "unique_allele_lengths": int(row["unique_allele_lengths"]),
            "num_called_alleles": int(row["num_called_alleles"]),
            "stdev_rank_by_motif": int(row["stdev_rank_by_motif"]),
            "stdev_rank_total_number_by_motif": int(row["stdev_rank_total_number_by_motif"]),
            "stdev_rank_percentile": float(row["stdev_rank_percentile"]),
        }
        if not pd.isna(row["biallelic_histogram"]):
            lookup[locus_id]["biallelic_histogram"] = row["biallelic_histogram"]
        # Each allele's statistics are kept as one tab-separated string in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS order
        # ("" where the table has no value) and converted by get_allele_size_statistics_and_stdev_rank_column_values,
        # since a dict key per statistic would add gigabytes to the millions of lookup dicts
        for allele, has_allele_cols in (("short_allele", has_short_allele_cols), ("hemi_allele", has_hemi_allele_cols)):
            if not has_allele_cols or pd.isna(row[f"{allele}_99th_percentile"]):
                continue
            lookup[locus_id][f"{allele}_statistics"] = "\t".join(
                str(row[column]) if column in row and not pd.isna(row[column]) else ""
                for column in short_and_hemizygous_allele_column_names[allele])
        if num_intervals_by_locus is not None:
            lookup[locus_id]["num_intervals_that_include_this_locus_id"] = int(
                num_intervals_by_locus.get(locus_id, 1)
            )
            if "interval" in row and not pd.isna(row["interval"]):
                lookup[locus_id]["narrowest_interval"] = row["interval"]
        count_sanity_check_errors(population_data_sanity_check(lookup[locus_id], dataset_name), error_counter,
                                  error_examples, max_examples_per_error_type=100)

    print_sanity_check_errors(dataset_name, error_counter, error_examples, total_records)

    return lookup


def get_allele_size_statistics_and_stdev_rank_column_values(lookup_record, column_prefix):
    """Returns the catalog table values of one locus of a parse_allele_histograms_from_tsv lookup: its 27 allele size
    statistics and standard deviation rank columns, under the dataset's column prefix (the columns of
    global_constants.build_allele_size_statistics_and_stdev_rank_columns).

    load_bigquery_main_table.py writes these values for TenK10K, HPRC256 and HPRC256TotalLength, and
    add_or_update_hprc256_lps_columns_in_catalog_table.py fills the HPRC256 ones in an existing table, so a table filled
    either way holds the same values.

    Args:
        lookup_record (dict): the lookup's value for the locus
        column_prefix (str): the dataset's column prefix, e.g. "HPRC256_"

    Returns:
        dict: column name -> value, with None for the biallelic histogram and the ShortAllele* and HemiAllele*
            statistics that the lookup record has no value for
    """
    column_values = {
        f"{column_prefix}AlleleHistogram": lookup_record["allele_size_histogram"],
        f"{column_prefix}BiallelicHistogram": lookup_record.get("biallelic_histogram"),
        f"{column_prefix}MinAllele": lookup_record["min_allele"],
        f"{column_prefix}ModeAllele": lookup_record["mode_allele"],
        f"{column_prefix}Stdev": lookup_record["stdev"],
        f"{column_prefix}Median": lookup_record["median"],
        f"{column_prefix}99thPercentile": lookup_record["99th_percentile"],
        f"{column_prefix}MaxAllele": lookup_record["max_allele"],
    }
    for allele, allele_column_prefix in SHORT_AND_HEMIZYGOUS_ALLELES:
        statistics_text = lookup_record.get(f"{allele}_statistics")
        values = statistics_text.split("\t") if statistics_text is not None else [""] * len(
            SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS)
        for (statistic, (_, convert)), value in zip(SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS.items(), values):
            # float() first, since pandas writes an integer column with missing values as floats (e.g. "12.0")
            column_values[f"{column_prefix}{allele_column_prefix}{statistic}"] = convert(float(value)) if value else None
    column_values.update({
        f"{column_prefix}UniqueAlleleLengths": lookup_record["unique_allele_lengths"],
        f"{column_prefix}NumCalledAlleles": lookup_record["num_called_alleles"],
        f"{column_prefix}StdevRankByMotif": lookup_record["stdev_rank_by_motif"],
        f"{column_prefix}StdevRankTotalNumberByMotif": lookup_record["stdev_rank_total_number_by_motif"],
        f"{column_prefix}StdevRankPercentile": lookup_record["stdev_rank_percentile"],
    })
    return column_values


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
    """Returns the longest pure segment (LPS) of a motif in the reference sequence of a TRGT interval: the largest
    number of consecutive copies of the motif, the way strict-lps counts the HPRC256 alleles. The interval starts after
    the VCF record's padding base, which strict-lps also leaves out, so this is the value of the HPRC256 samples that
    carry the reference allele at the interval.

    Args:
        chrom_sequence (str): the reference sequence of the interval's chromosome
        interval (str): "{chrom}:{start_0based}-{end_1based}", as in HPRC256_NarrowestInterval
        motif (str): the repeat motif

    Returns:
        int: the number of copies (see compute_longest_pure_segment_repeat_count)
    """
    start_0based, end_1based = map(int, interval.split(":", 1)[1].split("-"))
    return compute_longest_pure_segment_repeat_count(chrom_sequence[start_0based:end_1based], motif)


def compute_hprc256_reference_lps_repeat_count_by_locus(narrowest_interval_by_locus, reference_fasta):
    """Returns each locus's HPRC256_ReferenceLPSRepeatCount: the longest pure segment of its motif (the last part of its
    LocusId) in the reference sequence of its HPRC256_NarrowestInterval, from
    compute_reference_lps_repeat_count_in_interval.

    Args:
        narrowest_interval_by_locus (dict): LocusId -> HPRC256_NarrowestInterval, "{chrom}:{start_0based}-{end_1based}"
            with a chromosome name without "chr"
        reference_fasta (str): the indexed hg38 FASTA file, whose chromosome names start with "chr"

    Returns:
        dict: LocusId -> the number of copies
    """
    fasta = pyfaidx.Fasta(os.path.expanduser(reference_fasta), one_based_attributes=False, as_raw=True)
    locus_ids_by_chrom = collections.defaultdict(list)
    for locus_id, interval in narrowest_interval_by_locus.items():
        locus_ids_by_chrom[interval.split(":", 1)[0]].append(locus_id)
    reference_lps_repeat_count_by_locus = {}
    for chrom, locus_ids in locus_ids_by_chrom.items():
        # Each chromosome's sequence is read once
        chrom_sequence = str(fasta[f"chr{chrom}"])
        for locus_id in locus_ids:
            reference_lps_repeat_count_by_locus[locus_id] = compute_reference_lps_repeat_count_in_interval(
                chrom_sequence, narrowest_interval_by_locus[locus_id], locus_id.split("-")[-1])
    return reference_lps_repeat_count_by_locus
