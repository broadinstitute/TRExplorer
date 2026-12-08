import datetime
from flask import jsonify
import gzip
import os
import re
import uuid

from functions_framework import create_app
import google.auth
import google.auth.transport.requests
from google.cloud import bigquery, storage

BIGQUERY_PROJECT = "cmg-analysis"
BIGQUERY_DATASET = "tandem_repeat_explorer"

# Cap bytes scanned per query to 20 GiB (bounds cost-drain attacks even if the SQL gate is
# bypassed; the 2 TiB per user per day quota on cmg-analysis is what limits total spend). On
# 2026-12-08 the catalog table catalog_20261202_171722 was 12.98 GiB, and an export of every
# exportable column of a search that isn't limited to a chromosome or region read 11.41 GiB,
# which the previous 10 GiB cap refused. 20 GiB also leaves room for planned new columns.
MAX_BYTES_BILLED = 20 * 1024 ** 3

# Cache the SA email + signing-capable credentials across invocations of the
# warm Cloud Function instance.
_SIGNING_CREDENTIALS = None
_SIGNING_SA_EMAIL = None


def _get_signing_credentials():
    """Return (credentials, service_account_email) for generating V4 signed URLs.

    Cloud Functions Gen2 don't ship a private key, so we sign via the IAM
    signBlob API. The function's runtime SA must have
    roles/iam.serviceAccountTokenCreator on itself.
    """
    global _SIGNING_CREDENTIALS, _SIGNING_SA_EMAIL
    if _SIGNING_CREDENTIALS is None:
        _SIGNING_CREDENTIALS, _ = google.auth.default()
        # Compute Engine credentials report their service_account_email as "default" until the first refresh, which
        # looks up the real email, and the IAM signBlob API rejects "default"
        _SIGNING_CREDENTIALS.refresh(google.auth.transport.requests.Request())
        _SIGNING_SA_EMAIL = getattr(_SIGNING_CREDENTIALS, "service_account_email", None) \
            or os.getenv("K_SERVICE_ACCOUNT") \
            or os.getenv("FUNCTION_IDENTITY")
    # google.auth Credentials.token does not auto-refresh; warm Cloud Function
    # instances outlive the ~1h token TTL, so re-refresh whenever expired.
    if _SIGNING_CREDENTIALS.expired or _SIGNING_CREDENTIALS.token is None:
        _SIGNING_CREDENTIALS.refresh(google.auth.transport.requests.Request())
    return _SIGNING_CREDENTIALS, _SIGNING_SA_EMAIL


def return_query_results(client, result_table, start_index=0, page_size=100):
    """Return query results from BigQuery.
    
    Args:
        client: The BigQuery client
        result_table: The BigQuery table to return results from
        start_index: The index of the first row to return (default: 0) 
        page_size: The number of rows to return (default: 100)
        
    Returns:
        A tuple of (response_body, response_headers)
    """
    
    try:
        # see docs @ https://cloud.google.com/python/docs/reference/bigquery/latest/google.cloud.bigquery.client.Client#google_cloud_bigquery_client_Client_query_and_wait
        # query(..) returns a google.cloud.bigquery.job.query.QueryJob
        # https://cloud.google.com/bigquery/docs/paging-results#page_through_query_results

        row_iterator = client.list_rows(result_table, max_results=page_size, start_index=start_index)

        response_dict = {
            "rows": [dict(row) for row in row_iterator],
            "current_page": start_index // page_size + 1,
            "total_pages": (result_table.num_rows + page_size - 1) // page_size if result_table.num_rows > 0 else 0,
            "total_results": result_table.num_rows,
            "page_size": page_size,
            "current_page_start_index": start_index,
            "next_page_start_index": start_index + page_size if start_index + page_size < result_table.num_rows else None,
        }

        return jsonify(response_dict), 200

    except Exception as e:
        print(f"ERROR: Unexpected error: {str(e)}")
        response = jsonify({"error": f"Unexpected error: {e}"})
        return response, 500


def export_to_file(client, sql, result_table, export_to_file_format, tool_name=None, overlap_handling=None, trgt_catalog_type=None):
    """Export query results to GCS in the specified format.

    Args:
        client: The BigQuery client
        sql: The SELECT query to export. Its trailing ORDER BY determines the order of the rows in
            the exported file(s)
        result_table: The BigQuery table holding the results of running sql, used for its row count
        export_to_file_format: The format to export to. Must be one of: 'TSV', 'BED', 'JSON'

    Returns:
        A tuple of (response_body, response_headers)
    """
    # Generate a unique export path
            
    if export_to_file_format not in ("TSV", "BED", "JSON"):
        response_dict = {"error": f"Invalid export_to_file_format param: {export_to_file_format}. It must be one of: TSV, BED, JSON"}
        print(f"ERROR: {response_dict['error']}")
        return jsonify(response_dict), 400
    
    filename_prefix = uuid.uuid4().hex.upper()
    bucket_name = "tandem-repeat-explorer-export"
    # Export into a per-request subdirectory. EXPORT DATA refuses to write into a non-empty
    # destination directory unless overwrite=true, and setting overwrite=true on the bucket root
    # would clobber other users' concurrent exports, so give every export its own empty directory.
    uri = f'gs://{bucket_name}/{filename_prefix}/{filename_prefix}_*.{export_to_file_format.lower()}.gz'
    if export_to_file_format == "JSON":
        format_options = "format='JSON'"
    else:
        if tool_name is not None and "vamos" in tool_name.lower():
            print_header = False
        else:
            print_header = export_to_file_format == "TSV"

        format_options = f"format='CSV', field_delimiter='\\t', header={'true' if print_header else 'false'}"

    try:
        # Export via an EXPORT DATA statement rather than extract_table(..) because table extraction
        # does not preserve row order, and several export formats (for example ATaRVa) require a
        # coordinate-sorted file. Per
        # https://cloud.google.com/bigquery/docs/exporting-data the order of exported data is only
        # guaranteed when the export runs as an EXPORT DATA statement whose query has an ORDER BY,
        # in which case "the ordered sequence is preserved globally across all generated files".
        # The caller's SQL already ends with the ORDER BY that defines the desired output order.
        # This re-runs the caller's query (query_db already ran it to get the row count), which
        # costs one extra scan of the catalog table per export in exchange for ordered output.
        job = client.query(
            f"EXPORT DATA OPTIONS(uri='{uri}', {format_options}, compression='GZIP') AS {sql}",
            job_config=bigquery.QueryJobConfig(maximum_bytes_billed=MAX_BYTES_BILLED),
        )
        job.result()  # Wait for job to complete

        # Get the list of one or more result files. EXPORT DATA replaces the '*' in the uri with a
        # zero-padded, monotonically increasing shard number, so listing the blobs by name (which
        # list_blobs returns in lexicographic order) yields them in the query's ORDER BY order.
        storage_client = storage.Client()
        bucket = storage_client.bucket(bucket_name)
        blobs = list(bucket.list_blobs(prefix=f"{filename_prefix}/"))
        if len(blobs) == 0:
            # return an error
            response_dict = {"error": f"Export to file did not complete successfully."}
            print(f"ERROR: {response_dict['error']}")
            return jsonify(response_dict), 400

        if export_to_file_format == "JSON" and len(blobs) > 1:
            # Multi-shard exports remain NDJSON; use accurate extension
            export_to_file_format = "NDJSON"

        public_urls = []
        for i, output_blob in enumerate(blobs):
            print(f"DEBUG: Processing output file {i+1} of {len(blobs)}: gs://{bucket_name}/{output_blob.name}")

            if export_to_file_format == "JSON" and len(blobs) == 1:
                # Stream-convert NDJSON -> JSON array directly between GCS blobs.
                # Each source line is already a valid JSON object, so we pass it through
                # without a parse/re-dump round-trip. Output stays gzipped, at compresslevel 6
                # rather than gzip.open's default of 9, which took about 2.4x longer for files
                # only about 3% smaller, and made exports of ~1M loci take about 2 minutes.
                new_filename = f"{filename_prefix}/{filename_prefix}_converted.json.gz"
                new_blob = bucket.blob(new_filename)

                with output_blob.open('rb') as src_raw, \
                        gzip.open(src_raw, 'rt') as src, \
                        new_blob.open('wb', ignore_flush=True) as dst_raw, \
                        gzip.open(dst_raw, 'wt', compresslevel=6) as dst:
                    dst.write('[')
                    first = True
                    for line in src:
                        line = line.strip()
                        if not line:
                            continue
                        if first:
                            first = False
                        else:
                            dst.write(', ')
                        dst.write(line)
                    dst.write(']\n')

                output_blob.delete()
                output_blob = new_blob

            # Set the Content-Disposition metadata to specify the download filename
            timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
            shard_suffix = f".shard_{i+1:02d}_of_{len(blobs):02d}" if len(blobs) > 1 else ""
            overlap_suffix = f".{overlap_handling}_among_overlapping" if overlap_handling in ("longest", "purest") else ""
            vc_suffix_map = {"simple": ".all_TRs", "vc_and_isolated": ".isolated_TRs_and_VCs", "all_and_vc": ".all_TRs_and_VCs", "vc_only": ".VCs_only"}
            vc_suffix = vc_suffix_map.get(trgt_catalog_type, "")
            tool_suffix = f".{tool_name}" if tool_name else ""
            output_filename = f"TR_catalog{shard_suffix}.{result_table.num_rows}_loci{overlap_suffix}.{timestamp}{vc_suffix}{tool_suffix}.{export_to_file_format.lower()}.gz"
            output_blob.content_type = 'application/gzip'
            output_blob.content_disposition = f'attachment; filename="{output_filename}"'
            output_blob.patch()

            credentials, sa_email = _get_signing_credentials()
            signed_url = output_blob.generate_signed_url(
                version="v4",
                expiration=datetime.timedelta(hours=1),
                method="GET",
                service_account_email=sa_email,
                access_token=credentials.token,
            )
            public_urls.append(signed_url)

        return jsonify({
            'status': 'success', 
            'total_results': result_table.num_rows,
            'public_urls': public_urls,
        }), 200
        
    except Exception as e:
        print(f"ERROR: Unexpected error: {str(e)}")
        return jsonify({"error": f"Unexpected error: {e}"}), 500
        


def query_db(request):
    """Cloud Function for forwarding SQL queries to BigQuery.
    
    Args:
        request (flask.Request): The request object.

        Parameters:
            sql (str): The SQL query to execute.
            start_index (int): (optional)The index of the first row to return (default: 0).
            page_size (int): (optional) The number of rows to return (default: 100).
        
    Returns:
        flask.Response: The response object.
    
    """

    response_headers = {
        'Access-Control-Allow-Origin': '*',
        'Access-Control-Allow-Methods': 'POST',
        'Access-Control-Allow-Headers': 'Content-Type',
    }
  
    # set CORS headers for the preflight request
    if request.method == 'OPTIONS':
        return '', 204, response_headers
    
    # validate request body
    try:
        data = request.get_json()
    except Exception as e:
        response_dict = {"error": f"Failed to parse JSON: {request.get_data(as_text=True)}"}
        print(f"ERROR: {response_dict['error']}")
        return jsonify(response_dict), 400, response_headers

    if data is None:
        response_dict = {"error": f"Request body is not valid JSON: {request.get_data(as_text=True)}"}
        print(f"ERROR: {response_dict['error']}")
        return jsonify(response_dict), 400, response_headers

    sql = data.get("sql")
    if not sql:
        response_dict = {"error": f"Missing SQL query in JSON: {request.get_data(as_text=True)}"}
        print(f"ERROR: {response_dict['error']}")
        return jsonify(response_dict), 400, response_headers
    
    sql = str(sql).strip()

    pattern = rf"SELECT\s+(.+)\s+FROM[\s`]+{BIGQUERY_PROJECT}\.{BIGQUERY_DATASET}"
    if not re.search(pattern, sql, re.IGNORECASE | re.DOTALL):
        response_dict = {"error": f"Invalid SQL query: {sql}. It must be a SELECT from the expected project and dataset and must pass the validation regexp."}
        print(f"ERROR: {response_dict['error']}")
        return jsonify(response_dict), 400, response_headers

    try:
        client = bigquery.Client()
        job_config = bigquery.QueryJobConfig(use_query_cache=True, maximum_bytes_billed=MAX_BYTES_BILLED)
        job = client.query(sql, job_config=job_config)
        job.result()  # wait for the query to complete
        result_table = client.get_table(job.destination)  # get the temporary destination table object
    except Exception as e:
        print(f"ERROR: BigQuery query failed: {str(e)}")
        return jsonify({"error": f"BigQuery query failed: {e}"}), 500, response_headers

    export_to_file_format = data.get("export_to_file_format")
    if export_to_file_format:
        # Export to file
        tool_name = data.get("tool_name")  # optional tool name to add to the filename
        overlap_handling = data.get("overlap_handling")  # optional overlap handling mode to add to the filename
        trgt_catalog_type = data.get("trgt_catalog_type")  # optional TRGT catalog type to add to the filename
        response_json, response_status_code = export_to_file(
            client, sql, result_table, export_to_file_format, tool_name=tool_name, overlap_handling=overlap_handling, trgt_catalog_type=trgt_catalog_type)
        
        return response_json, response_status_code, response_headers


    else:
        # Return a page of results
        min_page_size = 1
        default_page_size = 100
        max_page_size = 10_000

        try:
            start_index = int(data.get("start_index", 0))
        except Exception as e:
            response_dict = {"error": f"Invalid start_index param: {e}"}
            print(f"ERROR: {response_dict['error']}")
            return jsonify(response_dict), 400, response_headers

        try:
            page_size = max(min_page_size, min(max_page_size, int(data.get("page_size", default_page_size))))
        except Exception as e:
            response_dict = {"error": f"Invalid page_size param: {e}"}
            print(f"ERROR: {response_dict['error']}")
            return jsonify(response_dict), 400, response_headers

        response_json, response_status_code = return_query_results(
            client, result_table, start_index, page_size)

        return response_json, response_status_code, response_headers

# This is required for Cloud Functions Gen2
if __name__ == "__main__":
    port = int(os.getenv("PORT", "8080"))
    print(f"Starting server on port {port}")
    app = create_app("query_db")
    app.run(host="0.0.0.0", port=port)
