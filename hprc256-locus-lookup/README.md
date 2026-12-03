This folder contains the `hprc256-locus-lookup` [Cloud Run](https://cloud.google.com/run/docs) service used by the HPRC256 sections of [TRExplorer](https://trexplorer.broadinstitute.org) locus pages. For one locus it returns the per-sample values and allele sequences of the 256 HPRC samples, from the per-sample table in `gs://tandem-repeat-explorer/HPRC256_data_for_each_locus_page/2026_05_19/`.

The table has one row per (LocusId, genotyped interval): a locus genotyped both on its own and as part of a variation cluster has two rows. Each row holds, for each sample, its population, sex, allele sizes (LPS and total length), the ids of its allele sequences, and its purity and methylation values, plus the interval's distinct allele sequences. The table is stored as two files:

* the data file, `HPRC256_per_sample_values_and_allele_sequences_by_locus.tsv.gz`: a gzip member holding the header lines, then one gzip member per row. `gzcat` reads it as one TSV.
* the row index, `HPRC256_per_sample_values_and_allele_sequences_by_locus.row_offsets.tsv.gz` (bgzipped, with a tabix `.tbi`): one line per data row, positioned at the row's LocusId (not its interval) and giving the byte offset and length of the row's gzip member in the data file.

A row can be megabytes long, and all the loci of a variation cluster have rows for the same interval. So for a lookup the service queries the row index at the LocusId's first base, keeps the lines of that LocusId, and reads only those rows' bytes from the data file, with an HTTP `Range` request each. The download and memory of a lookup are therefore bounded by the requested locus's own rows. The service runs in the same region as the bucket, so the browser receives only those rows instead of downloading the index.

The service is a plain Node.js HTTP server (`index.js`) rather than a Functions Framework function, because the framework reads and gunzips every request body before the function runs, so a small gzipped POST could inflate to more memory than the instance has. This server answers from the request's headers alone and never reads a request body.

### API

```
GET https://hprc256-locus-lookup-422849809944.us-central1.run.app/?locusId=4-93448788-93448861-CCCTT
```

```json
{
  "locusId": "4-93448788-93448861-CCCTT",
  "sampleIdsInCodeOrder": ["HG00096", "HG00097", "... 256 ids"],
  "intervals": [
    {"interval": "4:93448788-93448861", "vc": "", "trid": "4-93448788-93448861-CCCTT",
     "perSampleEntries": "00|EUR|XY|...;01|...", "uniqueAlleles": "CCCCTT...|CCCCTT,...|180|1;..."},
    {"interval": "4:93448783-93448949", "vc": "4:93448783-93448949", "trid": "VC:4:93448783-93448949",
     "perSampleEntries": "...", "uniqueAlleles": "..."}
  ],
  "errors": []
}
```

* `locusId` is a TRExplorer LocusId: chromosome without `chr`, 0-based start, end, and motif.
* `sampleIdsInCodeOrder` lists the 256 sample ids from the row index's header. The sample with code `00` comes first, so a sample's code is its position in this list as 2 hexadecimal digits.
* `intervals` holds the table rows of the locus, narrowest interval first (by end minus start, then by the interval string). It is empty when the table has no rows for the locus.
* `perSampleEntries` holds the 256 sample entries in code order, joined by `;`. Each entry is `code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation`. `uniqueAlleles` is the interval's list of distinct allele sequences, `sequence|composition|count|isRef[|skipReason]` joined by `;`; an allele sequence row id is a position in this list.
* `errors` lists any read of the table that failed (each read times out after 10 seconds). The response is then not cached.
* An invalid `locusId`, or a request that has a body, returns a 400 with an `error` message. Methods other than `GET` and `OPTIONS` return a 405.
* Responses allow any origin, are cached for an hour, and are gzipped when the request's `Accept-Encoding` allows it (a quality of `q=0` turns gzip off).

### Development

* `npm install` then `npm test` runs the tests, which need no network. Some of them write a small table to a temporary directory and serve it from a local HTTP server; they need the `bgzip` and `tabix` command line tools and are skipped without them. One starts `index.js` in its own process and checks that a gzipped POST that would inflate to 1 GiB is answered with a 405 while the server's memory stays flat. To also run the tests that read a real copy of the table, set `HPRC256_TABLE_PATH` or `HPRC256_TABLE_URL` as below.
* `npm start` runs the server locally, on the port in `PORT` (8080 when unset). `HPRC256_TABLE_URL` (an `http` or `https` URL) or `HPRC256_TABLE_PATH` (a local file) names the data file, and the row index and its `.tbi` must sit next to it, with the final `.tsv.gz` replaced by `.row_offsets.tsv.gz`. Without either, the server reads the public copy in Cloud Storage. For example: `HPRC256_TABLE_PATH=/path/to/table.tsv.gz npm start`, then `curl -s --compressed "http://localhost:8080/?locusId=4-93448788-93448861-CCCTT"`.
* `python3 deploy.py --dev` deploys a no-traffic revision tagged `dev`. `python3 deploy.py --promote` then moves all traffic to it. `python3 deploy.py` deploys straight to production. Cloud Run builds the folder with Google Cloud buildpacks, which run `npm start`.
* Sizing: an instance serves at most 10 requests at once, with 2 GiB of memory and a 1 GiB Node heap (`NODE_OPTIONS=--max-old-space-size=1024`). A lookup holds about 4 to 5 times its response size while it is served, and the largest responses are about 23 MB before gzip, so 10 simultaneous largest lookups peak near 1.2 GiB. The comments in `deploy.py` list the measurements behind these numbers.
