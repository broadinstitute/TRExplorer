This folder contains the `hprc256-locus-lookup` [Cloud Run](https://cloud.google.com/run/docs) service used by the HPRC256 sections of [TRExplorer](https://trexplorer.broadinstitute.org) locus pages. For one locus it returns the per-sample values and allele sequences of the 256 HPRC samples, from the per-sample table in `gs://tandem-repeat-explorer/HPRC256_data_for_each_locus_page/2026_12_20_v2_strict_lps_with_motif_lps/`. With `source=asm305` it instead returns the locus's per-genome allele sizes and allele sequences from 305 assembled genomes, from the Asm305 table in `gs://tandem-repeat-explorer/Asm305_data_for_each_locus_page/2026_12_20_v2_with_motif_lps/`, which has the same columns and is stored the same way (see [API](#api)).

The table has one row per (LocusId, genotyped interval): a locus genotyped both on its own and as part of a variation cluster has two rows. Each row holds, for each sample, its population, sex, allele sizes (LPS and total length), the ids of its allele sequences, and its purity and methylation values, plus the interval's distinct allele sequences and the LPS of the other motifs of the interval's TRGT record. The table is stored as two files:

* the data file, `HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps_with_motif_lps.tsv.gz`: a gzip member holding the header lines, then one gzip member per row. `gzcat` reads it as one TSV.
* the row index, `HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps_with_motif_lps.row_offsets.tsv.gz` (bgzipped, with a tabix `.tbi`): one line per data row, positioned at the row's LocusId (not its interval) and giving the byte offset and length of the row's gzip member in the data file.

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
     "perSampleEntries": "00|EUR|XY|...;01|...", "uniqueAlleles": "CCCCTT...|CCCCTT,...|180|1;...",
     "motifLps": ""},
    {"interval": "4:93448783-93448949", "vc": "4:93448783-93448949", "trid": "VC:4:93448783-93448949",
     "perSampleEntries": "...", "uniqueAlleles": "...", "motifLps": "..."}
  ],
  "errors": []
}
```

```
GET https://hprc256-locus-lookup-422849809944.us-central1.run.app/?locusId=4-93448788-93448861-CCCTT&source=asm305
```

```json
{
  "locusId": "4-93448788-93448861-CCCTT",
  "sampleIdsInCodeOrder": ["APR-F", "APR-M", "... 305 ids"],
  "intervals": [
    {"interval": "4:93448788-93448861", "vc": "", "trid": "4-93448788-93448861-CCCTT",
     "perSampleEntries": "000|MID|XY|13,14|13,14|11,2||;001|MID|XX|15,15|15,15|1,1||;...",
     "uniqueAlleles": "CCCTTCCCTT...|CCCTT,CCCTT,...|156|0;...", "motifLps": ""}
  ],
  "errors": []
}
```

```
GET https://hprc256-locus-lookup-422849809944.us-central1.run.app/?locusId=9-69037286-69037304-GAA&source=tissue_expression
```

```json
{
  "locusId": "9-69037286-69037304-GAA",
  "gtexTpm": {
    "found": true,
    "headerValues": {"tissues": "Adipose_Subcutaneous,...,WholeBlood", "tissue_sample_counts": "714,...,803",
                     "transcript_region_upstream_extension_bp": "1000"},
    "rowIndexColumns": {},
    "row": ["123", "FXN", "5.1,6.2,...", "... one column per tissue"]
  },
  "errors": []
}
```

* `source=tissue_expression` reads the tissue expression tables at the same time and answers with one part per table: `gtexTpm` is the GTEx v10 table, `encodeTpm` the ENCODE total RNA-seq table and `encodeReadDepth` the ENCODE read depth table. A part is `{"found": false}` when its table has no row for the locus (eg. a locus in no transcript), `{"error": "..."}` when its read failed, or the values described below. A table whose environment variables (below) are unset and that has no public URL in `lookup.js` is left out of the answer. These tables are stored like the HPRC256 one, as a data file of gzip members and a tabix-indexed row index, but many loci share one data row: the row index has one line per LocusId, whose 5th column names its row's id, and the data row starts with that id. Their formats, written by the scripts in `../../data-prep/tissue_expression/` (see the README.md there):
  * Row index columns: `chrom` (without `chr`), `start_0based`, `end`, `LocusId`, the row id, `row_byte_offset`, `row_compressed_byte_length`, then the table's own columns, which the answer returns as `rowIndexColumns`, by the names on the header's `#chrom` line. The header's `##name=value` lines are returned as `headerValues`.
  * GTEx v10 (`gtexTpm`): the row id is a transcript set id. Each data row holds the set id, the comma-separated names of the genes whose transcripts are counted, and one column per tissue (in the order of the `tissues` header value, with `tissue_sample_counts` samples each) listing every sample's summed TPM of the transcripts whose span, extended 1,000 bp upstream of their start, overlaps the locus, separated by commas. It has no row index columns of its own.
  * ENCODE total RNA-seq (`encodeTpm`): the row id is a transcript set id (of the GENCODE v29 transcript models). Each data row holds the set id, the comma-separated names of the genes counted, and then one column per experiment with that experiment's summed TPM (the mean of its replicates), in the order of the `experiments` header value. The `experiment_tissue_groups` and `experiment_donors` header values list each experiment's tissue group (a tissue name followed by `(embryonic)` or `(postnatal)`) and its donors, separated by `|`. It has no row index columns of its own.
  * ENCODE read depth (`encodeReadDepth`): the row id is the LocusId itself (one row per locus). Each data row holds the LocusId and then, per experiment in the order of the `experiments` header value, the read depth next to the locus (the larger of the mean depths over the `flank_size_bp` bases on each side, with exon bases removed from the sides of a locus outside exons), expressed in TPM as if the sides were a transcript (each replicate's depth times its uniquely mapped reads divided by its mate read length and by its RSEM table's sum of expected count / effective length) and averaged over replicates; empty where an experiment has no value. The `experiment_tissue_groups` header value lists each experiment's tissue group, and `experiment_multipliers`, `experiment_fitted_to_formula_multiplier_ratios` and `experiment_median_intron_to_exon_depth_ratios` each experiment's per-replicate values (comma-separated, experiments separated by `|`).
* `locusId` is a TRExplorer LocusId: chromosome without `chr`, 0-based start, end, and motif.
* `source` (optional) chooses the table. `hprc256`, the default when `source` is absent, reads the HPRC256 per-sample table and gives the same response as a request without `source`. `asm305` reads the Asm305 table, which holds the allele sizes and allele sequences of each locus in 305 assembled genomes. Its rows have the same columns, but each locus has one row, whose `interval` is the locus itself and whose `vc` is empty.
* `sampleIdsInCodeOrder` lists the table's sample ids, from a line of its row index header: the 256 HPRC256 sample ids (from the `##HPRC256_sample_ids_in_code_order=` line), or for `source=asm305` the 305 genome ids (from the `##Asm305_sample_ids_in_code_order=` line). The sample with code `00` (`000` in the Asm305 table) comes first, so a sample's code is its position in this list in hexadecimal: 2 digits in the HPRC256 table, and 3 digits in the Asm305 table (`000` to `130`), since 2 digits cover only 256 positions.
* `intervals` holds the table rows of the locus, narrowest interval first (by end minus start, then by the interval string). It is empty when the table has no rows for the locus.
* `perSampleEntries` holds one entry per sample in code order (256 in the HPRC256 table, 305 in the Asm305 table), joined by `;`. Each entry is `code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation`. In both tables, `lps` is the longest run of exact copies of the motif in each allele (the HPRC256 values were counted using [strict-lps](https://github.com/broadinstitute/strict-lps) from the TRGT alleles). In the Asm305 table, `population` is one of AFR, AMR, EAS, EUR, SAS and MID, `purity` and `methylation` are empty, and a genome with no called haplotype at the locus has `.` in `lps`, `total_length` and `allele_sequence_row_ids`. `uniqueAlleles` is the interval's list of distinct allele sequences, `sequence|composition|count|isRef[|skipReason]` joined by `;`; an allele sequence row id is a position in this list.
* `motifLps` lists the LPS of the other motifs of the interval's TRGT record (`trid`), from strict-lps run with motif discovery: `motif|is_catalog|ref_lps|cells` joined by `;`, where `is_catalog` is 1 for another catalog motif of a variation cluster and 0 for a motif that strict-lps discovered, `ref_lps` is the motif's LPS in the reference allele, and `cells` holds each sample's LPS values in code order, joined by spaces, in the form of the `lps` field. As strict-lps counts them, a discovered motif's LPS (in the samples' alleles and in `ref_lps`) is counted over the whole allele, the same way as a catalog motif's. The other catalog motifs come first, then at most 30 discovered motifs, the ones that the most haplotypes carry with 3 or more copies first, so a record can have discovered motifs that aren't listed. It is empty when the record has no motif besides the LocusId's own, and when the row has no LPS values (every entry's `lps` field is empty). See `../../data-prep/hprc-lps/add_motif_lps_column_to_per_sample_data_file.py`.
* `errors` lists any read of the table that failed (each read times out after 10 seconds). The response is then not cached.
* An invalid `locusId`, a `source` other than `hprc256`, `asm305` or `tissue_expression` (or `source` given more than once), or a request that has a body, returns a 400 with an `error` message. Methods other than `GET` and `OPTIONS` return a 405.
* Responses allow any origin, are cached for an hour, and are gzipped when the request's `Accept-Encoding` allows it (a quality of `q=0` turns gzip off).

### Development

* `npm install` then `npm test` runs the tests, which need no network. Some of them write small HPRC256 and Asm305 tables to a temporary directory and serve them from a local HTTP server; they need the `bgzip` and `tabix` command line tools and are skipped without them. One starts `index.js` in its own process and checks that a gzipped POST that would inflate to 1 GiB is answered with a 405 while the server's memory stays flat. To also run the tests that read a real copy of the HPRC256 table, set `HPRC256_TABLE_PATH` or `HPRC256_TABLE_URL` as below, and for those that read a real copy of the Asm305 table, `ASM305_TABLE_PATH` or `ASM305_TABLE_URL`.
* `npm start` runs the server locally, on the port in `PORT` (8080 when unset). `HPRC256_TABLE_URL` (an `http` or `https` URL) or `HPRC256_TABLE_PATH` (a local file) names the HPRC256 table's data file, and the row index and its `.tbi` must sit next to it, with the final `.tsv.gz` replaced by `.row_offsets.tsv.gz`. Without either, the server reads the public copy in Cloud Storage. `ASM305_TABLE_URL` or `ASM305_TABLE_PATH` name the Asm305 table's data file the same way; without either, the server reads its public copy, `https://storage.googleapis.com/tandem-repeat-explorer/Asm305_data_for_each_locus_page/2026_12_20_v2_with_motif_lps/Asm305_allele_sequences_by_locus.with_motif_lps.tsv.gz`. Both tables must have the motif_lps column (10 columns). `GTEX_TPM_TABLE_URL` or `GTEX_TPM_TABLE_PATH`, `ENCODE_TPM_TABLE_URL` or `ENCODE_TPM_TABLE_PATH`, and `ENCODE_READ_DEPTH_TABLE_URL` or `ENCODE_READ_DEPTH_TABLE_PATH` name the GTEx v10, ENCODE TPM and ENCODE read depth tables' data files the same way. All tables are opened once when the server starts, but no file is read until the first request for that table. For example: `HPRC256_TABLE_PATH=/path/to/table.tsv.gz ASM305_TABLE_PATH=/path/to/Asm305_table.tsv.gz npm start`, then `curl -s --compressed "http://localhost:8080/?locusId=4-93448788-93448861-CCCTT"` or `curl -s --compressed "http://localhost:8080/?locusId=4-93448788-93448861-CCCTT&source=asm305"`.
* `python3 deploy.py --dev` deploys a no-traffic revision tagged `dev`. `python3 deploy.py --promote` then moves all traffic to it. `python3 deploy.py` deploys straight to production. Cloud Run builds the folder with Google Cloud buildpacks, which run `npm start`.
* Sizing: an instance serves at most 10 requests at once, with 2 GiB of memory and a 1 GiB Node heap (`NODE_OPTIONS=--max-old-space-size=1024`). A lookup holds about 4 to 5 times its response size while it is served, and the largest HPRC256 responses are about 23 MB before gzip, so 10 simultaneous largest lookups peak near 1.2 GiB. The largest Asm305 response is a sixth larger, 26.9 MB before gzip (7-100990920-101004942-GAAA...CAGC, measured on 2026-12-05), but the memory of simultaneous Asm305 lookups has not been measured. The comments in `deploy.py` list the measurements behind these numbers.
