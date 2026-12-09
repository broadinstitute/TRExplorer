This folder builds the tissue expression annotations of TRExplorer loci: for each locus in or near a transcript, the
expression of the transcripts spanning it in each tissue, from GTEx v10 and from ENCODE total RNA-seq of human tissues,
plus ENCODE's read depth next to each locus for the locus page.

### The metric

The transcript set of a locus is every GENCODE transcript, of any gene and either strand, whose span extended 1,000 bp
upstream of its start overlaps the locus by at least 1 bp. The metric is the same for exonic, intronic and promoter
loci: per sample, the summed TPM (transcripts per million) of the set's transcripts; per tissue, the median of those
sums across the tissue's samples (tissues with at least 50 samples); per tissue category, the highest of its tissues,
rounded to 4 significant digits. A category counts as expressed when that rounded value is at least 0.3 TPM. Loci with
no transcript overlapping them or starting within 1,000 bp downstream get no value. GTEx v10 uses the GENCODE v39
transcript models.

For an exonic locus the locus page also shows, per tissue, one gene's exon-level TPM and pext (the share of the gene's
expression whose finished RNA contains the locus). pext uses gnomAD's formula, with per-tissue transcript medians that
take the lower of the two middle values for an even number of samples, as Hail's median does. But where gnomAD counts
only the protein-coding transcripts whose coding sequence contains a base, the locus page counts every transcript with
an exon overlapping the locus, so its values can differ from gnomAD's at coding bases. Step 2 checks gnomAD's version.

### Tissue categories

`tissue_to_tissue_category.tsv` is the one place that defines the 20 tissue categories, their 2-letter codes (used in
the BigQuery list columns, eg. `BR:NE:MU:`) and which GTEx tissues and ENCODE tissue groups belong to each. Its
`TissueCategory` lines list the categories in their fixed order with the color of their points in the ENCODE plots;
its `GTExV10` lines give each GTEx tissue's name in gnomAD's form, its GTEx name, its category (empty for a tissue that
feeds no column) and the GTEx portal's display color; its `ENCODETotalRNA` lines give each ENCODE tissue group (tissue
name plus embryonic or postnatal). `../../bigquery-proxy/global_constants.py` repeats the categories and the GTEx
tissues of each, and its tests check that they match this file.

### Steps

`./run.sh <catalog BED>` runs steps 1 to 5 in order (step 6 runs on Modal). The catalog BED must hold the loci of the catalog that
`../../bigquery-proxy/load_bigquery_main_table.py` loads, so that every LocusId matches a catalog table row. The other
inputs are public and downloaded into `downloads/`.

1. `compute_gtex_median_transcript_tpm_by_tissue.py` streams GTEx's per-sample transcript TPM file and writes each
   transcript's median TPM in each of the 50 tissues with at least 50 samples (`GTExV10_median_transcript_TPM_by_tissue.tsv.gz`)
   and the tissue list with sample counts (`GTExV10_tissues.tsv`). The 50 tissues are those of gnomAD's pext file.
2. `check_gtex_pext_against_gnomad_base_level_file.py` computes pext from step 1's medians at the coding bases inside
   catalog loci and compares it with gnomAD's published per-base file. It exits with an error unless 99% of values are
   within 0.01, over all values and over those strictly between 0 and 1.
3. `compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py` writes, for every locus in or near a transcript:
   * `GTExV10_tissue_expression_columns_for_each_catalog_locus.tsv.gz`: LocusId and the 21 BigQuery columns
     (`GTExV10_ExpressedTissueCategoryCodes`, `GTExV10_NumExpressedTissueCategories` and one
     `GTExV10_<category>_TranscriptsSpanningLocusTPM` column per category), which
     `../../bigquery-proxy/add_or_update_gtex_v10_tissue_expression_columns_in_catalog_table.py` fills into the catalog
     table.
   * `GTExV10_TPM_in_each_sample_of_transcripts_spanning_each_catalog_locus.tsv.gz` and its row index
     (`.row_offsets.tsv.gz` and `.tbi`): every GTEx sample's summed TPM for each distinct transcript set, read by the
     `source=tissue_expression` lookup of `../../services/hprc256-locus-lookup-service/` (its README describes the
     format) for the locus page plots.

   It first copies the per-sample values into one gzipped array per chromosome in `work_gtex_v10_per_chromosome_arrays/`
   (about 6 GB), so that it holds only one chromosome in memory at a time; a later run reuses them.
4. `select_encode_total_rna_seq_tissue_files.py` lists ENCODE's released GRCh38 human tissue total RNA-seq experiments
   (335) and writes `ENCODE_total_RNA_seq_tissue_files_manifest.tsv`: one line per replicate, with its tissue group
   (tissue name plus embryonic or postnatal), donor, and the address, size and md5 of its RSEM transcript TPM table and
   strand signal bigWigs on GENCODE v29, in ENCODE's public Amazon bucket, plus the run type, number of uniquely mapped
   reads and mate read length from the STAR quality metric of its genome alignments file (for step 6).
5. `compute_encode_tpm_of_transcripts_spanning_catalog_loci.py` applies step 3's metric to ENCODE's own TPM tables,
   with the GENCODE v29 transcript models: an experiment's value is the mean of its replicates, a tissue group's the
   median of its experiments, and a category's the highest of its tissue groups. It downloads the tables one at a time
   into `work_encode_tpm_tables/` and keeps only each one's per-set sums, so an interrupted run resumes. It writes:
   * `ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz`: LocusId and the 19 BigQuery columns
     (`ENCODETotalRNA_...`, as for GTEx, for the 17 categories ENCODE has), which
     `../../bigquery-proxy/add_or_update_encode_total_rna_tissue_expression_columns_in_catalog_table.py` fills into the
     catalog table.
   * `ENCODE_total_RNA_TPM_in_each_experiment_of_transcripts_spanning_each_catalog_locus.tsv.gz` and its row index:
     every experiment's value for each distinct transcript set, for the locus page plot.

   With `--gtex-columns-tsv` it also prints how often ENCODE and GTEx agree on each category at 0.3 TPM.

### Step 6: ENCODE read depth next to each locus

For the locus page's read depth plot (no BigQuery column) and the IGV tracks. Run on Modal, not by `run.sh`:
`run_encode_total_rna_read_depth_on_modal.py` (its docstring has the commands, including a trial on one tissue group
with `--tissue-group` and the local last step) calls the two scripts below and keeps their outputs in the Modal volume
`tissue-expression-encode-read-depth`.

* `compute_encode_total_rna_read_depth_for_one_experiment.py` handles one experiment of step 4's manifest. Depth at a
  base is the plus-strand value plus the size of the minus-strand value (0 where a file has no value). A locus's depth
  is the larger of the mean depths over the 200 bp (`--flank-size`) on each side, without the inside of the locus;
  for a locus that overlaps no GENCODE v50 exon, exon bases are first removed from its sides. Each replicate's depth is
  turned into TPM: the signal files are in reads per million uniquely mapped reads, so the multiplier is
  U / (L * S), where U is the replicate's number of uniquely mapped reads and L its mate read length (STAR's numbers,
  which step 4 adds to the manifest), and S is the sum of expected_count / effective_length over its RSEM transcript
  table. As a check, the median of TPM / mean exon depth over the single-transcript protein-coding GENCODE v29 genes with
  at least 1,000 exonic bases and a TPM of at least 1 in that table gives a fitted multiplier; a replicate is flagged
  when fewer than 200 genes are used or the fitted multiplier divided by the formula one is outside 0.7 to 1.4.
  Replicates are then averaged. It writes a per-chromosome table of each locus's plus-strand, minus-strand and summed
  read depth in TPM, each replicate's multiplier and check (with the fraction of genes within 2-fold of the TPM table
  and the median intron-to-exon depth ratio that the plot's caption quotes).
* `combine_encode_total_rna_read_depth_of_all_experiments.py combine-chromosome` joins all experiments' summed values
  for one chromosome, and `concatenate-chromosomes` joins the chromosomes into
  `ENCODE_total_RNA_read_depth_TPM_in_each_experiment_for_each_catalog_locus.tsv.gz` and its row index
  (`.row_offsets.tsv.gz` and `.tbi`), in the lookup service's row id table format, with the LocusId as the row id.
  Both print each replicate's multiplier and check and list the flagged replicates.
* `combine_encode_read_depth_bigwigs_by_tissue_category.py` builds the IGV tracks: for one tissue category and strand,
  the per-base median across its experiments of ENCODE's original strand signal, in TPM (each replicate times its
  multiplier, replicates averaged), with the minus strand as negative values,
  `ENCODE_total_RNA_read_depth_TPM_median_of_experiments.{category}.{plus_strand,minus_strand}.bigWig`.
  `run_encode_read_depth_igv_tracks_on_modal.py` runs it on Modal for the 17 ENCODE categories and documents the
  upload to `gs://tandem-repeat-explorer/tissue_expression_igv_tracks/2026_12_09/`.

The read depth table, its row index and `.tbi` are then uploaded next to the other lookup files (`UPLOAD_DIR` in
`run.sh`), with the same checksum and public access checks as `run.sh`'s upload loop, before the lookup service is
deployed with its `encodeReadDepth` table (whose public URL is in `../../services/hprc256-locus-lookup-service/lookup.js`).

`downloads/` holds the inputs: GTEx's `GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz` (4.3 GB) and
`GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt` from `gs://adult-gtex/`, gnomAD's
`gnomad.pext.gtex_v10.base_level.tsv.gz` from `gs://gcp-public-data--gnomad/release/4.1/pext/`, and GENCODE's
`gencode.v39.annotation.gtf.gz` (GTEx v10's gene model) and `gencode.v29.annotation.gtf.gz` (ENCODE's), from
`https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/`. Step 6 also uses the GENCODE v50 GTF in
`../splicing_prediction/`.

### Tests

`python3 -m unittest discover -p "*_tests.py"` in this folder.
