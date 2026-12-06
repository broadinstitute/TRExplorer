#!/usr/bin/env bash
# Regenerate the per-(LocusId, Interval, VC) LPS, purity and methylation tables that
# load_bigquery_main_table.py reads and that the HPRC256 per-sample data check can compare
# with (generate_total_allele_length_tables.sh makes the total-length ones), starting from
# the merged TRGT multisample VCF + the pre-computed LPS table in trgt-lps's wide format,
# which hprc-lps/run_strict_lps_on_HPRC256_TRGT_vcf.sh makes with strict-lps.
#
# Pipeline:
#   1. str_analysis.extract_trid_metadata_from_TRGT_vcf
#        VCF -> small (trid, locus_id, motif, interval, vc) TSV used by step 4.
#   2. compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py
#        VCF -> stratified allele-size-vs-purity + allele-size-vs-methylation
#        TSVs (with --stratify-by-population --stratify-by-sex). After writing,
#        we symlink the outputs into the legacy hprc-lps/ directory, where the
#        load_bigquery_main_table.py command in bigquery-proxy/Makefile reads them.
#   3. run_decompose_hprc_alleles.py
#        Hail Batch dispatcher: VCF -> trviz decomposed-alleles parquet. The worker
#        script is re-uploaded on every dispatch, so local edits always reach Batch.
#        This is the one step that does NOT read $VCF: it pins its own GCS path (see
#        the note at the $VCF assignment below).
#   4. convert_multisample_LPS_table_to_allele_frequency_histograms.py
#        Two invocations sharing the same VCF interval map + LPS table:
#          4a) --stratify-by-population --stratify-by-sex -> the all-strata file
#              that check_HPRC256_per_sample_values_against_bigquery_tables.py
#              compares the HPRC256 per-sample data with
#          4b) no stratification -> the per_locus_and_motif file required by
#              load_bigquery_main_table.py via --hprc256-tsv.
#        Both outputs are symlinked into hprc-lps/, where the load_bigquery_main_table.py
#        command in bigquery-proxy/Makefile reads 4b (the 4a link is kept for compatibility).

set -euo pipefail

# Anchor every path to this script's directory so it can be invoked from
# anywhere (e.g. `bash data-prep/generate_lps_tables.sh` from the repo root).
cd "$(dirname "${BASH_SOURCE[0]}")"

PURITY_METH_SCRIPT=hprc-lps/compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py
DECOMPOSE_SCRIPT=run_decompose_hprc_alleles.py
BATCH_DIR=hprc-lps_2026-05-19
LEGACY_DIR=hprc-lps
META=$BATCH_DIR/1kGP_metadata.tsv
# The unique-TRID pair produced by hprc-lps/regenerate_unique_trid_vcf_and_lps.sh, NOT the
# original trgt-hprc.vcf.gz / hprc-lps.txt.gz. (Until December 2026 the LPS table was the
# trgt-lps one, hprc-lps.unique_trids.txt.gz.) In the originals a variation cluster carries
# the TRID of a repeat it contains, so the two collide on the (trid, motif) key that step 4
# joins on and their allele sizes get written under each other's interval. See
# https://github.com/PacificBiosciences/trgt-lps/issues/5. Step 4 now refuses to run on an
# ambiguous key rather than pairing by stream order, so pointing these back at the originals
# fails loudly instead of silently corrupting the tables.
LPS_TABLE=$BATCH_DIR/hprc-strict-lps.unique_trids.txt.gz
VCF=$BATCH_DIR/trgt-hprc.unique_trids.vcf.gz
INTERVAL_TSV=$BATCH_DIR/trgt-hprc.unique_trids.interval_metadata.tsv.gz

# Each producer names its outputs after its own input, so derive the stems here rather than
# hardcoding them; that way repointing the two paths above moves steps 1, 2 and 4 together.
#
# Step 3 is the exception: run_decompose_hprc_alleles.py reads its input from a GCS path it
# hardcodes (VCF_GCS_PATH, still the original trgt-hprc.vcf.gz) and takes no VCF argument, so
# it does not follow $VCF. That is safe rather than merely tolerated: rewrite_vc_trids_in_vcf.py
# moves the old TRID verbatim into STRUC, and decompose_hprc_alleles.py reads clusters under
# either convention, so it emits identical (locus_id, interval, vc) triples from either VCF and
# its output still joins against the other producers'. Repointing it needs the rewritten VCF and
# a matching .gbi in the bucket first.
LPS_STEM=$(basename "$LPS_TABLE" | sed -E 's/\.(txt|tsv)(\.gz)?$//')
VCF_STEM=$(basename "$VCF" | sed -E 's/\.vcf(\.gz)?$//')

for required in "$META" "$LPS_TABLE" "$VCF" "$VCF.tbi" \
                "$PURITY_METH_SCRIPT" "$DECOMPOSE_SCRIPT"; do
    if [[ ! -e "$required" ]]; then
        echo "ERROR: required input file not found: $required" >&2
        exit 1
    fi
done

echo "============================================================"
echo "Step 1/4: str_analysis.extract_trid_metadata_from_TRGT_vcf"
echo "============================================================"
python3 -m str_analysis.extract_trid_metadata_from_TRGT_vcf \
    --input-vcf "$VCF" --output-tsv "$INTERVAL_TSV"
echo "[done] step 1: $INTERVAL_TSV"

echo
echo "============================================================"
echo "Step 2/4: compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py"
echo "============================================================"
python3 "$PURITY_METH_SCRIPT" \
    --input-vcf "$VCF" \
    --sample-metadata-tsv "$META" \
    --stratify-by-population \
    --stratify-by-sex

# The compute script writes outputs next to --input-vcf (in $BATCH_DIR). The
# load_bigquery_main_table.py command in bigquery-proxy/Makefile reads them from
# $LEGACY_DIR, so symlink the produced files there.
N_SAMPLES=256
PURITY_OUT="$BATCH_DIR/${VCF_STEM}.allele_size_purity.stratified.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
METH_OUT="$BATCH_DIR/${VCF_STEM}.methylation.stratified.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
mkdir -p "$LEGACY_DIR"
# rm -f first so we never leave a stale real file from a prior run shadowing
# the canonical symlink path. ln -sf alone replaces an existing entry, but
# being explicit makes the "hprc-lps/ holds only current-snapshot symlinks"
# convention obvious.
PURITY_LINK="$LEGACY_DIR/trgt-hprc.allele_size_purity.stratified.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
METH_LINK="$LEGACY_DIR/trgt-hprc.methylation.stratified.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
# The paths above are predicted from N_SAMPLES, but the producer names its outputs after the
# sample count it computes at runtime (VCF header intersected with the metadata). Check before
# relinking, as step 4 does, so a divergence leaves the existing link alone and says so instead
# of replacing it with a dangling one.
link_if_present() {
    local produced="$1" link="$2"
    if [[ -e "$produced" ]]; then
        rm -f "$link"
        ln -s "../$produced" "$link"
    else
        echo "WARNING: expected output not found at $produced; leaving $link as-is" >&2
    fi
}
link_if_present "$PURITY_OUT" "$PURITY_LINK"
link_if_present "$METH_OUT"   "$METH_LINK"
echo "[done] step 2: purity + methylation stratified TSVs (symlinked into $LEGACY_DIR)"

echo
echo "============================================================"
echo "Step 3/4: run_decompose_hprc_alleles.py  (Hail Batch dispatch)"
echo "============================================================"
echo "Dispatching the decompose pipeline to Hail Batch. Each invocation stages"
echo "shard outputs + worker script under a fresh timestamped subdir of"
echo "gs://...decomposed_alleles/, so concurrent runs can't clobber each other."
echo "Worker script is re-uploaded unconditionally so local edits always reach"
echo "the cluster. To resume a prior interrupted run, pass --run-id <timestamp>."
python3 "$DECOMPOSE_SCRIPT"
echo "[done] step 3: decompose pipeline finished"

echo
echo "============================================================"
echo "Step 4/4: convert_multisample_LPS_table_to_allele_frequency_histograms.py"
echo "============================================================"
# Two sequential invocations of the convert script against the same VCF
# interval map + LPS table:
#   4a) --stratify-by-population --stratify-by-sex: compared with the HPRC256
#       per-sample data by check_HPRC256_per_sample_values_against_bigquery_tables.py
#       (.per_locus_and_motif.by_population.by_sex.<N>_samples.tsv.gz)
#   4b) no stratification: required by load_bigquery_main_table.py via
#       --hprc256-tsv (.per_locus_and_motif.<N>_samples.tsv.gz)
# Two sequential invocations is still much cheaper than the prior 18-way
# fan-out (peak ~18-30 GB on a workstation), and guarantees the stratified
# and non-stratified files are derived from the same source snapshot.
echo "  4a) stratified by population x sex"
python3 -m str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms \
    --sample-metadata-tsv "$META" \
    --input-table "$LPS_TABLE" \
    --vcf-trid-metadata-tsv "$INTERVAL_TSV" \
    --stratify-by-population \
    --stratify-by-sex

echo "  4b) non-stratified"
python3 -m str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms \
    --sample-metadata-tsv "$META" \
    --input-table "$LPS_TABLE" \
    --vcf-trid-metadata-tsv "$INTERVAL_TSV"

# Symlink both produced files into $LEGACY_DIR, where the load_bigquery_main_table.py
# command in bigquery-proxy/Makefile reads the non-stratified one (the stratified link
# is kept for compatibility). rm -f first so any stale real file from a prior run
# (legacy hprc-lps/ contents predate this script's symlink convention) does
# not shadow the canonical path.
# The produced files carry the input table's stem; the symlink names are stable, so they
# stay put no matter which snapshot they currently point at.
STRATIFIED_OUT="$BATCH_DIR/${LPS_STEM}.per_locus_and_motif.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
UNSTRATIFIED_OUT="$BATCH_DIR/${LPS_STEM}.per_locus_and_motif.${N_SAMPLES}_samples.tsv.gz"
STRATIFIED_BASENAME="hprc-lps.per_locus_and_motif.by_population.by_sex.${N_SAMPLES}_samples.tsv.gz"
UNSTRATIFIED_BASENAME="hprc-lps.per_locus_and_motif.${N_SAMPLES}_samples.tsv.gz"
for f in "$STRATIFIED_OUT" "$UNSTRATIFIED_OUT"; do
    if [[ ! -e "$f" ]]; then
        echo "WARNING: expected convert output not found at $f" >&2
    fi
done
if [[ -e "$STRATIFIED_OUT" ]]; then
    rm -f "$LEGACY_DIR/$STRATIFIED_BASENAME"
    ln -s "../$STRATIFIED_OUT" "$LEGACY_DIR/$STRATIFIED_BASENAME"
fi
if [[ -e "$UNSTRATIFIED_OUT" ]]; then
    rm -f "$LEGACY_DIR/$UNSTRATIFIED_BASENAME"
    ln -s "../$UNSTRATIFIED_OUT" "$LEGACY_DIR/$UNSTRATIFIED_BASENAME"
fi
echo "[done] step 4: stratified + non-stratified LPS TSVs ready (symlinked into $LEGACY_DIR)"

echo
echo "============================================================"
echo "Local steps complete: extract + purity/methylation + convert finished."
echo
echo "Step 3 (decompose) ran to completion too: run_decompose_hprc_alleles.py calls"
echo "bp.run(), which blocks until the Hail Batch finishes, so reaching this line means"
echo "the decomposed-alleles shard parquets (which"
echo "write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py reads) and their merged parquet"
echo "are written. (A failed batch aborts this script at step 3 under set -e instead.)"
echo "============================================================"
