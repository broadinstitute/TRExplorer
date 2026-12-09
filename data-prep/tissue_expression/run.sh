#!/usr/bin/env bash
# Builds the GTEx v10 and ENCODE total RNA-seq tissue expression annotations of the catalog loci (steps 1 to 5 of
# README.md; step 6 runs on Modal), then uploads the lookup service's files.
#
# Usage: ./run.sh <catalog BED>
#   where the catalog BED (eg. TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz, from the
#   tandem-repeat-catalogs pipeline) holds the loci of the catalog that ../../bigquery-proxy/load_bigquery_main_table.py
#   loads, so that every LocusId matches a row of the catalog table.

set -euo pipefail
[ $# -eq 1 ] || { echo "Usage: $0 <catalog BED>"; exit 1; }
CATALOG_BED=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
cd "$(dirname "$0")"

TPM=downloads/GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz
SAMPLE_ATTRIBUTES=downloads/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt
GNOMAD_PEXT=downloads/gnomad.pext.gtex_v10.base_level.tsv.gz
GTF=downloads/gencode.v39.annotation.gtf.gz
ENCODE_GTF=downloads/gencode.v29.annotation.gtf.gz
UPLOAD_DIR=gs://tandem-repeat-explorer/tissue_expression_for_each_locus_page/2026_12_09

mkdir -p downloads
[ -f "$GTF" ] || curl -sS -o "$GTF" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/gencode.v39.annotation.gtf.gz
[ -f "$ENCODE_GTF" ] || curl -sS -o "$ENCODE_GTF" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29/gencode.v29.annotation.gtf.gz
[ -f "$SAMPLE_ATTRIBUTES" ] || gsutil cp gs://adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt downloads/
[ -f "$GNOMAD_PEXT" ] || gsutil cp gs://gcp-public-data--gnomad/release/4.1/pext/gnomad.pext.gtex_v10.base_level.tsv.gz downloads/
[ -f "$TPM" ] || gsutil cp gs://adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz downloads/

# Step 1
python3 -u compute_gtex_median_transcript_tpm_by_tissue.py --transcript-tpm-tsv "$TPM" --sample-attributes-tsv "$SAMPLE_ATTRIBUTES"

# Step 2: gnomAD's 5 test genes first, then all catalog loci
for genes in gnomad-test-genes ""; do
    python3 -u check_gtex_pext_against_gnomad_base_level_file.py --median-transcript-tpm-tsv GTExV10_median_transcript_TPM_by_tissue.tsv.gz \
        --gencode-gtf "$GTF" --gnomad-pext-tsv "$GNOMAD_PEXT" --catalog-bed "$CATALOG_BED" ${genes:+--gene-ids $genes}
done

# Step 3
python3 -u compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py --transcript-tpm-tsv "$TPM" \
    --sample-attributes-tsv "$SAMPLE_ATTRIBUTES" --median-transcript-tpm-tsv GTExV10_median_transcript_TPM_by_tissue.tsv.gz \
    --gencode-gtf "$GTF" --catalog-bed "$CATALOG_BED"

# Steps 4 and 5
python3 -u select_encode_total_rna_seq_tissue_files.py
python3 -u compute_encode_tpm_of_transcripts_spanning_catalog_loci.py --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \
    --gencode-gtf "$ENCODE_GTF" --catalog-bed "$CATALOG_BED" \
    --gtex-columns-tsv GTExV10_tissue_expression_columns_for_each_catalog_locus.tsv.gz

# Upload the lookup service's files (public)
for DATA in GTExV10_TPM_in_each_sample_of_transcripts_spanning_each_catalog_locus.tsv.gz \
        ENCODE_total_RNA_TPM_in_each_experiment_of_transcripts_spanning_each_catalog_locus.tsv.gz; do
    ROW_INDEX=${DATA%.tsv.gz}.row_offsets.tsv.gz
    ls -l "$DATA" "$ROW_INDEX" "$ROW_INDEX.tbi"
    gsutil cp "$DATA" "$ROW_INDEX" "$ROW_INDEX.tbi" "$UPLOAD_DIR/"
    for f in "$DATA" "$ROW_INDEX" "$ROW_INDEX.tbi"; do
        # crc32c, since a large upload is stored as a composite object without an md5
        [ "$(gsutil stat "$UPLOAD_DIR/$f" | grep 'Hash (crc32c)' | awk '{print $3}')" = "$(gsutil hash -c "$f" | grep 'Hash (crc32c)' | awk '{print $3}')" ] \
            || { echo "crc32c of $f differs after upload"; exit 1; }
        curl -sSI "https://storage.googleapis.com/${UPLOAD_DIR#gs://}/$f" | head -1
    done
done
