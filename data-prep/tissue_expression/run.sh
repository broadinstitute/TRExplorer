#!/usr/bin/env bash
# Builds the GTEx v10 and ENCODE total RNA-seq tissue expression annotations of the catalog loci (steps 1 to 3 of
# README.md; step 4 runs on Modal), then uploads the lookup service's files.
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
GTF=downloads/gencode.v39.annotation.gtf.gz
ENCODE_GTF=downloads/gencode.v29.annotation.gtf.gz
UPLOAD_DIR=gs://tandem-repeat-explorer/tissue_expression_for_each_locus_page/2026_12_09

mkdir -p downloads
[ -f "$GTF" ] || curl -sS -o "$GTF" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_39/gencode.v39.annotation.gtf.gz
[ -f "$ENCODE_GTF" ] || curl -sS -o "$ENCODE_GTF" https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29/gencode.v29.annotation.gtf.gz
[ -f "$SAMPLE_ATTRIBUTES" ] || gsutil cp gs://adult-gtex/annotations/v10/metadata-files/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt downloads/
[ -f "$TPM" ] || gsutil cp gs://adult-gtex/bulk-gex/v10/rna-seq/GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz downloads/

# Step 1
python3 -u compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py --transcript-tpm-tsv "$TPM" \
    --sample-attributes-tsv "$SAMPLE_ATTRIBUTES" --gencode-gtf "$GTF" --catalog-bed "$CATALOG_BED"

# Steps 2 and 3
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
