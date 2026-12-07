#!/usr/bin/env bash
# Scores each autosomal TRExplorer TR's LD with the disease GWAS credible sets of Open Targets, and lists the
# rare-disease GWAS Catalog hits near each TRExplorer locus. Writes two lookup JSONs keyed by LocusId for the catalog
# table loader: disease_gwas_ld_lookup.json.gz and rare_disease_gwas_hits_nearby_lookup.json.gz.
#
# LD panel: the HPRC256 samples that are also in the 1000 Genomes 3,202-sample phased SNV/indel/SV panel (247 people:
# AFR 84, AMR 47, SAS 44, EAS 42, EUR 30). TR values come from the HPRC256 TRGT calls; variant genotypes from the panel.
# Method details are in scripts/compute_tr_ld_with_disease_gwas_credible_sets.py.
#
# Run from this directory. Downloads (not committed, see .gitignore):
#   open_targets_26_09/{credible_set,study,disease}/  Open Targets Platform 26.09 Parquet tables, about 2.9 GB
#   thousand_genomes_phased_panel/                    1000 Genomes phased panel, autosomes, about 30 GB; deleted once
#                                                     each chromosome is subset to the credible set member positions
#   gwas_catalog_2026_11_02/, mondo_v2026_11_03/      GWAS Catalog associations and MONDO ontology releases
# Input from outside the repo:
#   CATALOG_BED   the TRExplorer catalog TRGT BED (ID=<LocusId> in column 4), e.g.
#                 TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.TRGT.bed.gz from a tandem-repeat-catalogs
#                 release (https://github.com/broadinstitute/tandem-repeat-catalogs/releases). There is no default,
#                 so it must be set.
# Inputs from elsewhere in the repo:
#   ../hprc-lps_2026-05-19/hprc-lps.unique_trids.txt.gz   per-sample trgt-lps table (made by running
#                                                         ../hprc-lps/run_trgt_lps_per_chromosome.sh directly)
#   ../hprc-lps_2026-05-19/trgt-hprc.unique_trids.vcf.gz  HPRC256 TRGT VCF (FORMAT/AL gives the allele lengths)
#   ../hprc-lps_2026-05-19/1kGP_metadata.tsv              each sample's superpopulation
#   ../hprc-lps_2026-05-19/trgt-hprc.unique_trids.interval_metadata.tsv.gz   which loci are inside variation clusters
#                                                         (step 1 of ../generate_lps_tables.sh)

set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")"

# Each release is named once; its download URL and local directory are both derived from it, so changing the release
# downloads the new files instead of reusing the old ones.
OPEN_TARGETS_RELEASE=26.09
OPEN_TARGETS_URL=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/$OPEN_TARGETS_RELEASE/output
OPEN_TARGETS_DIR=open_targets_${OPEN_TARGETS_RELEASE//./_}
PANEL_URL=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
PANEL_DIR=thousand_genomes_phased_panel
HPRC_DIR=../hprc-lps_2026-05-19
LPS_TABLE=$HPRC_DIR/hprc-lps.unique_trids.txt.gz
TRGT_VCF=$HPRC_DIR/trgt-hprc.unique_trids.vcf.gz
METADATA_TSV=$HPRC_DIR/1kGP_metadata.tsv
TRID_METADATA_TSV=$HPRC_DIR/trgt-hprc.unique_trids.interval_metadata.tsv.gz
GWAS_CATALOG_RELEASE=2026/11/02
GWAS_CATALOG_URL=https://ftp.ebi.ac.uk/pub/databases/gwas/releases/$GWAS_CATALOG_RELEASE/gwas-catalog-associations_ontology-annotated-full.zip
GWAS_CATALOG_ZIP=gwas_catalog_${GWAS_CATALOG_RELEASE//\//_}/gwas-catalog-associations_ontology-annotated-full.zip
MONDO_RELEASE=2026-11-03
MONDO_OBO_URL=https://github.com/monarch-initiative/mondo/releases/download/v$MONDO_RELEASE/mondo.obo
MONDO_OBO=mondo_v${MONDO_RELEASE//-/_}/mondo.obo
: "${CATALOG_BED:?set CATALOG_BED to TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.TRGT.bed.gz from https://github.com/broadinstitute/tandem-repeat-catalogs/releases}"
WORK_DIR=work

mkdir -p "$OPEN_TARGETS_DIR" "$PANEL_DIR" "$WORK_DIR"

panel_file_name() {
    echo "1kGP_high_coverage_Illumina.chr$1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
}

# Downloads each URL listed in a curl config file to <output>.part and keeps a file only when its size matches the
# server's Content-Length. The EBI servers serve each connection at only about 0.2 MB/s and drop long transfers, so
# up to PARALLEL_DOWNLOADS files download at once, a transfer is stopped after an hour or when it stalls, and passes
# repeat, up to MAX_DOWNLOAD_PASSES, each resuming the incomplete files from their current size (--continue-at -).
# curl's own --retry is not used: with --continue-at it restarts from the size the file had when curl started,
# discarding what the failed attempt downloaded.
MAX_DOWNLOAD_PASSES=30
PARALLEL_DOWNLOADS=22
download_files_in_parallel() {
    local curl_config=$1
    local url partial_path expected actual pass n_incomplete
    for pass in $(seq 1 "$MAX_DOWNLOAD_PASSES"); do
        curl -s --fail --continue-at - --max-time 3600 --speed-limit 1000 --speed-time 300 \
            --parallel --parallel-max "$PARALLEL_DOWNLOADS" -K "$curl_config" || true
        n_incomplete=0
        : > "$curl_config.incomplete"
        while IFS=$'\t' read -r url partial_path; do
            # A failed request leaves expected empty, so the file counts as incomplete instead of ending the script
            expected=$(curl -sI --max-time 60 "$url" | awk 'tolower($1) == "content-length:" {print $2}' | tr -d '\r') \
                || expected=""
            # Python, since stat's flags differ between BSD and GNU coreutils
            actual=$(python3 -c 'import os, sys; print(os.path.getsize(sys.argv[1]))' "$partial_path" 2>/dev/null \
                || echo missing)
            if [[ -n "$expected" && "$expected" == "$actual" ]]; then
                mv "$partial_path" "${partial_path%.part}"
            else
                n_incomplete=$((n_incomplete + 1))
                printf 'url = "%s"\noutput = "%s"\n' "$url" "$partial_path" >> "$curl_config.incomplete"
            fi
        done < <(awk '/^url = / {gsub(/"/, "", $3); url = $3} /^output = / {gsub(/"/, "", $3); print url "\t" $3}' "$curl_config")
        mv "$curl_config.incomplete" "$curl_config"
        (( n_incomplete == 0 )) && return 0
        echo "Download pass $pass of $MAX_DOWNLOAD_PASSES: $n_incomplete files still incomplete, resuming them" >&2
    done
    echo "ERROR: $n_incomplete downloads still incomplete after $MAX_DOWNLOAD_PASSES passes; rerun to resume them" >&2
    exit 1
}

# Runs write_summed_diploid_values_by_chrom.py into <output-dir>.partial and renames it when all 22 files are written,
# so an interrupted run is redone instead of skipped.
write_summed_values_by_chrom_unless_done() {
    local input_table=$1 output_dir=$2
    [[ -d "$output_dir" ]] && return 0
    python3 scripts/write_summed_diploid_values_by_chrom.py --input-table "$input_table" \
        --samples-file "$WORK_DIR/samples.txt" --output-dir "$output_dir.partial"
    mv "$output_dir.partial" "$output_dir"
}

# 1. Open Targets credible_set, study and disease tables
curl_config=$WORK_DIR/open_targets_curl_config.txt
: > "$curl_config"
for table_name in credible_set study disease; do
    mkdir -p "$OPEN_TARGETS_DIR/$table_name"
    curl -s --fail --max-time 120 "$OPEN_TARGETS_URL/$table_name/" | grep -oE 'href="[^"]+\.parquet"' \
        | sed -E 's/href="|"//g' | while read -r file_name; do
            [[ -f "$OPEN_TARGETS_DIR/$table_name/$file_name" ]] && continue
            printf 'url = "%s/%s/%s"\noutput = "%s/%s/%s.part"\n' "$OPEN_TARGETS_URL" "$table_name" "$file_name" \
                "$OPEN_TARGETS_DIR" "$table_name" "$file_name" >> "$curl_config"
        done
done
[[ -s "$curl_config" ]] && download_files_in_parallel "$curl_config"

# 2. Disease GWAS credible sets, their 95% members, and the member positions per autosome
python3 scripts/prepare_disease_gwas_credible_set_members.py --open-targets-dir "$OPEN_TARGETS_DIR" --output-dir "$WORK_DIR"

# 3. The samples: HPRC256 samples that are in the 1000 Genomes phased panel
if [[ ! -s "$WORK_DIR/samples.txt" ]]; then
    # Reads only the header line. Piping gzcat into head would kill gzcat with SIGPIPE, which pipefail turns into a
    # script failure.
    python3 -c 'import gzip, sys; print("\n".join(gzip.open(sys.argv[1], "rt").readline().rstrip("\n").split("\t")[2:]))' \
        "$LPS_TABLE" | sort > "$WORK_DIR/hprc256_samples.sorted.txt"
    bcftools query -l "$PANEL_URL/$(panel_file_name 22)" | sort > "$WORK_DIR/thousand_genomes_phased_panel_samples.sorted.txt"
    comm -12 "$WORK_DIR/hprc256_samples.sorted.txt" "$WORK_DIR/thousand_genomes_phased_panel_samples.sorted.txt" \
        > "$WORK_DIR/samples.txt"
fi
echo "Samples: $(wc -l < "$WORK_DIR/samples.txt")"

# 4. The panel genotypes of those samples at the credible set member positions, one BCF per autosome
curl_config=$WORK_DIR/panel_curl_config.txt
: > "$curl_config"
for chrom in $(seq 1 22); do
    [[ -f "$PANEL_DIR/chr$chrom.disease_credible_set_members.bcf" || -f "$PANEL_DIR/$(panel_file_name "$chrom")" ]] && continue
    printf 'url = "%s/%s"\noutput = "%s/%s.part"\n' "$PANEL_URL" "$(panel_file_name "$chrom")" \
        "$PANEL_DIR" "$(panel_file_name "$chrom")" >> "$curl_config"
done
[[ -s "$curl_config" ]] && download_files_in_parallel "$curl_config"
# A matching size does not prove a download is intact: resumed transfers have left damaged blocks in files of the
# right size. So every downloaded panel file is checked against the MD5s that EBI publishes before it is used.
curl -s --fail --max-time 120 -o "$WORK_DIR/panel_md5_manifest.txt" "$PANEL_URL/20220804_manifest.txt"
python3 - "$WORK_DIR/panel_md5_manifest.txt" "$PANEL_DIR" <<'EOF'
import hashlib, sys
from pathlib import Path
expected_md5_by_name = dict(line.split() for line in Path(sys.argv[1]).read_text().splitlines() if line.strip())
mismatched = []
for path in sorted(Path(sys.argv[2]).glob("1kGP_high_coverage_Illumina.chr*.vcf.gz")):
    digest = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(16 * 1024 * 1024), b""):
            digest.update(chunk)
    if digest.hexdigest() != expected_md5_by_name.get(path.name):
        mismatched.append(path.name)
if mismatched:
    sys.exit("ERROR: these panel files do not match the EBI manifest MD5s; delete them and rerun to download them "
             "again: " + ", ".join(mismatched))
EOF
for chrom in $(seq 1 22); do
    subset_bcf=$PANEL_DIR/chr$chrom.disease_credible_set_members.bcf
    [[ -f "$subset_bcf" ]] && continue
    bcftools view -S "$WORK_DIR/samples.txt" -T "$WORK_DIR/credible_set_member_positions_by_chrom/chr$chrom.positions.tsv" \
        -m2 -M2 -Ob -o "$subset_bcf.partial" "$PANEL_DIR/$(panel_file_name "$chrom")"
    mv "$subset_bcf.partial" "$subset_bcf"
    rm "$PANEL_DIR/$(panel_file_name "$chrom")"
done

# 5. Each TR's summed LPS and summed allele length in each sample, one Parquet file per autosome
write_summed_values_by_chrom_unless_done "$LPS_TABLE" "$WORK_DIR/summed_lps_by_chrom"
allele_length_table=$WORK_DIR/hprc256_tr_allele_lengths.247_samples.txt.gz
if [[ ! -f "$allele_length_table" ]]; then
    sample_order=$(bcftools view -h -S "$WORK_DIR/samples.txt" "$TRGT_VCF" | bcftools query -l | paste -sd $'\t' -)
    { printf 'trid\tmotif\t%s\n' "$sample_order"
      # Variation cluster records are included here and skipped by write_summed_diploid_values_by_chrom.py
      bcftools view -r "$(seq -s, -f 'chr%g' 1 22)" -S "$WORK_DIR/samples.txt" -Ou "$TRGT_VCF" \
        | bcftools query -f '%INFO/TRID\t%INFO/MOTIFS[\t%AL]\n'
    } | bgzip -@ 4 > "$allele_length_table.partial"
    mv "$allele_length_table.partial" "$allele_length_table"
fi
write_summed_values_by_chrom_unless_done "$allele_length_table" "$WORK_DIR/summed_tr_allele_length_by_chrom"

# 6. LD scores per autosome
python3 scripts/compute_tr_ld_with_disease_gwas_credible_sets.py --samples-file "$WORK_DIR/samples.txt" \
    --thousand-genomes-metadata "$METADATA_TSV" \
    --trid-metadata-tsv "$TRID_METADATA_TSV" \
    --summed-lps-dir "$WORK_DIR/summed_lps_by_chrom" \
    --summed-allele-length-dir "$WORK_DIR/summed_tr_allele_length_by_chrom" \
    --panel-dir "$PANEL_DIR" \
    --credible-sets-parquet "$WORK_DIR/disease_credible_sets.parquet" \
    --members-parquet "$WORK_DIR/disease_credible_set_members.parquet" \
    --output-dir "$WORK_DIR/scores_by_chrom"

# 7. Rare disease terms and rare-disease GWAS Catalog hits, with gene-lookup's rare disease definition
for url_and_path in "$GWAS_CATALOG_URL $GWAS_CATALOG_ZIP" "$MONDO_OBO_URL $MONDO_OBO"; do
    read -r url path <<< "$url_and_path"
    [[ -f "$path" ]] && continue
    mkdir -p "$(dirname "$path")"
    curl -s --fail -L --retry 3 -o "$path.part" "$url"
    mv "$path.part" "$path"
done
python3 scripts/prepare_rare_disease_gwas_catalog_hits.py --mondo-obo "$MONDO_OBO" \
    --gwas-catalog-zip "$GWAS_CATALOG_ZIP" --output-dir "$WORK_DIR/rare_disease_gwas"

# 8. The lookup JSONs for the loader: LD with disease credible sets, and rare-disease GWAS hits near each locus
python3 scripts/build_disease_gwas_ld_lookup_json.py --scores-dir "$WORK_DIR/scores_by_chrom" \
    --credible-sets-parquet "$WORK_DIR/disease_credible_sets.parquet" \
    --rare-disease-mondo-terms-tsv "$WORK_DIR/rare_disease_gwas/rare_disease_mondo_terms.tsv" \
    --output-json disease_gwas_ld_lookup.json.gz
python3 scripts/build_rare_disease_gwas_hits_nearby_lookup_json.py --catalog-bed "$CATALOG_BED" \
    --hits-parquet "$WORK_DIR/rare_disease_gwas/rare_disease_gwas_catalog_hits.parquet" \
    --output-json rare_disease_gwas_hits_nearby_lookup.json.gz
