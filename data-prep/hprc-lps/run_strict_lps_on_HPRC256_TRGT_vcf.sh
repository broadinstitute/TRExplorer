#!/usr/bin/env bash
# Computes the longest pure segment (LPS) of each catalog motif in each allele of the unique-TRID HPRC256 TRGT VCF with
# strict-lps (https://github.com/bw2/strict-lps): the largest number of consecutive exact copies of the motif, starting
# anywhere in the allele. It writes trgt-lps 0.11.0's table format (trid, motif, then one column per sample), which
# generate_lps_tables.sh and write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py read.
#
# strict-lps is built from $STRICT_LPS_REPO (default: $HOME/code/strict-lps), and its version and git commit are printed
# first ("-dirty" after the commit means the checkout had uncommitted changes).
#
# trgt-lps writes no row for a record where no sample has a call, while strict-lps writes a row of "." cells. Those rows
# are left out, so the table has the same (trid, motif) rows as the trgt-lps table that run_trgt_lps_per_chromosome.sh
# made, and every file made from it has the same rows as before.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

STRICT_LPS_REPO=${STRICT_LPS_REPO:-$HOME/code/strict-lps}
STRICT_LPS=$STRICT_LPS_REPO/target/release/strict-lps
BATCH_DIR=hprc-lps_2026-05-19
VCF=$BATCH_DIR/trgt-hprc.unique_trids.vcf.gz
OUT=$BATCH_DIR/hprc-strict-lps.unique_trids.txt.gz
THREADS=8

# Leave no partial table behind if a step dies mid-write.
trap 'rm -f "$OUT.tmp"' EXIT

cargo build --release --quiet --manifest-path "$STRICT_LPS_REPO/Cargo.toml"
commit=$(git -C "$STRICT_LPS_REPO" rev-parse HEAD)
if ! git -C "$STRICT_LPS_REPO" diff --quiet HEAD; then
    commit="$commit-dirty"
fi
echo "=== $(date '+%Y-%m-%d %H:%M:%S')  $("$STRICT_LPS" --version), commit $commit"

"$STRICT_LPS" --only-cataloged-motifs --threads $THREADS "$VCF" \
    | awk -F'\t' 'NR == 1 { print; next } { for (i = 3; i <= NF; i++) if ($i != ".") { print; next } }' \
    | bgzip -@ 4 > "$OUT.tmp"
mv "$OUT.tmp" "$OUT"
ls -l "$OUT"
echo "=== $(date '+%Y-%m-%d %H:%M:%S')  done"
