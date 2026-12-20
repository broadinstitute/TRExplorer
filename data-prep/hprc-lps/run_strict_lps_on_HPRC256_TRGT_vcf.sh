#!/usr/bin/env bash
# Computes the longest pure segment (LPS) of each catalog motif (and, in the second table below, of each motif that
# strict-lps discovers) in each allele of the unique-TRID HPRC256 TRGT VCF with
# strict-lps (https://github.com/broadinstitute/strict-lps): the largest number of consecutive exact copies of the motif, starting
# anywhere in the allele for a catalog motif, and counting only copies outside every catalog motif copy for a
# discovered motif. It writes trgt-lps 0.11.0's table format (trid, motif, then one column per sample), which
# generate_lps_tables.sh and write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py read.
#
# It writes two tables:
#   hprc-strict-lps.unique_trids.txt.gz: only the motifs in each record's INFO/MOTIFS (--only-known-motifs). The
#       BigQuery LPS columns and the per-sample lps fields come from this table.
#   hprc-strict-lps.with_discovered_motifs.unique_trids.txt.gz: the same rows, plus a row for each novel motif that
#       strict-lps discovers in the record's alleles. add_motif_lps_column_to_per_sample_data_file.py reads it to give
#       the locus page's LPS charts their motif dropdown.
# The catalog-motif rows of the second table must equal the rows of the first; the script stops if they don't.
#
# strict-lps is built from $STRICT_LPS_REPO (default: $HOME/code/strict-lps), and its version and git commit are printed
# first ("-dirty" after the commit means the checkout had uncommitted changes).
#
# Like trgt-lps, strict-lps (from commit 77ea06c on) writes no row for a record where no sample has a call, so the
# catalog-only table (hprc-strict-lps.unique_trids.txt.gz) has the same (trid, motif) rows as the trgt-lps table that
# run_trgt_lps_per_chromosome.sh made, and every file made from it has the same rows as before.

set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

STRICT_LPS_REPO=${STRICT_LPS_REPO:-$HOME/code/strict-lps}
STRICT_LPS=$STRICT_LPS_REPO/target/release/strict-lps
BATCH_DIR=hprc-lps_2026-05-19
VCF=$BATCH_DIR/trgt-hprc.unique_trids.vcf.gz
OUT=$BATCH_DIR/hprc-strict-lps.unique_trids.txt.gz
OUT_WITH_DISCOVERED_MOTIFS=$BATCH_DIR/hprc-strict-lps.with_discovered_motifs.unique_trids.txt.gz
THREADS=8

# Leave no partial table behind if a step dies mid-write.
trap 'rm -f "$OUT.tmp" "$OUT_WITH_DISCOVERED_MOTIFS.tmp"' EXIT

cargo build --release --quiet --manifest-path "$STRICT_LPS_REPO/Cargo.toml"
commit=$(git -C "$STRICT_LPS_REPO" rev-parse HEAD)
if ! git -C "$STRICT_LPS_REPO" diff --quiet HEAD; then
    commit="$commit-dirty"
fi
echo "=== $(date '+%Y-%m-%d %H:%M:%S')  $("$STRICT_LPS" --version), commit $commit"

"$STRICT_LPS" --only-known-motifs --threads $THREADS "$VCF" | bgzip -@ 4 > "$OUT.tmp"
"$STRICT_LPS" --threads $THREADS "$VCF" | bgzip -@ 4 > "$OUT_WITH_DISCOVERED_MOTIFS.tmp"

# The catalog-motif rows come first in each record's rows, in INFO/MOTIFS order, so keeping the rows whose (trid, motif)
# is in the first table must give back the first table line for line.
if ! cmp -s <(gzip -dc "$OUT.tmp") <(gzip -dc "$OUT_WITH_DISCOVERED_MOTIFS.tmp" | awk -F'\t' '
        NR == FNR { catalog_row_keys[$1 "\t" $2] = 1; next }
        ($1 "\t" $2) in catalog_row_keys' <(gzip -dc "$OUT.tmp" | cut -f 1,2) -); then
    echo "ERROR: the catalog-motif rows of $OUT_WITH_DISCOVERED_MOTIFS differ from $OUT" >&2
    exit 1
fi

mv "$OUT.tmp" "$OUT"
mv "$OUT_WITH_DISCOVERED_MOTIFS.tmp" "$OUT_WITH_DISCOVERED_MOTIFS"
ls -l "$OUT" "$OUT_WITH_DISCOVERED_MOTIFS"
echo "=== $(date '+%Y-%m-%d %H:%M:%S')  done"
