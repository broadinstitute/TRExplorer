"""Combines multiple AoU (All of Us) data tables into a single output table.

This script merges three input tables:
- AoULR_phase1_TRGT_Weisburd_v1_lpsStats.txt.gz
- AoULR_phase1_TRGT_Weisburd_v1_distinctAndTotalAlleles.txt.gz
- AoULR_phase1_TRGT_Weisburd_v1.0.1_TRConstraint.txt.gz

It filters to keep only rows whose longest pure segment motif matches the locus motif on the same
strand, and only rows that cover more than half of their locus's called alleles, computes additional
statistics, and outputs a combined table with OE_len_percentile, StdevRankByMotif and
VariationClusterSpan (the span of the variation cluster TRID that a locus's row came from) columns.
"""

import pathlib
import sys

import pandas as pd
from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif

from AoU_LPS_row_to_locus_assignment import assign_lps_rows_to_the_loci_with_their_motif, \
    compute_variation_cluster_span, map_unique_values

# The stdev ranking that the loader also uses for the other population datasets
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "bigquery-proxy"))
from stdev_rank_by_motif import rank_stdev_among_loci_with_the_same_motif  # noqa: E402

filenames = [
    "AoULR_phase1_TRGT_Weisburd_v1_lpsStats.txt.gz",
    "AoULR_phase1_TRGT_Weisburd_v1_distinctAndTotalAlleles.txt.gz",
    "AoULR_phase1_TRGT_Weisburd_v1.0.1_TRConstraint.txt.gz"
]

df_list = []

print("-" * 80)
for filename in filenames:
    print(f"Reading {filename}")
    df = pd.read_table(filename)
    print(f"Read {len(df):,} rows with {len(df.TRID.unique()):,} unique TRIDs from {filename} and {len(df.columns):,} columns:\n\t\t{', '.join(df.columns)}")
    df_list.append(df)
    print("-" * 80)

df = df_list[0]
df = df[df.Stdev.notna()]

# Each input row summarizes only the N_motif alleles whose longest pure segment had its motif, so a
# locus can have several rows, e.g. one for a single allele with an odd pure run hundreds of bp long.
# A row is assigned to the loci of its TRID with the row's motif on the same strand (every one of them
# when several loci of a variation cluster share the motif), and kept only if it covers more than half
# of the TRID's called alleles, since only then does it describe the cohort (see
# AoU_LPS_row_to_locus_assignment.py). The output keeps the strand-merged canonical motif. The
# input also sometimes summarizes the same locus more than once for the whole cohort (its rows' N_motif
# add up to more than numCalledAlleles). When only one of those summaries has a row covering more than
# half of the alleles, that row is kept: in the cases checked, it is the summary of the locus itself,
# while the other summary is dominated by a longer neighbouring run. When several do, the
# conflicting-rows check below drops the locus. A locus with no such row, e.g. a homopolymer inside a
# variation cluster whose longest pure segment is another locus's motif in most alleles, gets no All of
# Us statistics rather than a minority's.
alleles_per_locus = df_list[1].set_index("TRID")["numCalledAlleles"]
df = assign_lps_rows_to_the_loci_with_their_motif(
    df.rename(columns={"longestPureSegmentMotif": "LPS_Motif"}), alleles_per_locus)
df = df.rename(columns={"LPS_Motif": "longestPureSegmentMotif", "LocusId": "TRID2", "Motif": "motif"}).drop(
    columns=["NumCalledAlleles"])
df["longestPureSegmentMotif"] = df["longestPureSegmentMotif"].apply(compute_canonical_motif)
df["canonical_motif"] = df["motif"].apply(compute_canonical_motif)

n_motif_sum_per_trid = df_list[0].drop_duplicates().groupby("TRID")["N_motif"].sum()
trids_summarized_more_than_once = n_motif_sum_per_trid.index[
    n_motif_sum_per_trid > alleles_per_locus.reindex(n_motif_sum_per_trid.index)]

# A row that repeats another row in every column is the same summary of the same locus written
# twice, so keeping one copy loses nothing.
before = len(df)
df = df.drop_duplicates()
print(f"Kept {len(df):,} out of {before:,} ({100 * len(df) / before:.2f}%) rows after dropping rows "
      f"that repeat another row exactly")

# Whatever still shares a TRID2 is one locus summarized more than once for the whole cohort, with a row
# covering more than half of the alleles in each summary and conflicting numbers (e.g. the same N_motif
# but a different Stdev), and nothing here can tell which summary is right. Drop the locus rather than
# pick a row, so that it ends up with no All of Us statistics at all instead of arbitrary ones. Fixing
# this for real needs a corrected input table.
ambiguous = df.TRID2.duplicated(keep=False)
if ambiguous.any():
    examples = sorted(df.TRID2[ambiguous].unique())[:3]
    print(f"WARNING: dropping {df.TRID2[ambiguous].nunique():,} loci ({ambiguous.sum():,} rows) that "
          f"are summarized more than once with conflicting values, e.g. {examples}")
    df = df[~ambiguous]

print(f"Kept the only summary with a row covering more than half of the called alleles at "
      f"{df.TRID.isin(trids_summarized_more_than_once).sum():,} loci that the input summarizes more than once")

# Every consumer of this table keys on TRID2, so it has to identify a row on its own.
if df.TRID2.duplicated().any():
    raise ValueError(f"TRID2 is not unique: {df.TRID2.duplicated().sum():,} rows share one")

# join on the full TRID column since the other 2 tables only have 1 row per full TRID
df_list[0] = df

for df in df_list:
    df.set_index("TRID", inplace=True)

print(f"Joining dataframes: {filenames[0]} and {filenames[1]}")
df = df_list[0].join(df_list[1], how="left")
df.reset_index(inplace=True)
print(f"Resulting dataframe has {len(df):,} rows with {len(df.TRID.unique()):,} unique TRIDs and {len(df.columns):,} columns")

print(f"Joining dataframes: df and {filenames[2]}")
df.set_index("TRID", inplace=True)
df = df.join(df_list[2], how="left")
df.reset_index(inplace=True)
print(f"Resulting dataframe has {len(df):,} rows with {len(df.TRID.unique()):,} unique TRIDs and {len(df.columns):,} columns")

df["OE_len_percentile"] = df["OE_len"].rank(pct=True)

df['StdevRankByMotif'], df['StdevRankTotalNumberByMotif'], _ = rank_stdev_among_loci_with_the_same_motif(
    df["Stdev"], df["canonical_motif"])

df["VariationClusterSpan"] = map_unique_values(df["TRID"], compute_variation_cluster_span)

output_filename = "AoULR_phase1_TRGT_Weisburd_v1_combined.txt.gz"
df.to_csv(output_filename, sep="\t", index=False, header=True)
print(f"Wrote {len(df):,} rows to {output_filename}")
