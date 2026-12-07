"""Reformats the All of Us (AoU) phase 2 TRGT summary tables that Danzi shared into the per-locus tables that
../bigquery-proxy/load_bigquery_main_table.py loads as the AoU2Mid, AoU2MidTotalLength, AoU2High and
AoU2HighTotalLength datasets.

Danzi's tables (in AoU_phase2_from_Danzi/) come in two coverage tiers, midCov (11,150 genomes) and highCov (1,145
genomes). Two tables per tier are read here, plus two shorter-allele tables for highCov, with all sizes in base pairs:

    lpsPerMotifStats_trgt.TRExplorer_v2.<tier>.txt.gz: one row per (TRID, longest pure segment motif), summarizing
        the N_motif alleles whose longest pure segment (LPS) has that motif. The same layout as the phase 1
        AoULR_phase1_TRGT_Weisburd_v1_lpsStats.txt.gz table that combine_AoU_tables.py reads.
    alleleLengthStats_trgt.TRExplorer_v2.<tier>.txt.gz: one row per TRID, summarizing the total allele lengths of its
        N called alleles.
    lpsAllMotifStats_trgt.TRExplorer_v2_shorterAllele.highCov.txt.gz and
    alleleLengthStats_trgt.TRExplorer_v2_shorterAllele.highCov.txt.gz: one row per TRID, summarizing one allele per
        sample (see below), by the LPS of any motif and by the total length.

A TRID is either one locus ("chrom-start-end-motif") or a comma-separated list of the loci inside a variation
cluster. A locus can have its own TRID, be listed in the TRIDs of one or more clusters, or both. Clusters can be nested or
overlap, so a locus can be listed in several of them, and a locus can also lie between a cluster's first and last loci
without being listed in its TRID.

LPS datasets (AoU2Mid, AoU2High): rows are assigned to loci by the rule that combine_AoU_tables.py also uses for phase 1
(AoU_LPS_row_to_locus_assignment.py). A row is assigned to every locus of its TRID whose motif matches the LPS motif on
the same strand (several loci of a variation cluster can share a motif). A row is kept only if it covers more than half
of the TRID's called alleles. A locus whose LPS is described by several TRIDs gets the narrowest one, as the HPRC256 LPS
columns use each locus's narrowest TRGT interval, and of a cluster and the locus's own TRID with the same span, its own
TRID. A locus with different rows in its narrowest TRIDs (two rows in one TRID, or rows in several clusters of the same
span) gets no statistics. The VariationClusterSpan column gives the span of the cluster that a locus's row came from.

Total length datasets (AoU2MidTotalLength, AoU2HighTotalLength): as for the HPRC256TotalLength columns, a locus inside a
variation cluster gets the total length of the whole cluster divided by its own motif length, since TRGT's single-locus
allele lengths for a repeat inside a cluster often absorb the variation of its neighbors. A locus listed in the TRIDs of
several overlapping clusters gets the narrowest of them. A locus that lies inside a cluster's span without being listed
in its TRID keeps its own TRID's statistics. The span of a
cluster is measured from the start of its first locus to the end of its last one, since Danzi's tables don't give the
cluster's own interval, which can extend further. A locus whose narrowest clusters (several of the same span) give
different statistics gets none. A locus in no cluster gets its own TRID. The VariationClusterSpan column gives the span
of the cluster whose total length a locus got.

The highCov datasets (AoU2High, AoU2HighTotalLength) also get short-allele and hemizygous columns from Danzi's
shorter-allele tables (SHORT_ALLELE_TABLE_BY_DATASET_NAME), which summarize one allele per sample: the min, mode,
standard deviation, median, 99th percentile, max and number of the shorter alleles (ShortAllele* columns), from the row
of the same TRID as the locus's other statistics, and on chrX and chrY, where those tables hold the male (hemizygous)
calls, the same values as HemiAllele* columns. The midCov tier has no shorter-allele tables.

Sizes are converted to repeats as for AoU1: the min, mode, median, 99th percentile and max are divided by the locus's
motif length and rounded down, and the standard deviation is divided by the motif length. The standard deviation is
ranked among loci with the same canonical motif, as for AoU1.

Usage:
    python3 reformat_AoU_phase2_tables.py [--input-dir AoU_phase2_from_Danzi] [--output-dir AoU_phase2_from_Danzi]
"""

import argparse
import pathlib
import sys

import pandas as pd

from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif

from AoU_LPS_row_to_locus_assignment import assign_lps_rows_to_the_loci_with_their_motif, \
    compute_trid_chrom_start_and_end, compute_variation_cluster_span, explode_trids_into_loci, map_unique_values

# The stdev ranking that the loader also uses for the other population datasets
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "bigquery-proxy"))
from stdev_rank_by_motif import rank_stdev_among_loci_with_the_same_motif  # noqa: E402

# Danzi's coverage tier name -> the TRExplorer dataset names of its LPS and total length statistics
DATASET_NAMES_BY_COVERAGE_TIER = {
    "midCov": ("AoU2Mid", "AoU2MidTotalLength"),
    "highCov": ("AoU2High", "AoU2HighTotalLength"),
}

# The columns read from both of Danzi's tables, other than the TRID and allele counts
SIZE_STATISTIC_COLUMNS = ["0thPercentile", "50thPercentile", "99thPercentile", "100thPercentile", "mode", "std"]

# Standard deviations are compared (to find identical rows and to rank loci) after rounding to this many decimal places,
# since Danzi's tables give the same distribution standard deviations that differ in the last few digits (e.g.
# 0.4885995078912319 and 0.4885995078912349 for two clusters with the same alleles)
STDEV_DECIMAL_PLACES_FOR_COMPARISONS = 9

# Danzi's shorter-allele tables, which only the highCov tier has. They summarize one allele per sample: the shorter of
# the two on the autosomes, and the male (hemizygous) call on chrX and chrY, where they leave out the females. The LPS
# one (lpsAllMotifStats) summarizes the longest pure segment of any motif, not only of the locus's motif.
SHORT_ALLELE_TABLE_BY_DATASET_NAME = {
    "AoU2High": "lpsAllMotifStats_trgt.TRExplorer_v2_shorterAllele.highCov.txt.gz",
    "AoU2HighTotalLength": "alleleLengthStats_trgt.TRExplorer_v2_shorterAllele.highCov.txt.gz",
}
HEMIZYGOUS_CHROMOSOMES = {"X", "Y"}
# The highCov tier has 1,145 samples (2,290 alleles in the main tables), 396 of them male (the number of chrY calls). A
# shorter-allele row that counts more alleles than that (105 rows, e.g. N = 12,269 at 1-9314195-9314203-A, whose main
# table row has 2,290) does not summarize one allele per sample, so it is left out.
MAX_SHORT_ALLELES_ON_AUTOSOMES = 1145
MAX_SHORT_ALLELES_ON_HEMIZYGOUS_CHROMOSOMES = 396


def compute_trid_span(trid):
    """Returns the number of base pairs from the start of a TRID's first locus to the end of its last one.

    Args:
        trid: one locus ("1-100-120-CA") or a comma-separated list of loci on one chromosome.

    Returns:
        int
    """
    _, start, end = compute_trid_chrom_start_and_end(trid)
    return end - start


def read_table_without_duplicate_rows(path, columns):
    """Reads the given columns of one of Danzi's tables, keeping one copy of rows that summarize the same alleles.

    Danzi's tables summarize some TRIDs more than once, with the same values in every column but sometimes a different
    mode, when two allele sizes are tied for the most common one. A copy loses nothing, and of the tied modes the
    smallest is kept, as scipy.stats.mode does.
    """
    print(f"Reading {path}")
    df = pd.read_table(path, usecols=columns)
    num_rows = len(df)
    df = df.drop_duplicates()
    num_rows_without_exact_duplicates = len(df)
    columns_other_than_mode = [column for column in df.columns if column != "mode"]
    df = df.sort_values("mode", kind="stable").drop_duplicates(columns_other_than_mode).sort_index()
    print(f"Read {num_rows:,d} rows, {num_rows_without_exact_duplicates:,d} after dropping rows that repeat another row "
          f"exactly, and {len(df):,d} after keeping the smallest of tied modes")
    return df


def drop_loci_with_conflicting_rows(df, description):
    """Drops every row of a LocusId that has more than one row.

    Args:
        df: table with a LocusId column.
        description: what the rows of a LocusId are, for the printed count.
    """
    conflicting = df["LocusId"].duplicated(keep=False)
    if conflicting.any():
        print(f"Dropping {df.loc[conflicting, 'LocusId'].nunique():,d} loci with more than one {description}, e.g. "
              f"{sorted(df.loc[conflicting, 'LocusId'].unique())[:3]}")
    return df[~conflicting]


def keep_rows_of_the_first_trids_of_each_locus(df, sort_columns, description):
    """Keeps the rows of the TRIDs that come first for each locus, and drops loci whose first TRIDs disagree.

    Several TRIDs can tie for first (e.g. two clusters with the same span). Tied rows with the same statistics (standard
    deviations compared after rounding to STDEV_DECIMAL_PLACES_FOR_COMPARISONS) are one row (of the TRID that sorts
    first), and a locus whose tied rows have different statistics gets none, since nothing here tells which is right.

    Args:
        df: table with the columns LocusId, TRID, NumCalledAlleles, SIZE_STATISTIC_COLUMNS and sort_columns.
        sort_columns: the columns that order each locus's TRIDs, best first.
        description: what the kept rows of a locus are, for the printed count of dropped loci.

    Returns:
        DataFrame with one row per kept LocusId.
    """
    df = df.sort_values(["LocusId"] + sort_columns + ["TRID"])
    first_values = df.groupby("LocusId")[sort_columns].transform("first")
    df = df[(df[sort_columns] == first_values).all(axis=1)]
    statistics_to_compare = df[["LocusId", "NumCalledAlleles"] + SIZE_STATISTIC_COLUMNS].assign(
        std=df["std"].round(STDEV_DECIMAL_PLACES_FOR_COMPARISONS))
    df = df[~statistics_to_compare.duplicated()]
    return drop_loci_with_conflicting_rows(df, description)


def assign_lps_rows_to_loci(lps_per_motif_stats, called_alleles_by_trid):
    """Picks the row of the LPS table that describes each locus.

    Args:
        lps_per_motif_stats: lpsPerMotifStats table from read_table_without_duplicate_rows, with the columns TRID,
            LPS_Motif, N_motif and SIZE_STATISTIC_COLUMNS.
        called_alleles_by_trid: Series of the number of called alleles of each TRID.

    Returns:
        DataFrame with one row per LocusId: its LPS statistics, the TRID they came from, the locus's Motif, and the
        TRID's number of called alleles (NumCalledAlleles).

    Raises:
        ValueError: if a TRID of the LPS table has no number of called alleles, or more than one.
    """
    # A row with one allele (or none with a standard deviation) can't describe the cohort
    df = assign_lps_rows_to_the_loci_with_their_motif(
        lps_per_motif_stats[lps_per_motif_stats["std"].notna()], called_alleles_by_trid)

    # The narrowest TRID first, and of TRIDs with the same span, the locus's own TRID (False sorts before True)
    df = df.assign(trid_span=map_unique_values(df["TRID"], compute_trid_span), is_cluster=df["TRID"].str.contains(","))
    df = keep_rows_of_the_first_trids_of_each_locus(
        df, ["trid_span", "is_cluster"], "different row in its narrowest TRIDs")
    return df.drop(columns=["LPS_Motif", "N_motif", "trid_span", "is_cluster"])


def assign_total_length_rows_to_loci(allele_length_stats):
    """Picks the row of the total allele length table that describes each locus.

    Args:
        allele_length_stats: alleleLengthStats table from read_table_without_duplicate_rows, with the columns TRID,
            N and SIZE_STATISTIC_COLUMNS.

    Returns:
        DataFrame with one row per LocusId: its total length statistics, the TRID they came from, the locus's Motif,
        and the TRID's number of called alleles (NumCalledAlleles).

    Raises:
        ValueError: if the table has two different rows for one TRID.
    """
    if allele_length_stats["TRID"].duplicated().any():
        raise ValueError(f"The allele length table has different rows for the same TRID, e.g. "
                         f"{allele_length_stats.loc[allele_length_stats['TRID'].duplicated(), 'TRID'].iloc[0]}")

    df = allele_length_stats[allele_length_stats["std"].notna()].rename(columns={"N": "NumCalledAlleles"})
    df = explode_trids_into_loci(df)
    df = df.assign(
        is_single_locus=~df["TRID"].str.contains(","),
        trid_span=map_unique_values(df["TRID"], compute_trid_span),
    )
    # A cluster first (False sorts before True), then the narrowest
    df = keep_rows_of_the_first_trids_of_each_locus(
        df, ["is_single_locus", "trid_span"], "different row in its narrowest clusters")
    print(f"{(~df['is_single_locus']).sum():,d} out of {len(df):,d} loci get the total length of a variation cluster")
    return df.drop(columns=["is_single_locus", "trid_span"])


def convert_size_statistics_to_repeats(size_statistics, num_alleles, motif_length):
    """Converts the size statistics of Danzi's tables from base pairs to repeats.

    The min, mode, median, 99th percentile and max are divided by the motif length and rounded down, and the standard
    deviation is divided by the motif length.

    Args:
        size_statistics: table with the SIZE_STATISTIC_COLUMNS, in base pairs, one row per locus. Missing values stay
            missing.
        num_alleles: Series of the number of alleles each row summarizes.
        motif_length: Series of each locus's motif length, with the same index as size_statistics.

    Returns:
        dict of Series, in the order Min, Mode, Stdev, Median, 99thPercentile, Max, NumCalledAlleles. Min, Mode, Max and
        NumCalledAlleles are nullable integers.
    """
    return {
        "Min": (size_statistics["0thPercentile"] // motif_length).astype("Int64"),
        "Mode": (size_statistics["mode"] // motif_length).astype("Int64"),
        "Stdev": size_statistics["std"] / motif_length,
        "Median": size_statistics["50thPercentile"] // motif_length,
        "99thPercentile": size_statistics["99thPercentile"] // motif_length,
        "Max": (size_statistics["100thPercentile"] // motif_length).astype("Int64"),
        "NumCalledAlleles": num_alleles.astype("Int64"),
    }


def convert_to_repeats_and_rank_stdev_by_motif(df):
    """Converts the statistics of each locus from base pairs to repeats and ranks the standard deviations.

    Args:
        df: one row per LocusId, with the columns LocusId, Motif, TRID, NumCalledAlleles and SIZE_STATISTIC_COLUMNS.

    Returns:
        DataFrame sorted by LocusId, with the columns LocusId, Motif, TRID, VariationClusterSpan (the span of the TRID
        when it's a variation cluster, else empty), MinAllele, ModeAllele, Stdev, Median, 99thPercentile, MaxAllele,
        NumCalledAlleles, StdevRankByMotif, StdevRankTotalNumberByMotif and StdevRankPercentile. All but LocusId, Motif
        and TRID are loaded into BigQuery under the dataset's prefix, VariationClusterSpan for all four datasets (for
        the total length ones, the span of the narrowest cluster whose total length the locus gets).
    """
    result = pd.DataFrame({
        "LocusId": df["LocusId"],
        "Motif": df["Motif"],
        "TRID": df["TRID"],
        "VariationClusterSpan": map_unique_values(df["TRID"], compute_variation_cluster_span),
        **convert_size_statistics_to_repeats(df, df["NumCalledAlleles"], df["Motif"].str.len()),
    }).rename(columns={"Min": "MinAllele", "Mode": "ModeAllele", "Max": "MaxAllele"})
    # Ranked after rounding, so that loci with the same distribution get the same rank
    result["StdevRankByMotif"], result["StdevRankTotalNumberByMotif"], result["StdevRankPercentile"] = \
        rank_stdev_among_loci_with_the_same_motif(result["Stdev"].round(STDEV_DECIMAL_PLACES_FOR_COMPARISONS),
                                                  map_unique_values(result["Motif"], compute_canonical_motif))
    return result.sort_values("LocusId", ignore_index=True)


def add_short_and_hemizygous_allele_columns(per_locus, short_allele_stats):
    """Adds the statistics of a shorter-allele table, from the row of each locus's TRID.

    Each locus gets the shorter-allele row of the same TRID as its other statistics.

    Args:
        per_locus: table from convert_to_repeats_and_rank_stdev_by_motif.
        short_allele_stats: a SHORT_ALLELE_TABLE_BY_DATASET_NAME table from read_table_without_duplicate_rows, with the
            columns TRID, N and SIZE_STATISTIC_COLUMNS (in base pairs).

    Returns:
        per_locus with the columns ShortAlleleMin, ShortAlleleMode, ShortAlleleStdev, ShortAlleleMedian,
        ShortAllele99thPercentile, ShortAlleleMax and ShortAlleleNumCalledAlleles added for every locus with a row,
        and the HemiAllele* columns, the same values, for the loci on chrX and chrY only. Sizes are in repeats, divided
        by the motif length and rounded down, as for the dataset's other statistics, and the standard deviation is
        divided by the motif length. Empty for loci with no row, or with more than one different row for their TRID.
    """
    chrom = short_allele_stats["TRID"].str.split("-", n=1).str[0]
    max_alleles = chrom.isin(HEMIZYGOUS_CHROMOSOMES).map(
        {True: MAX_SHORT_ALLELES_ON_HEMIZYGOUS_CHROMOSOMES, False: MAX_SHORT_ALLELES_ON_AUTOSOMES})
    too_many_alleles = short_allele_stats["N"] > max_alleles
    print(f"Leaving out {too_many_alleles.sum():,d} shorter-allele rows that count more alleles than there are samples, "
          f"e.g. {short_allele_stats.loc[too_many_alleles, 'TRID'].head(3).tolist()}")
    df = drop_loci_with_conflicting_rows(short_allele_stats[~too_many_alleles].rename(columns={"TRID": "LocusId"}),
                                         "different shorter-allele row for the TRID").set_index("LocusId")

    # The row of each locus's TRID, in per_locus's order and index
    rows_of_the_locus_trids = df.reindex(per_locus["TRID"]).set_index(per_locus.index)
    statistics = convert_size_statistics_to_repeats(
        rows_of_the_locus_trids, rows_of_the_locus_trids["N"], per_locus["Motif"].str.len())
    is_hemizygous = per_locus["LocusId"].str.split("-", n=1).str[0].isin(HEMIZYGOUS_CHROMOSOMES)
    return per_locus.assign(
        **{f"ShortAllele{statistic}": values for statistic, values in statistics.items()},
        **{f"HemiAllele{statistic}": values.where(is_hemizygous) for statistic, values in statistics.items()},
    )


def add_short_and_hemizygous_allele_columns_if_available(per_locus, dataset_name, input_dir):
    """Returns per_locus with the short-allele and hemizygous columns of its dataset's shorter-allele table, or as is if the
    dataset has none (see SHORT_ALLELE_TABLE_BY_DATASET_NAME)."""
    if dataset_name not in SHORT_ALLELE_TABLE_BY_DATASET_NAME:
        return per_locus
    short_allele_stats = read_table_without_duplicate_rows(
        input_dir / SHORT_ALLELE_TABLE_BY_DATASET_NAME[dataset_name], ["TRID", "N"] + SIZE_STATISTIC_COLUMNS)
    return add_short_and_hemizygous_allele_columns(per_locus, short_allele_stats)


def write_table(df, path):
    df.to_csv(path, sep="\t", index=False)
    print(f"Wrote {len(df):,d} loci to {path}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=pathlib.Path, default=pathlib.Path(__file__).parent / "AoU_phase2_from_Danzi",
                        help="Directory with Danzi's lpsPerMotifStats and alleleLengthStats tables, and the highCov "
                             "lpsAllMotifStats and alleleLengthStats _shorterAllele tables")
    parser.add_argument("--output-dir", type=pathlib.Path, default=pathlib.Path(__file__).parent / "AoU_phase2_from_Danzi",
                        help="Directory to write the <dataset name>.per_locus.tsv.gz tables to")
    args = parser.parse_args()

    for coverage_tier, (lps_dataset_name, total_length_dataset_name) in DATASET_NAMES_BY_COVERAGE_TIER.items():
        print("-" * 80)
        allele_length_stats = read_table_without_duplicate_rows(
            args.input_dir / f"alleleLengthStats_trgt.TRExplorer_v2.{coverage_tier}.txt.gz",
            ["TRID", "N"] + SIZE_STATISTIC_COLUMNS)
        lps_per_motif_stats = read_table_without_duplicate_rows(
            args.input_dir / f"lpsPerMotifStats_trgt.TRExplorer_v2.{coverage_tier}.txt.gz",
            ["TRID", "LPS_Motif", "N_motif"] + SIZE_STATISTIC_COLUMNS)

        lps = assign_lps_rows_to_loci(lps_per_motif_stats, allele_length_stats.set_index("TRID")["N"])
        write_table(add_short_and_hemizygous_allele_columns_if_available(
                        convert_to_repeats_and_rank_stdev_by_motif(lps), lps_dataset_name, args.input_dir),
                    args.output_dir / f"{lps_dataset_name}.per_locus.tsv.gz")
        del lps_per_motif_stats, lps

        total_length = assign_total_length_rows_to_loci(allele_length_stats)
        write_table(add_short_and_hemizygous_allele_columns_if_available(
                        convert_to_repeats_and_rank_stdev_by_motif(total_length), total_length_dataset_name,
                        args.input_dir),
                    args.output_dir / f"{total_length_dataset_name}.per_locus.tsv.gz")


if __name__ == "__main__":
    main()
