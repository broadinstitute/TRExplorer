"""How TRExplorer ranks the allele size standard deviation of a locus among the loci with the same motif.

Shared by the scripts that make or load the population datasets: ../data-prep/combine_AoU_tables.py (AoU1),
../data-prep/reformat_AoU_phase2_tables.py (AoU2Mid, AoU2High, ...), load_bigquery_main_table.py (the AoU1 percentile)
and bigquery_loader_utils.py (HPRC256, HPRC256TotalLength and TenK10K, for load_bigquery_main_table.py and, for
HPRC256, add_or_update_hprc256_lps_columns_in_catalog_table.py; Asm305 and Asm305TotalLength, for
load_bigquery_main_table.py and add_or_update_asm305_columns_in_catalog_table.py). Each caller decides which loci and
which standard deviation values (e.g. rounded) to rank.
"""


def rank_stdev_among_loci_with_the_same_motif(stdev, canonical_motif):
    """Ranks each locus's standard deviation among the loci with the same canonical motif.

    Args:
        stdev: pandas Series of standard deviations, one per locus.
        canonical_motif: pandas Series of the loci's canonical motifs, with the same index.

    Returns:
        (rank, total, percentile) pandas Series: the rank (1 = the highest standard deviation; tied loci share the
        better rank), the number of loci with the motif, and compute_stdev_rank_percentile of the two.
    """
    stdev_by_motif = stdev.groupby(canonical_motif)
    rank = stdev_by_motif.rank(method="min", ascending=False).astype(int)
    total = stdev_by_motif.transform("size").astype(int)
    return rank, total, compute_stdev_rank_percentile(rank, total)


def compute_stdev_rank_percentile(rank, total):
    """Returns the fraction of loci with the same motif whose standard deviation is equal or lower: 1.0 for rank 1.

    Works on numbers or pandas Series alike.
    """
    return (total - rank + 1) / total
