"""The rule that combine_AoU_tables.py (All of Us phase 1) and reformat_AoU_phase2_tables.py (All of Us phase 2) use to
assign the rows of an All of Us (AoU) longest pure segment (LPS) table to loci.

Both tables have one row per (TRID, LPS motif), summarizing the N_motif alleles of the TRID whose LPS has that motif. A
TRID is either one locus ("chrom-start-end-motif") or a comma-separated list of the loci inside a variation cluster.
"""

from str_analysis.utils.canonical_repeat_unit import compute_canonical_motif


def compute_same_strand_motif(motif):
    """Returns the motif's alphabetically first rotation, without considering its reverse complement."""
    return compute_canonical_motif(motif, include_reverse_complement=False)


def map_unique_values(series, function):
    """Applies a function once per distinct value of a Series (much faster than Series.apply on repetitive values)."""
    unique_values = series.unique()
    return series.map(dict(zip(unique_values, map(function, unique_values))))


def explode_trids_into_loci(df):
    """Returns the table with one row per locus of each row's TRID, with its LocusId and Motif columns added.

    Raises:
        ValueError: if a locus of a TRID isn't of the form chrom-start-end-motif.
    """
    df = df.assign(LocusId=df["TRID"].str.split(",")).explode("LocusId")
    malformed = df["LocusId"].str.count("-") != 3
    if malformed.any():
        raise ValueError(f"{malformed.sum():,d} TRID loci aren't of the form chrom-start-end-motif, e.g. "
                         f"{df.loc[malformed, 'TRID'].iloc[0]}")
    return df.assign(Motif=df["LocusId"].str.split("-").str[3])


def compute_trid_chrom_start_and_end(trid):
    """Returns the chromosome of a TRID and the start of its first locus and end of its last one.

    Args:
        trid: one locus ("1-100-120-CA") or a comma-separated list of the loci of a variation cluster, on one chromosome.

    Returns:
        tuple (chrom, start, end), with start and end as ints.
    """
    starts_and_ends = [locus_id.split("-")[1:3] for locus_id in trid.split(",")]
    return (trid.split("-", 1)[0], min(int(start) for start, _ in starts_and_ends),
            max(int(end) for _, end in starts_and_ends))


def compute_variation_cluster_span(trid):
    """Returns the span of a variation cluster TRID, from the start of its first locus to the end of its last one.

    Args:
        trid: one locus ("1-100-120-CA") or a comma-separated list of the loci of a variation cluster, on one chromosome.

    Returns:
        str like "1:100-150", or None for a TRID of one locus.
    """
    if "," not in trid:
        return None
    chrom, start, end = compute_trid_chrom_start_and_end(trid)
    return f"{chrom}:{start}-{end}"


def assign_lps_rows_to_the_loci_with_their_motif(lps_stats, called_alleles_by_trid):
    """Assigns each LPS row to the loci of its TRID with the row's motif, keeping the rows that cover most alleles.

    A row is assigned to every locus of its TRID whose motif matches the LPS motif on the same strand (rotations only),
    and dropped if none does. When several loci of a variation cluster have the motif, the table can't tell which of them
    the longest pure segment was in, so they all get the row, which then describes the motif's longest pure segment
    anywhere in the cluster. The LPS motif is read from the plus strand, so a row whose motif is only the reverse
    complement of a locus's motif describes a different, neighbouring run: at 1-6695162-6695173-T, the "A" row describes
    the 19 bp A run right before the T run. A row is then kept only if it covers more than half of its TRID's called
    alleles, since only then does it describe the cohort. Rows that split a TRID's alleles between them can't both pass.

    Args:
        lps_stats: table with the columns TRID, LPS_Motif and N_motif.
        called_alleles_by_trid: Series of the number of called alleles of each TRID.

    Returns:
        DataFrame with one row per (input row, assigned locus), in input order, with the columns LocusId (the locus the
        row is assigned to), Motif (its motif) and NumCalledAlleles (the TRID's number of called alleles) added.

    Raises:
        ValueError: if a TRID has more than one number of called alleles, a row's TRID has none, or a locus of a TRID
            isn't of the form chrom-start-end-motif.
    """
    if not called_alleles_by_trid.index.is_unique:
        raise ValueError(f"More than one number of called alleles for some TRIDs, e.g. "
                         f"{called_alleles_by_trid.index[called_alleles_by_trid.index.duplicated()][0]}")
    missing_trids = ~lps_stats["TRID"].isin(called_alleles_by_trid.index)
    if missing_trids.any():
        raise ValueError(f"{missing_trids.sum():,d} LPS rows have a TRID with no number of called alleles, e.g. "
                         f"{lps_stats.loc[missing_trids, 'TRID'].iloc[0]}")

    # One index value per input row, which the rows of its TRID's loci share after the explode
    df = explode_trids_into_loci(lps_stats.reset_index(drop=True))
    df = df[map_unique_values(df["Motif"], compute_same_strand_motif)
            == map_unique_values(df["LPS_Motif"], compute_same_strand_motif)]
    num_rows_matching_more_than_one_locus = df.index[df.index.duplicated()].nunique()
    print(f"Of {len(lps_stats):,d} LPS rows, {df.index.nunique():,d} match a locus of their TRID with the same motif on "
          f"the same strand ({num_rows_matching_more_than_one_locus:,d} of them more than one locus, which all get the "
          f"row), and {len(lps_stats) - df.index.nunique():,d} match none")

    df = df.assign(NumCalledAlleles=df["TRID"].map(called_alleles_by_trid))
    num_rows = len(df)
    df = df[df["N_motif"] * 2 > df["NumCalledAlleles"]]
    print(f"Kept {len(df):,d} out of {num_rows:,d} ({100 * len(df) / max(num_rows, 1):.1f}%) rows that cover more than "
          f"half of their TRID's called alleles")
    return df.reset_index(drop=True)
