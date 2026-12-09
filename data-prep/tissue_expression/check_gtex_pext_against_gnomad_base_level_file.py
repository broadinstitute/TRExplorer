"""Step 2 of the tissue expression pipeline (see README.md): checks our pext, computed from step 1's per-tissue transcript
medians, against gnomAD's published per-base pext file, at the coding bases inside catalog loci. This validates the
tissue assignment of GTEx samples and the TPM parsing before the long step 3 run.

pext at a base, for one gene and tissue, is computed as gnomAD does: the summed median TPM of the gene's protein-coding
transcripts whose coding sequence contains the base, divided by the summed median TPM of all the gene's transcripts.
It is undefined where that total is 0.

A pair (base and gene, tissue) where we have no value (the gene's total is 0) agrees when gnomAD's file has its mark for
a gene that is not expressed (printed first), and is then left out of the fractions below; a pair where only one side
has a number counts as a failure. The script exits with an error unless at least --min-fraction-within-max-difference
of the compared values are within --max-absolute-difference, both over all of them and over the ones where gnomAD's
pext is strictly between 0 and 1 (exons that only some transcripts use).

Usage:
    python3 check_gtex_pext_against_gnomad_base_level_file.py \
        --median-transcript-tpm-tsv GTExV10_median_transcript_TPM_by_tissue.tsv.gz \
        --gencode-gtf downloads/gencode.v39.annotation.gtf.gz \
        --gnomad-pext-tsv downloads/gnomad.pext.gtex_v10.base_level.tsv.gz \
        --catalog-bed TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz \
        [--gene-ids ENSG00000130203,ENSG00000102468,ENSG00000187642,ENSG00000215788,ENSG00000186891]
"""

import argparse
import collections
import gzip
import sys

import numpy as np
import pandas as pd

from transcripts_spanning_loci_utils import compute_expression_proportion, find_intervals_overlapping_each_locus, \
    parse_gencode_gtf_transcripts

GNOMAD_ROWS_PER_CHUNK = 500_000

# The 5 genes gnomAD's own pipeline tests on (gnomad_qc/analyses/compute_pext.py): APOE, HTR2A, PERM1, TNFRSF25, TNFRSF18
GNOMAD_TEST_GENE_IDS = ["ENSG00000130203", "ENSG00000102468", "ENSG00000187642", "ENSG00000215788", "ENSG00000186891"]


def remove_version(ensembl_id):
    """Returns an Ensembl id without its version, for example ENSG00000130203.10 -> ENSG00000130203."""
    return ensembl_id.split(".", 1)[0]


def read_median_transcript_tpm(median_transcript_tpm_tsv):
    """Reads step 1's output. Returns (tissues, {transcript id: numpy array of medians}, {gene id without version:
    numpy array of the summed medians of all its transcripts}). Transcripts of the Y chromosome's pseudoautosomal
    regions (ids ending in _PAR_Y) are left out, since without versions their gene ids equal those of the X copies."""
    medians = pd.read_csv(median_transcript_tpm_tsv, sep="\t")
    medians = medians[~medians["transcript_id"].str.endswith("_PAR_Y")]
    tissues = list(medians.columns[2:])
    values = medians[tissues].to_numpy(dtype=np.float64)
    median_by_transcript_id = dict(zip(medians["transcript_id"], values))
    gene_totals = pd.DataFrame(values, columns=tissues).groupby(
        medians["gene_id"].map(remove_version).to_numpy()).sum()
    return tissues, median_by_transcript_id, {g: row for g, row in zip(gene_totals.index, gene_totals.to_numpy())}


def read_merged_catalog_intervals(catalog_bed_path):
    """Returns {chrom: (starts, ends)} of the catalog loci merged into non-overlapping 0-based half-open intervals."""
    intervals = collections.defaultdict(list)
    with gzip.open(catalog_bed_path, "rt") as f:
        for line in f:
            chrom, start, end = line.split("\t", 3)[:3]
            intervals[chrom].append((int(start), int(end)))
    merged = {}
    for chrom, chrom_intervals in intervals.items():
        starts, ends = [], []
        for start, end in sorted(chrom_intervals):
            if starts and start <= ends[-1]:
                ends[-1] = max(ends[-1], end)
            else:
                starts.append(start)
                ends.append(end)
        merged[chrom] = (np.array(starts, dtype=np.int64), np.array(ends, dtype=np.int64))
    return merged


def is_inside_intervals(positions_0based, starts, ends):
    """Returns a boolean array: whether each 0-based position is inside one of the sorted, non-overlapping intervals."""
    index = np.searchsorted(starts, positions_0based, side="right") - 1
    return (index >= 0) & (positions_0based < ends[np.maximum(index, 0)])


def compute_pext_at_bases(positions_0based, coding_transcripts, median_by_transcript_id, gene_total):
    """Returns a (bases, tissues) array of a gene's pext at each base, gnomAD's way.

    Args:
        positions_0based (list of int): the bases.
        coding_transcripts (list of dict): the gene's protein-coding transcripts, from parse_gencode_gtf_transcripts.
        median_by_transcript_id (dict): transcript id -> per-tissue medians; a transcript missing here counts as 0.
        gene_total (numpy.ndarray): the summed medians of all the gene's transcripts, per tissue.

    Returns:
        numpy.ndarray: nan where the gene's total is 0.
    """
    intervals = [(start, end, i) for i, t in enumerate(coding_transcripts) for start, end in t["coding_sequence_intervals"]]
    transcripts_at_bases = find_intervals_overlapping_each_locus(
        positions_0based, [p + 1 for p in positions_0based], [s for s, _, _ in intervals], [e for _, e, _ in intervals],
        [i for _, _, i in intervals])
    zeros = np.zeros(len(gene_total))
    numerators = np.array([
        sum((median_by_transcript_id.get(coding_transcripts[i]["transcript_id"], zeros) for i in transcript_indices),
            zeros)
        for transcript_indices in transcripts_at_bases]).reshape(len(positions_0based), len(gene_total))
    return compute_expression_proportion(numerators, gene_total[np.newaxis, :])


def compare_pext_values(ours, gnomad, not_expressed_mark_is_zero, max_absolute_difference):
    """Compares our pext with gnomAD's, element by element.

    Args:
        ours (numpy.ndarray): our values, nan where the gene's total is 0.
        gnomad (numpy.ndarray): gnomAD's values (nan where its file has NaN).
        not_expressed_mark_is_zero (bool): whether gnomAD's file writes 0 (rather than NaN) for a tissue in which the
            gene is not expressed.
        max_absolute_difference (float): the tolerance.

    Returns:
        dict: boolean arrays compared (pairs that count toward the fractions), within (compared pairs within the
            tolerance) and differences (abs difference, nan where not both have a number).
    """
    ours_missing = np.isnan(ours)
    gnomad_missing = np.isnan(gnomad)
    gnomad_has_not_expressed_mark = (gnomad == 0) if not_expressed_mark_is_zero else gnomad_missing
    agree_on_not_expressed = ours_missing & gnomad_has_not_expressed_mark
    compared = ~agree_on_not_expressed
    differences = np.abs(ours - gnomad)
    within = compared & ~ours_missing & ~gnomad_missing & (differences <= max_absolute_difference)
    return {"compared": compared, "within": within, "differences": differences}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--median-transcript-tpm-tsv", required=True, help="Step 1's output")
    parser.add_argument("--gencode-gtf", required=True, help="GENCODE v39 GTF (GTEx v10's gene model)")
    parser.add_argument("--gnomad-pext-tsv", required=True, help="gnomAD's gnomad.pext.gtex_v10.base_level.tsv.gz")
    parser.add_argument("--catalog-bed", required=True, help="The catalog BED; only bases inside its loci are compared")
    parser.add_argument("--gene-ids", help="Comma-separated gene ids (without version) to limit the check to, or "
                                           "'gnomad-test-genes' for the 5 genes gnomAD tests on")
    parser.add_argument("--max-absolute-difference", type=float, default=0.01)
    parser.add_argument("--min-fraction-within-max-difference", type=float, default=0.99)
    args = parser.parse_args()

    gene_ids_to_check = None
    if args.gene_ids:
        gene_ids_to_check = set(GNOMAD_TEST_GENE_IDS if args.gene_ids == "gnomad-test-genes" else args.gene_ids.split(","))

    tissues, median_by_transcript_id, gene_total_by_gene_id = read_median_transcript_tpm(args.median_transcript_tpm_tsv)
    coding_transcripts_by_gene_id = collections.defaultdict(list)
    for t in parse_gencode_gtf_transcripts(args.gencode_gtf):
        if t["transcript_type"] == "protein_coding" and t["coding_sequence_intervals"] and not t["transcript_id"].endswith("_PAR_Y"):
            coding_transcripts_by_gene_id[remove_version(t["gene_id"])].append(t)
    catalog_intervals = read_merged_catalog_intervals(args.catalog_bed)

    # Collect gnomAD's rows at bases inside catalog loci, grouped by gene
    gnomad_rows = []
    reader = pd.read_csv(args.gnomad_pext_tsv, sep="\t", chunksize=GNOMAD_ROWS_PER_CHUNK, na_values=["NaN"])
    for chunk_number, chunk in enumerate(reader):
        if list(chunk.columns[4:]) != tissues:
            sys.exit(f"gnomAD's tissues {list(chunk.columns[4:])} differ from step 1's {tissues}")
        if gene_ids_to_check is not None:
            chunk = chunk[chunk["gene_id"].isin(gene_ids_to_check)]
        chrom_and_position = chunk["locus"].str.split(":", expand=True)
        if chunk.empty:
            continue
        positions_0based = chrom_and_position[1].astype(np.int64).to_numpy() - 1
        keep = np.zeros(len(chunk), dtype=bool)
        for chrom in chrom_and_position[0].unique():
            on_chrom = (chrom_and_position[0] == chrom).to_numpy()
            if chrom in catalog_intervals:
                keep[on_chrom] = is_inside_intervals(positions_0based[on_chrom], *catalog_intervals[chrom])
        kept = chunk[keep].assign(position_0based=positions_0based[keep])
        gnomad_rows.append(kept)
        print(f"Read {(chunk_number + 1) * GNOMAD_ROWS_PER_CHUNK:,} gnomAD rows; kept {len(kept):,} from this chunk")
    gnomad_rows = pd.concat(gnomad_rows, ignore_index=True)
    print(f"{len(gnomad_rows):,} gnomAD rows (base and gene) are inside catalog loci, in "
          f"{gnomad_rows['gene_id'].nunique():,} genes")

    # Our pext at the same bases
    ours = np.full((len(gnomad_rows), len(tissues)), np.nan)
    genes_without_values = set()
    for gene_id, row_indices in gnomad_rows.groupby("gene_id").indices.items():
        if gene_id not in gene_total_by_gene_id or gene_id not in coding_transcripts_by_gene_id:
            genes_without_values.add(gene_id)
            continue
        ours[row_indices] = compute_pext_at_bases(
            gnomad_rows["position_0based"].to_numpy()[row_indices].tolist(), coding_transcripts_by_gene_id[gene_id],
            median_by_transcript_id, gene_total_by_gene_id[gene_id])
    if genes_without_values:
        print(f"{len(genes_without_values)} genes in gnomAD's file have no transcripts in step 1's file or no "
              f"protein-coding transcripts in the GTF, eg. {sorted(genes_without_values)[:5]}")
    gnomad = gnomad_rows[tissues].to_numpy(dtype=np.float64)

    # How does gnomAD's file mark a tissue where the gene is not expressed?
    ours_missing = np.isnan(ours)
    gnomad_values_where_gene_not_expressed = gnomad[ours_missing]
    n_nan = int(np.isnan(gnomad_values_where_gene_not_expressed).sum())
    n_zero = int((gnomad_values_where_gene_not_expressed == 0).sum())
    print(f"Where the gene's summed median TPM is 0 in our data ({ours_missing.sum():,} pairs), gnomAD's file has "
          f"NaN {n_nan:,} times, 0 {n_zero:,} times and another value "
          f"{len(gnomad_values_where_gene_not_expressed) - n_nan - n_zero:,} times")
    not_expressed_mark_is_zero = n_zero >= n_nan
    print(f"Taking gnomAD's mark for a gene that is not expressed to be {'0' if not_expressed_mark_is_zero else 'NaN'}")

    result = compare_pext_values(ours, gnomad, not_expressed_mark_is_zero, args.max_absolute_difference)
    partially_used = (gnomad > 0) & (gnomad < 1)
    failed = False
    for label, subset in [("all compared values", result["compared"]),
                          ("values where gnomAD's pext is strictly between 0 and 1",
                           result["compared"] & partially_used)]:
        n = int(subset.sum())
        fraction = result["within"][subset].sum() / n if n else float("nan")
        print(f"{label}: {result['within'][subset].sum():,} of {n:,} ({fraction:.4%}) within "
              f"{args.max_absolute_difference}")
        if not n or fraction < args.min_fraction_within_max_difference:
            failed = True

    differences = result["differences"][result["compared"] & ~np.isnan(result["differences"])]
    if len(differences):
        print(f"Difference: median {np.median(differences):.5f}, largest {differences.max():.5f}")
    failures_by_gene = pd.Series((result["compared"] & ~result["within"]).sum(axis=1)).groupby(
        gnomad_rows["gene_id"].to_numpy()).sum().sort_values(ascending=False)
    print("Genes with the most values outside the tolerance:")
    symbols = gnomad_rows.drop_duplicates("gene_id").set_index("gene_id")["gene_symbol"]
    for gene_id, n_failures in failures_by_gene.head(15).items():
        if n_failures:
            print(f"  {gene_id} {symbols.get(gene_id, '')}: {n_failures:,}")

    if failed:
        sys.exit(f"FAILED: fewer than {args.min_fraction_within_max_difference:.0%} of values are within "
                 f"{args.max_absolute_difference} of gnomAD's")
    print("PASSED")


if __name__ == "__main__":
    main()
