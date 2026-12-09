"""IGV tracks of step 6 (see README.md): for one ENCODE tissue category and one strand, the median read depth in TPM
across the category's experiments, from the 25 bp bin bigWigs that compute_encode_total_rna_read_depth_for_one_experiment.py
saved for each experiment.

A category's experiments are those of all its tissue groups, embryonic and postnatal (tissue_to_tissue_category.tsv and
step 4's manifest). Experiments with a replicate that has only an unstranded signal file are left out, since they have
no per-strand bigWig; in the current manifest that is ENCSR906HEV (muscle of trunk, embryonic).

In each bin, the median is taken over all the category's experiments, a bin missing from an experiment's file counting
as 0. Bins whose median is 0 are left out of the output. Minus-strand medians are written as negative values, so that
IGV draws them below the axis. Each chromosome is read in windows of --window-size bp, so memory stays bounded however
many experiments a category has.

Output, in --output-dir:
    ENCODE_total_RNA_read_depth_TPM_median_of_experiments.{category}.{plus_strand,minus_strand}.bigWig

Usage:
    python3 combine_encode_read_depth_bigwigs_by_tissue_category.py --tissue-category DigestiveTract \\
        --strand plus_strand --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \\
        --experiment-results-dir read_depth_work/experiments --output-dir igv_tracks
"""

import argparse
from pathlib import Path

import numpy as np
import pyBigWig

from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, check_if_replicate_is_stranded, \
    get_saved_depth_bigwig_paths
from transcripts_spanning_loci_utils import ENCODE_TOTAL_RNA_SOURCE, read_manifest, read_tissue_to_tissue_category_tsv

STRANDS = ["plus_strand", "minus_strand"]


def get_tissue_category_bigwig_path(output_dir, tissue_category, strand):
    """Returns the path of a category's median bigWig for one strand."""
    return Path(output_dir) / f"ENCODE_total_RNA_read_depth_TPM_median_of_experiments.{tissue_category}.{strand}.bigWig"


def get_stranded_experiments_of_tissue_category(manifest_rows, category_by_tissue_group, tissue_category):
    """Returns the experiments, in manifest order, of the tissue groups of a category whose replicates all have
    stranded signal files."""
    rows_of_category = [r for r in manifest_rows if category_by_tissue_group[r["tissue_group"]] == tissue_category]
    unstranded_experiments = {r["experiment"] for r in rows_of_category if not check_if_replicate_is_stranded(r)}
    return [e for e in dict.fromkeys(r["experiment"] for r in rows_of_category) if e not in unstranded_experiments]


def read_bin_values(bigwig, chrom, window_start, window_end, bin_size):
    """Returns the values of the bins that start in [window_start, window_end) on chrom (window_start a multiple of
    bin_size), with 0 for bins missing from the file or on a chromosome it doesn't have."""
    bin_count = -(-(window_end - window_start) // bin_size)
    if bigwig.chroms(chrom) is None:
        return np.zeros(bin_count, dtype=np.float32)
    # Taking every bin_size-th value before nan_to_num copies it, so the full per-base window isn't kept alive by a view
    return np.nan_to_num(bigwig.values(chrom, window_start, window_end, numpy=True)[::bin_size], nan=0.0)


def write_median_bigwig(input_bigwig_paths, output_path, negate, bin_size, window_size):
    """Writes the per-bin median of the input bigWigs (bins they lack count as 0), leaving out bins whose median is 0.

    Args:
        input_bigwig_paths (list): the experiments' bigWigs, with bin_size bins starting at multiples of bin_size.
        output_path (Path): the output bigWig.
        negate (bool): whether to write the medians as negative values (for the minus strand).
        bin_size (int): the bin size.
        window_size (int): how many bp of a chromosome are read at once, a multiple of bin_size.
    """
    inputs = [pyBigWig.open(str(path)) for path in input_bigwig_paths]
    chrom_lengths = {}
    for chrom in CHROMOSOMES:
        lengths = {f.chroms(chrom) for f in inputs} - {None}
        if len(lengths) > 1:
            raise ValueError(f"The input bigWigs give {chrom} different lengths: {sorted(lengths)}")
        if lengths:
            chrom_lengths[chrom] = lengths.pop()
    output = pyBigWig.open(str(output_path), "w")
    output.addHeader(list(chrom_lengths.items()))
    for chrom, chrom_length in chrom_lengths.items():
        for window_start in range(0, chrom_length, window_size):
            window_end = min(window_start + window_size, chrom_length)
            medians = np.median(np.vstack([read_bin_values(f, chrom, window_start, window_end, bin_size)
                                           for f in inputs]), axis=0)
            nonzero_bins = np.flatnonzero(medians)
            if len(nonzero_bins):
                bin_starts = window_start + nonzero_bins * bin_size
                values = medians[nonzero_bins].astype(np.float64)
                output.addEntries([chrom] * len(nonzero_bins), bin_starts.tolist(),
                                  ends=np.minimum(bin_starts + bin_size, window_end).tolist(),
                                  values=(-values if negate else values).tolist())
    output.close()
    for f in inputs:
        f.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tissue-category", required=True, help="A category name of tissue_to_tissue_category.tsv")
    parser.add_argument("--strand", required=True, choices=STRANDS)
    parser.add_argument("--manifest-tsv", required=True, help="Step 4's manifest")
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--experiment-results-dir", required=True, help="Directory holding the experiments' bigWigs")
    parser.add_argument("--bin-size-of-saved-depth", type=int, default=25, help="Bin size of the experiments' bigWigs")
    parser.add_argument("--window-size", type=int, default=10_000_000, help="Size of the windows each chromosome is "
                        "read in; a multiple of --bin-size-of-saved-depth")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()
    if args.window_size % args.bin_size_of_saved_depth:
        parser.error("--window-size must be a multiple of --bin-size-of-saved-depth")

    _, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    category_by_tissue_group = {t["tissue"]: t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]}
    experiments = get_stranded_experiments_of_tissue_category(
        read_manifest(args.manifest_tsv), category_by_tissue_group, args.tissue_category)
    if not experiments:
        raise SystemExit(f"No experiments with stranded signal files in tissue category {args.tissue_category!r}")
    print(f"{args.tissue_category} {args.strand}: median of {len(experiments)} experiments", flush=True)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = get_tissue_category_bigwig_path(output_dir, args.tissue_category, args.strand)
    write_median_bigwig(
        [get_saved_depth_bigwig_paths(args.experiment_results_dir, e, True, args.bin_size_of_saved_depth)[args.strand]
         for e in experiments], output_path, args.strand == "minus_strand", args.bin_size_of_saved_depth,
        args.window_size)
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
