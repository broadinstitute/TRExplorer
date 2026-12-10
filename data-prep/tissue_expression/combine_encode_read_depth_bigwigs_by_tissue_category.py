"""IGV tracks of step 4 (see README.md): for one ENCODE tissue category and one strand, the per-base median read depth
in TPM across the category's experiments, from ENCODE's original per-base strand signal bigWigs.

A category's experiments are those of all its tissue groups, embryonic and postnatal (tissue_to_tissue_category.tsv and
step 2's manifest). Experiments with a replicate that has only an unstranded signal file are left out, since they have
no strand signal; in the current manifest that is ENCSR906HEV (muscle of trunk, embryonic).

Each replicate's strand signal bigWig is downloaded from the manifest's address and checked against its md5. Its values
(the size of the value, since minus-strand files hold negative values; 0 where the file has none) are multiplied by the
replicate's multiplier from its experiment's replicate_multipliers.json, written by
compute_encode_total_rna_read_depth_for_one_experiment.py, so the values match the locus page's read depth plot. An
experiment's value at a base is the mean of its replicates', and the track's value is the median across the category's
experiments. Each chromosome is read in windows of --window-size bp, so memory stays bounded however many experiments a
category has.

The output bigWig has one entry per run of adjacent bases with the same median, leaving out runs of 0. Minus-strand
medians are written as negative values, so that IGV draws them below the axis.

Output, in --output-dir:
    ENCODE_total_RNA_read_depth_TPM_median_of_experiments.{category}.{plus_strand,minus_strand}.bigWig

Usage:
    python3 combine_encode_read_depth_bigwigs_by_tissue_category.py --tissue-category Kidney --strand plus_strand \\
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \\
        --replicate-multipliers-dir read_depth_work/replicate_multipliers --output-dir igv_tracks
"""

import argparse
import json
from pathlib import Path

import numpy as np
import pyBigWig

from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, check_if_replicate_is_stranded, \
    get_chromosome_length, get_replicate_multipliers_json_path, read_depth_of_each_signal_file
from transcripts_spanning_loci_utils import ENCODE_TOTAL_RNA_SOURCE, download_and_check_md5, read_manifest, \
    read_tissue_to_tissue_category_tsv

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


def compute_experiment_depth_tpm(replicates, chrom, window_start, window_end):
    """Returns an experiment's read depth in TPM at each base of [window_start, window_end) on chrom, as float32: the
    mean over its replicates of signal size times multiplier, a base a replicate's file doesn't cover (or a chromosome it
    lacks) counting as 0.

    Args:
        replicates (list): (opened strand signal bigWig, multiplier) of each replicate.
    """
    total = np.zeros(window_end - window_start)
    for bigwig, multiplier in replicates:
        if bigwig.chroms(chrom) is not None:
            [depth] = read_depth_of_each_signal_file([bigwig], chrom, window_start, window_end)
            total += multiplier * depth
    return (total / len(replicates)).astype(np.float32)


def find_runs_of_equal_nonzero_values(values):
    """Returns (starts, ends, values) of the runs of equal adjacent values, leaving out runs of 0. Starts and ends are
    indices into values (ends exclusive)."""
    run_starts = np.concatenate([[0], np.flatnonzero(values[1:] != values[:-1]) + 1])
    run_ends = np.append(run_starts[1:], len(values))
    nonzero_runs = values[run_starts] != 0
    return run_starts[nonzero_runs], run_ends[nonzero_runs], values[run_starts[nonzero_runs]]


def write_median_bigwig(replicates_of_each_experiment, output_path, negate, window_size):
    """Writes the per-base median across experiments of their read depth in TPM, as runs of equal values, leaving out
    runs of 0.

    Args:
        replicates_of_each_experiment (list): for each experiment, (opened strand signal bigWig, multiplier) of each of
            its replicates.
        output_path (Path): the output bigWig.
        negate (bool): whether to write the medians as negative values (for the minus strand).
        window_size (int): how many bp of a chromosome are read at once.
    """
    signal_files = [f for replicates in replicates_of_each_experiment for f, _ in replicates]
    chrom_lengths = {chrom: length for chrom in CHROMOSOMES
                     if (length := get_chromosome_length(signal_files, chrom)) is not None}
    output = pyBigWig.open(str(output_path), "w")
    output.addHeader(list(chrom_lengths.items()))
    for chrom, chrom_length in chrom_lengths.items():
        for window_start in range(0, chrom_length, window_size):
            window_end = min(window_start + window_size, chrom_length)
            medians = np.median(np.vstack([compute_experiment_depth_tpm(replicates, chrom, window_start, window_end)
                                           for replicates in replicates_of_each_experiment]), axis=0)
            run_starts, run_ends, run_values = find_runs_of_equal_nonzero_values(medians)
            if len(run_starts):
                run_values = run_values.astype(np.float64)
                output.addEntries([chrom] * len(run_starts), (window_start + run_starts).tolist(),
                                  ends=(window_start + run_ends).tolist(),
                                  values=(-run_values if negate else run_values).tolist())
        print(f"{chrom} done", flush=True)
    output.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tissue-category", required=True, help="A category name of tissue_to_tissue_category.tsv")
    parser.add_argument("--strand", required=True, choices=STRANDS)
    parser.add_argument("--manifest-tsv", required=True, help="Step 2's manifest")
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--replicate-multipliers-dir", required=True, help="Directory holding the experiments' "
                        "replicate_multipliers.json files")
    parser.add_argument("--window-size", type=int, default=1_000_000, help="Size of the windows each chromosome is "
                        "read in")
    parser.add_argument("--download-dir", default="encode_downloads", help="Where the signal files are downloaded")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()

    _, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    category_by_tissue_group = {t["tissue"]: t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]}
    manifest_rows = read_manifest(args.manifest_tsv)
    experiments = get_stranded_experiments_of_tissue_category(manifest_rows, category_by_tissue_group,
                                                              args.tissue_category)
    if not experiments:
        raise SystemExit(f"No experiments with stranded signal files in tissue category {args.tissue_category!r}")
    file_kind = f"{args.strand}_signal"
    download_dir = Path(args.download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)
    replicates_of_each_experiment = []
    for experiment in experiments:
        multiplier_by_replicate = {r["replicate"]: r["multiplier"] for r in json.loads(
            get_replicate_multipliers_json_path(args.replicate_multipliers_dir, experiment).read_text())["replicates"]}
        replicates = []
        for r in manifest_rows:
            if r["experiment"] != experiment:
                continue
            path = download_dir / f"{r[f'{file_kind}_accession']}.bigWig"
            if not path.exists():
                download_and_check_md5(r[f"{file_kind}_url"], r[f"{file_kind}_md5"], path)
            replicates.append((pyBigWig.open(str(path)), multiplier_by_replicate[r["replicate"]]))
        replicates_of_each_experiment.append(replicates)
    print(f"{args.tissue_category} {args.strand}: median of {len(experiments)} experiments "
          f"({sum(len(r) for r in replicates_of_each_experiment)} replicates)", flush=True)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    output_path = get_tissue_category_bigwig_path(output_dir, args.tissue_category, args.strand)
    write_median_bigwig(replicates_of_each_experiment, output_path, args.strand == "minus_strand", args.window_size)
    for replicates in replicates_of_each_experiment:
        for bigwig, _ in replicates:
            bigwig.close()
    print(f"Wrote {output_path}")


if __name__ == "__main__":
    main()
