"""Step 6 of the tissue expression pipeline (see README.md): the read depth next to every catalog locus in one ENCODE
total RNA-seq experiment, in TPM. Run by run_encode_total_rna_read_depth_on_modal.py, one call per experiment.

Each replicate's signal files (plus and minus strand bigWigs, or one unstranded bigWig) and TPM table are downloaded from
the addresses in step 4's manifest and checked against their md5.

Depth at a base is the plus-strand value plus the size of the minus-strand value (minus-strand files hold negative
values); a base the file doesn't cover counts as 0. A locus's depth is the mean depth over the --flank-size bp on each
side of the locus (clipped at the chromosome ends), then the larger of the two sides; bases inside the locus are not
used. For a locus that overlaps no GENCODE v50 exon, the exon bases are removed from its sides first; a locus that
overlaps an exon, even partly, keeps its sides whole. A side with no bases left is ignored, and a locus with none on
either side, or on a chromosome missing from the signal files, gets no value. Strands are added before the larger side
is taken; each strand's own value is computed the same way from that strand alone.

Each replicate's depth is converted to TPM by multiplying it by that replicate's multiplier. The signal files are in
reads per million uniquely mapped reads, so a depth d is d * U / 1e6 reads covering a base, and a transcript whose
bases are covered that deeply has that times 1e6 / (L * S) TPM, where U is the replicate's number of uniquely mapped
reads, L its mate read length (both from step 4's manifest) and S the sum over the transcripts of the replicate's own
RSEM table of expected_count / effective_length (rows with an effective length above 0). The multiplier is therefore
U / (L * S).

As a check, over the protein-coding genes with exactly one transcript in GENCODE v29 (ENCODE's gene model) and at least
1,000 exonic bases, whose transcript has a TPM of at least 1 in the replicate's table and a mean summed depth above 0
over its exons, the median of TPM / mean exon depth is the fitted multiplier. A replicate is flagged when fewer than
200 genes are used, or when the fitted multiplier divided by the formula multiplier is outside 0.7 to 1.4. The
experiment's value is the mean of its replicates' TPM values, ignoring a replicate with no value. A replicate with only
an unstranded signal file uses it as the summed depth and has no per-strand values.

Memory stays bounded: each chromosome is read in windows of --window-size bp (plus the flanks of the loci that start in
the window), never a whole chromosome at once.

Outputs, in --output-dir:
  {experiment}.{chrom}.read_depth_TPM.tsv.gz for every chromosome in CHROMOSOMES: LocusId and the plus strand, minus
      strand and summed read depth in TPM of every catalog locus on the chromosome, in catalog order (rounded to 4
      significant digits, with at most 4 decimal places; empty where there is no value).
  {experiment}.replicate_multipliers.json: for each replicate, the multiplier and the numbers behind it, then the
      check: the fitted multiplier and its ratio to the formula multiplier, the number of genes used, the fraction of
      those genes whose exon depth converted with the formula multiplier is within 2-fold of their TPM in the table, the
      median over those genes with introns of intron depth / exon depth, and the two flags.
  {experiment}.{plus_strand,minus_strand}.read_depth_TPM_in_{bin size}bp_bins.bigWig (or one .unstranded. file when a
      replicate has only an unstranded signal file): the replicate-averaged read depth in TPM along the genome, in
      --bin-size-of-saved-depth bp bins, for later IGV tracks. Bins with no depth are left out.

Usage:
    python3 compute_encode_total_rna_read_depth_for_one_experiment.py --experiment ENCSR000AEU \\
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \\
        --gencode-v29-gtf downloads/gencode.v29.annotation.gtf.gz \\
        --gencode-v50-gtf ../splicing_prediction/gencode.v50.annotation.gtf.gz \\
        --catalog-bed TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz --output-dir read_depth
"""

import argparse
import collections
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyBigWig

from transcripts_spanning_loci_utils import download_and_check_md5, format_number_for_tsv, \
    parse_gencode_gtf_transcripts, read_catalog_loci_by_chromosome, read_manifest, round_to_4_significant_digits

CHROMOSOMES = [f"chr{c}" for c in list(range(1, 23)) + ["X", "Y", "M"]]

# The check of the formula multiplier against the replicate's TPM table
MIN_EXONIC_BASES_OF_GENES_USED_FOR_MULTIPLIER_CHECK = 1000
MIN_TPM_OF_GENES_USED_FOR_MULTIPLIER_CHECK = 1
MIN_GENES_USED_FOR_MULTIPLIER_CHECK = 200
FITTED_TO_FORMULA_MULTIPLIER_RATIO_RANGE = (0.7, 1.4)

READ_DEPTH_TSV_COLUMNS = ["LocusId", "plus_strand_read_depth_TPM", "minus_strand_read_depth_TPM",
                          "summed_read_depth_TPM"]


def get_read_depth_tsv_path(output_dir, experiment, chrom):
    """Returns the path of an experiment's per-chromosome locus table."""
    return Path(output_dir) / f"{experiment}.{chrom}.read_depth_TPM.tsv.gz"


def get_replicate_multipliers_json_path(output_dir, experiment):
    """Returns the path of an experiment's per-replicate multiplier summary."""
    return Path(output_dir) / f"{experiment}.replicate_multipliers.json"


def get_saved_depth_bigwig_paths(output_dir, experiment, every_replicate_is_stranded, bin_size):
    """Returns {strand name: path} of an experiment's binned depth bigWigs: plus_strand and minus_strand when every
    replicate has stranded signal files, else one unstranded file of the summed depth."""
    strands = ["plus_strand", "minus_strand"] if every_replicate_is_stranded else ["unstranded"]
    return {strand: Path(output_dir) / f"{experiment}.{strand}.read_depth_TPM_in_{bin_size}bp_bins.bigWig"
            for strand in strands}


def check_if_replicate_is_stranded(manifest_row):
    """Returns True when the replicate has plus and minus strand signal files."""
    return manifest_row["has_only_unstranded_signal"] != "yes"


def read_merged_exon_intervals_by_chromosome(gtf_path):
    """Returns chrom -> (starts, ends) numpy arrays of the 0-based half-open intervals covered by any exon of a GENCODE
    GTF, merged so that they are sorted and don't overlap or touch."""
    intervals_by_chrom = collections.defaultdict(list)
    with gzip.open(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 5)
            if fields[2] == "exon":
                intervals_by_chrom[fields[0]].append((int(fields[3]) - 1, int(fields[4])))

    merged_by_chrom = {}
    for chrom, intervals in intervals_by_chrom.items():
        merged = []
        for start, end in sorted(intervals):
            if merged and start <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], end)
            else:
                merged.append([start, end])
        merged_by_chrom[chrom] = (np.array([s for s, _ in merged], dtype=np.int64),
                                  np.array([e for _, e in merged], dtype=np.int64))
    return merged_by_chrom


def compute_exon_mask(exon_starts, exon_ends, range_start, range_end):
    """Returns a boolean array over [range_start, range_end) that is True at bases inside the merged exon intervals."""
    first = np.searchsorted(exon_ends, range_start, side="right")
    last = np.searchsorted(exon_starts, range_end, side="left")
    change = np.zeros(range_end - range_start + 1, dtype=np.int64)
    np.add.at(change, np.clip(exon_starts[first:last], range_start, range_end) - range_start, 1)
    np.add.at(change, np.clip(exon_ends[first:last], range_start, range_end) - range_start, -1)
    return np.cumsum(change[:-1]) > 0


def read_depth_of_each_signal_file(signal_files, chrom, start, end):
    """Returns, for each opened bigWig, the size of its value at each base of [start, end) on chrom, with 0 where the
    file has no value. Taking the size turns minus-strand values into positive depths. pyBigWig returns float32, which
    is converted to float64 so that prefix sums over a window stay exact enough."""
    return [np.abs(np.nan_to_num(f.values(chrom, start, end, numpy=True).astype(np.float64), nan=0.0))
            for f in signal_files]


def compute_mean_depth_of_larger_side(depth, depth_start, exon_mask, locus_starts, locus_ends, chrom_length,
                                      flank_size):
    """Computes each locus's depth: the larger of the mean depths over the flank_size bp on its two sides.

    Sides are clipped at the chromosome ends. For a locus that overlaps no exon base, the exon bases are removed from
    its sides; a locus that overlaps an exon keeps its sides whole. A side with no bases is ignored.

    Args:
        depth (numpy array): the depth at each base of [depth_start, depth_start + len(depth)), which must contain
            every locus and its sides (after clipping).
        depth_start (int): the 0-based position of depth[0].
        exon_mask (numpy array of bool): True at the exon bases of the same range.
        locus_starts (numpy array of int): 0-based locus starts.
        locus_ends (numpy array of int): locus ends.
        chrom_length (int): the chromosome's length.
        flank_size (int): the size of each side.

    Returns:
        numpy array: each locus's depth, or nan when neither side has a base.
    """
    kept = ~exon_mask
    depth_prefix_sums = np.concatenate([[0], np.cumsum(depth)])
    kept_depth_prefix_sums = np.concatenate([[0], np.cumsum(np.where(kept, depth, 0))])
    kept_base_prefix_counts = np.concatenate([[0], np.cumsum(kept)])

    def to_index(positions):
        return np.clip(positions, 0, chrom_length) - depth_start

    locus_start_indices, locus_end_indices = to_index(locus_starts), to_index(locus_ends)
    overlaps_exon = (locus_end_indices - locus_start_indices) > (
        kept_base_prefix_counts[locus_end_indices] - kept_base_prefix_counts[locus_start_indices])
    mean_depth_of_each_side = []
    for side_starts, side_ends in [(to_index(locus_starts - flank_size), locus_start_indices),
                                   (locus_end_indices, to_index(locus_ends + flank_size))]:
        sums = np.where(overlaps_exon, depth_prefix_sums[side_ends] - depth_prefix_sums[side_starts],
                        kept_depth_prefix_sums[side_ends] - kept_depth_prefix_sums[side_starts])
        counts = np.where(overlaps_exon, side_ends - side_starts,
                          kept_base_prefix_counts[side_ends] - kept_base_prefix_counts[side_starts])
        mean_depth_of_each_side.append(np.where(counts > 0, sums / np.maximum(counts, 1), np.nan))
    return np.fmax(*mean_depth_of_each_side)


def compute_bin_means(depth, bin_size):
    """Returns the mean of depth over consecutive bin_size bins, the last of which can be shorter."""
    bin_starts = np.arange(0, len(depth), bin_size)
    return np.add.reduceat(depth, bin_starts) / np.diff(np.append(bin_starts, len(depth)))


def average_ignoring_missing(arrays):
    """Returns the element-wise mean of equal-length arrays, ignoring nan values (nan where every array has nan)."""
    stacked = np.vstack(arrays)
    counts = np.sum(~np.isnan(stacked), axis=0)
    return np.where(counts > 0, np.nansum(stacked, axis=0) / np.maximum(counts, 1), np.nan)


def select_genes_for_multiplier_check(transcripts):
    """Returns the transcripts of the genes that the multiplier is checked on: genes with exactly one transcript, which
    is protein coding and has at least MIN_EXONIC_BASES_OF_GENES_USED_FOR_MULTIPLIER_CHECK exonic bases.

    Args:
        transcripts (list): from parse_gencode_gtf_transcripts.
    """
    transcript_count_by_gene = collections.Counter(t["gene_id"] for t in transcripts)
    return [t for t in transcripts if transcript_count_by_gene[t["gene_id"]] == 1
            and t["transcript_type"] == "protein_coding"
            and sum(end - start for start, end in t["exons"]) >= MIN_EXONIC_BASES_OF_GENES_USED_FOR_MULTIPLIER_CHECK]


def compute_exon_and_intron_mean_depth_of_genes(signal_files, genes):
    """Returns (mean summed depth over each gene's exons, mean summed depth over its introns), as numpy arrays. Both are
    nan for a gene on a chromosome missing from the files, and the intron value is nan for a gene without introns.

    Args:
        signal_files (list): the opened bigWigs of one replicate (plus and minus, or unstranded).
        genes (list): transcripts from select_genes_for_multiplier_check.
    """
    exon_mean_depths = np.full(len(genes), np.nan)
    intron_mean_depths = np.full(len(genes), np.nan)
    for i, gene in enumerate(genes):
        if any(f.chroms(gene["chrom"]) is None for f in signal_files):
            continue
        depth = np.sum(read_depth_of_each_signal_file(signal_files, gene["chrom"], gene["start_0based"], gene["end"]),
                       axis=0)
        exon_mask = np.zeros(len(depth), dtype=bool)
        for start, end in gene["exons"]:
            exon_mask[start - gene["start_0based"]:end - gene["start_0based"]] = True
        exon_mean_depths[i] = depth[exon_mask].mean()
        if not exon_mask.all():
            intron_mean_depths[i] = depth[~exon_mask].mean()
    return exon_mean_depths, intron_mean_depths


def compute_read_depth_to_tpm_multiplier(uniquely_mapped_reads, mate_read_length,
                                         sum_of_expected_count_per_effective_length):
    """Returns the multiplier that turns a replicate's signal (reads per million uniquely mapped reads) into TPM:
    uniquely_mapped_reads / (mate_read_length * sum_of_expected_count_per_effective_length). See the module docstring.
    """
    return uniquely_mapped_reads / (mate_read_length * sum_of_expected_count_per_effective_length)


def check_multiplier_against_tpm_table(multiplier, tpm_values, exon_mean_depths, intron_mean_depths):
    """Checks a replicate's formula multiplier against its TPM table, on the genes of select_genes_for_multiplier_check.

    Args:
        multiplier (float): the formula multiplier.
        tpm_values (sequence of float): each gene's transcript TPM.
        exon_mean_depths (sequence of float): each gene's mean summed depth over its exons (nan when unknown).
        intron_mean_depths (sequence of float): each gene's mean summed depth over its introns (nan when it has none).

    Returns:
        dict: over the genes with a TPM of at least MIN_TPM_OF_GENES_USED_FOR_MULTIPLIER_CHECK and an exon depth above 0:
            fitted_multiplier (the median of TPM / exon depth), fitted_to_formula_multiplier_ratio, genes_used,
            fraction_of_genes_within_2_fold (of genes whose multiplier times exon depth is within 2-fold of their TPM),
            median_intron_to_exon_depth_ratio and genes_with_introns (over the genes used that have introns), each None
            when there are no such genes; then flagged_for_too_few_genes and flagged_for_fitted_to_formula_ratio (the
            ratio is outside FITTED_TO_FORMULA_MULTIPLIER_RATIO_RANGE, or unknown).
    """
    tpm_values = np.asarray(tpm_values, dtype=float)
    exon_mean_depths = np.asarray(exon_mean_depths, dtype=float)
    intron_mean_depths = np.asarray(intron_mean_depths, dtype=float)
    used = (tpm_values >= MIN_TPM_OF_GENES_USED_FOR_MULTIPLIER_CHECK) & (exon_mean_depths > 0)
    genes_used = int(used.sum())
    result = {"fitted_multiplier": None, "fitted_to_formula_multiplier_ratio": None, "genes_used": genes_used,
              "fraction_of_genes_within_2_fold": None, "median_intron_to_exon_depth_ratio": None,
              "genes_with_introns": 0, "flagged_for_too_few_genes": genes_used < MIN_GENES_USED_FOR_MULTIPLIER_CHECK,
              "flagged_for_fitted_to_formula_ratio": True}
    if genes_used == 0:
        return result
    fitted_multiplier = float(np.median(tpm_values[used] / exon_mean_depths[used]))
    ratio = fitted_multiplier / multiplier
    result["fitted_multiplier"] = fitted_multiplier
    result["fitted_to_formula_multiplier_ratio"] = ratio
    lowest_ratio, highest_ratio = FITTED_TO_FORMULA_MULTIPLIER_RATIO_RANGE
    result["flagged_for_fitted_to_formula_ratio"] = not lowest_ratio <= ratio <= highest_ratio
    result["fraction_of_genes_within_2_fold"] = float(np.mean(
        np.abs(np.log2(multiplier * exon_mean_depths[used] / tpm_values[used])) <= 1))
    intron_to_exon_ratios = intron_mean_depths[used] / exon_mean_depths[used]
    intron_to_exon_ratios = intron_to_exon_ratios[~np.isnan(intron_to_exon_ratios)]
    result["genes_with_introns"] = len(intron_to_exon_ratios)
    if len(intron_to_exon_ratios):
        result["median_intron_to_exon_depth_ratio"] = float(np.median(intron_to_exon_ratios))
    return result


def read_rsem_transcript_table(rsem_table_path):
    """Reads an RSEM transcript quantification table.

    Returns:
        tuple: (transcript id -> TPM, the sum of expected_count / effective_length over the rows with an effective
            length above 0).
    """
    table = pd.read_csv(rsem_table_path, sep="\t", usecols=["transcript_id", "TPM", "expected_count", "effective_length"],
                        dtype={"transcript_id": str})
    with_length = table["effective_length"] > 0
    return (dict(zip(table["transcript_id"], table["TPM"])),
            float((table.loc[with_length, "expected_count"] / table.loc[with_length, "effective_length"]).sum()))


def get_chromosome_length(replicates, chrom):
    """Returns the length of chrom in the replicates' signal files, or None when no file has it. Raises when the files
    disagree."""
    lengths = {f.chroms(chrom) for r in replicates for f in r["signal_files"]} - {None}
    if len(lengths) > 1:
        raise ValueError(f"The signal files give {chrom} different lengths: {sorted(lengths)}")
    return lengths.pop() if lengths else None


def compute_read_depth_tpm_of_one_chromosome(replicates, chrom, chrom_length, locus_starts, locus_ends, exon_starts,
                                             exon_ends, flank_size, window_size, bin_size, saved_depth_bigwigs):
    """Computes the experiment's read depth in TPM of the loci of one chromosome, window by window, and adds the binned
    depth of the chromosome to the saved depth bigWigs.

    Args:
        replicates (list): one dict per replicate, with keys signal_files (opened bigWigs: [plus, minus] or
            [unstranded]) and multiplier (float).
        chrom (str): the chromosome.
        chrom_length (int): its length in the signal files.
        locus_starts (numpy array of int): 0-based locus starts.
        locus_ends (numpy array of int): locus ends.
        exon_starts (numpy array of int): merged exon starts on the chromosome.
        exon_ends (numpy array of int): merged exon ends.
        flank_size (int): the size of each side of a locus.
        window_size (int): the window size, a multiple of bin_size.
        bin_size (int): the bin size of the saved depth.
        saved_depth_bigwigs (dict): strand name -> bigWig opened for writing (see get_saved_depth_bigwig_paths).

    Returns:
        tuple: (plus strand, minus strand, summed) numpy arrays of the loci's replicate-averaged read depth in TPM, with
            nan where there is no value.
    """
    depths = {name: np.full(len(locus_starts), np.nan) for name in ("plus", "minus", "summed")}
    order = np.argsort(locus_starts, kind="stable")
    sorted_starts = locus_starts[order]
    for window_start in range(0, chrom_length, window_size):
        window_end = min(window_start + window_size, chrom_length)
        loci_in_window = order[np.searchsorted(sorted_starts, window_start):np.searchsorted(sorted_starts, window_end)]
        range_start = max(0, window_start - flank_size)
        range_end = min(chrom_length, max([window_end] + locus_ends[loci_in_window].tolist()) + flank_size)
        exon_mask = compute_exon_mask(exon_starts, exon_ends, range_start, range_end)
        starts, ends = locus_starts[loci_in_window], locus_ends[loci_in_window]
        values_of_each_replicate = collections.defaultdict(list)
        for replicate in replicates:
            if any(f.chroms(chrom) is None for f in replicate["signal_files"]):
                continue
            strand_depths = read_depth_of_each_signal_file(replicate["signal_files"], chrom, range_start, range_end)
            summed_depth = np.sum(strand_depths, axis=0)
            multiplier = replicate["multiplier"]
            locus_values = {"summed": compute_mean_depth_of_larger_side(
                summed_depth, range_start, exon_mask, starts, ends, chrom_length, flank_size)}
            if len(strand_depths) == 2:
                for name, strand_depth in zip(("plus", "minus"), strand_depths):
                    locus_values[name] = compute_mean_depth_of_larger_side(
                        strand_depth, range_start, exon_mask, starts, ends, chrom_length, flank_size)
            for name, values in locus_values.items():
                values_of_each_replicate[name].append(values * multiplier)
            window_depths = strand_depths if "plus_strand" in saved_depth_bigwigs else [summed_depth]
            for strand, depth in zip(saved_depth_bigwigs, window_depths):
                values_of_each_replicate[strand].append(multiplier * compute_bin_means(
                    depth[window_start - range_start:window_end - range_start], bin_size))
        for name in ("plus", "minus", "summed"):
            if values_of_each_replicate[name]:
                depths[name][loci_in_window] = average_ignoring_missing(values_of_each_replicate[name])
        for strand, bigwig in saved_depth_bigwigs.items():
            if not values_of_each_replicate[strand]:
                continue
            bin_values = average_ignoring_missing(values_of_each_replicate[strand])
            nonzero_bins = np.flatnonzero(bin_values > 0)
            if len(nonzero_bins):
                bin_starts = window_start + nonzero_bins * bin_size
                bigwig.addEntries([chrom] * len(nonzero_bins), bin_starts.tolist(),
                                  ends=np.minimum(bin_starts + bin_size, window_end).tolist(),
                                  values=bin_values[nonzero_bins].tolist())
    return depths["plus"], depths["minus"], depths["summed"]


def format_depth_for_tsv(value):
    """Formats a read depth in TPM with 4 significant digits, or as an empty field when it is nan."""
    return "" if np.isnan(value) else format_number_for_tsv(round_to_4_significant_digits(value))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--experiment", required=True, help="ENCODE experiment accession (ENCSR...)")
    parser.add_argument("--manifest-tsv", required=True, help="Step 4's manifest")
    parser.add_argument("--gencode-v29-gtf", required=True, help="GENCODE v29 GTF (ENCODE's gene model), for the "
                        "check of the multiplier")
    parser.add_argument("--gencode-v50-gtf", required=True, help="GENCODE v50 GTF, whose exons are removed from the "
                        "sides of loci that overlap none")
    parser.add_argument("--catalog-bed", required=True, help="The catalog BED")
    parser.add_argument("--flank-size", type=int, default=200, help="Size of each side of a locus")
    parser.add_argument("--bin-size-of-saved-depth", type=int, default=25, help="Bin size of the saved depth bigWigs")
    parser.add_argument("--window-size", type=int, default=10_000_000, help="Size of the windows each chromosome is "
                        "read in; a multiple of --bin-size-of-saved-depth")
    parser.add_argument("--download-dir", default="encode_downloads", help="Where the ENCODE files are downloaded")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()
    if args.window_size % args.bin_size_of_saved_depth:
        parser.error("--window-size must be a multiple of --bin-size-of-saved-depth")

    manifest_rows = [r for r in read_manifest(args.manifest_tsv) if r["experiment"] == args.experiment]
    if not manifest_rows:
        raise SystemExit(f"{args.experiment} is not in {args.manifest_tsv}")
    print(f"{args.experiment} ({manifest_rows[0]['tissue_group']}): {len(manifest_rows)} replicate(s)")

    genes = select_genes_for_multiplier_check(parse_gencode_gtf_transcripts(args.gencode_v29_gtf))
    print(f"{len(genes):,} single-transcript protein-coding genes with at least "
          f"{MIN_EXONIC_BASES_OF_GENES_USED_FOR_MULTIPLIER_CHECK:,} exonic bases in {args.gencode_v29_gtf}")
    exons_by_chrom = read_merged_exon_intervals_by_chromosome(args.gencode_v50_gtf)
    catalog_loci = read_catalog_loci_by_chromosome(args.catalog_bed)
    unknown_chromosomes = set(catalog_loci) - set(CHROMOSOMES)
    if unknown_chromosomes:
        raise SystemExit(f"The catalog has loci on chromosomes outside CHROMOSOMES: {sorted(unknown_chromosomes)}")

    download_dir = Path(args.download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)
    replicates = []
    replicate_fits = []
    for r in manifest_rows:
        file_kinds = ["plus_strand_signal", "minus_strand_signal"] if check_if_replicate_is_stranded(r) else [
            "unstranded_signal"]
        local_paths = {}
        for kind, suffix in [("tpm_table", "tsv")] + [(kind, "bigWig") for kind in file_kinds]:
            local_paths[kind] = download_dir / f"{r[f'{kind}_accession']}.{suffix}"
            if not local_paths[kind].exists():
                download_and_check_md5(r[f"{kind}_url"], r[f"{kind}_md5"], local_paths[kind])
        signal_files = [pyBigWig.open(str(local_paths[kind])) for kind in file_kinds]
        tpm_of_each_transcript, sum_of_expected_count_per_effective_length = read_rsem_transcript_table(
            local_paths["tpm_table"])
        multiplier = compute_read_depth_to_tpm_multiplier(
            int(r["uniquely_mapped_reads"]), float(r["mate_read_length"]), sum_of_expected_count_per_effective_length)
        tpm_values = np.array([tpm_of_each_transcript.get(g["transcript_id"], 0.0) for g in genes])
        measured = tpm_values >= MIN_TPM_OF_GENES_USED_FOR_MULTIPLIER_CHECK
        exon_mean_depths, intron_mean_depths = compute_exon_and_intron_mean_depth_of_genes(
            signal_files, [g for g, keep in zip(genes, measured) if keep])
        replicate_fit = {
            "replicate": r["replicate"], "has_only_unstranded_signal": not check_if_replicate_is_stranded(r),
            "multiplier": multiplier, "uniquely_mapped_reads": int(r["uniquely_mapped_reads"]),
            "mate_read_length": float(r["mate_read_length"]),
            "sum_of_expected_count_per_effective_length": sum_of_expected_count_per_effective_length,
            **check_multiplier_against_tpm_table(multiplier, tpm_values[measured], exon_mean_depths, intron_mean_depths)}
        replicate_fits.append(replicate_fit)
        replicates.append({"signal_files": signal_files, "multiplier": multiplier})
        print(f"Replicate {r['replicate']}: {replicate_fit}", flush=True)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    with open(get_replicate_multipliers_json_path(output_dir, args.experiment), "w") as f:
        json.dump({"experiment": args.experiment, "tissue_group": manifest_rows[0]["tissue_group"],
                   "flank_size": args.flank_size, "bin_size_of_saved_depth": args.bin_size_of_saved_depth,
                   "replicates": replicate_fits}, f, indent=1)

    every_replicate_is_stranded = all(check_if_replicate_is_stranded(r) for r in manifest_rows)
    saved_depth_bigwigs = {}
    chrom_lengths = {chrom: get_chromosome_length(replicates, chrom) for chrom in CHROMOSOMES}
    for strand, path in get_saved_depth_bigwig_paths(
            output_dir, args.experiment, every_replicate_is_stranded, args.bin_size_of_saved_depth).items():
        saved_depth_bigwigs[strand] = pyBigWig.open(str(path), "w")
        saved_depth_bigwigs[strand].addHeader([(c, n) for c, n in chrom_lengths.items() if n is not None])

    empty = np.array([], dtype=np.int64)
    for chrom in CHROMOSOMES:
        locus_ids, locus_starts, locus_ends = catalog_loci.get(chrom, ([], empty, empty))
        if chrom_lengths[chrom] is None:
            plus, minus, summed = [np.full(len(locus_ids), np.nan)] * 3
        else:
            plus, minus, summed = compute_read_depth_tpm_of_one_chromosome(
                replicates, chrom, chrom_lengths[chrom], locus_starts, locus_ends, *exons_by_chrom.get(chrom, (empty, empty)),
                args.flank_size, args.window_size, args.bin_size_of_saved_depth, saved_depth_bigwigs)
        with gzip.open(get_read_depth_tsv_path(output_dir, args.experiment, chrom), "wt", compresslevel=6) as f:
            f.write("\t".join(READ_DEPTH_TSV_COLUMNS) + "\n")
            for locus_id, values in zip(locus_ids, zip(plus.tolist(), minus.tolist(), summed.tolist())):
                f.write("\t".join([locus_id] + [format_depth_for_tsv(v) for v in values]) + "\n")
        print(f"{chrom}: {len(locus_ids):,} loci, {int(np.sum(~np.isnan(summed))):,} with a value", flush=True)

    for bigwig in saved_depth_bigwigs.values():
        bigwig.close()
    for replicate in replicates:
        for f in replicate["signal_files"]:
            f.close()
    print(f"Wrote {args.experiment}'s outputs to {output_dir}")


if __name__ == "__main__":
    main()
