"""Step 6 of the tissue expression pipeline (see README.md): joins the per-experiment outputs of
compute_encode_total_rna_read_depth_for_one_experiment.py into the lookup service's read depth table.

Subcommands:
  combine-chromosome: for one chromosome, joins every experiment's {experiment}.{chrom}.read_depth_TPM.tsv.gz into one
      row per locus that has a value in at least one experiment: the LocusId, then each experiment's summed read depth
      in TPM, in manifest experiment order (empty where it has none). Writes the rows as gzip members to
      {chrom}.read_depth_rows.gzip_members and their row index lines (byte offsets counted from the start of that file)
      to {chrom}.read_depth_row_index.tsv. It also prints each replicate's multiplier and how well it matches the
      replicate's TPM table, and lists the flagged replicates.
  concatenate-chromosomes: joins the chromosomes' rows and row index lines into
      ENCODE_total_RNA_read_depth_TPM_in_each_experiment_for_each_catalog_locus.tsv.gz (a header gzip member, then the
      rows) and its row index, .row_offsets.tsv.gz (+ .tbi). Each row index line is chrom (without chr), start, end,
      LocusId, row id (the LocusId, which each data row starts with), and the row's byte offset and length. The header
      lists the experiments, their tissue groups, and per replicate (comma separated, experiments separated by |) the
      multiplier, the fitted multiplier divided by it, and the median intron-to-exon depth ratio (empty where unknown),
      then the flank size.

--tissue-group limits both subcommands to the experiments of one tissue group, for a trial run.

Usage:
    python3 combine_encode_total_rna_read_depth_of_all_experiments.py combine-chromosome --chromosome chr21 \\
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv --experiment-results-dir read_depth \\
        --output-dir combined
    python3 combine_encode_total_rna_read_depth_of_all_experiments.py concatenate-chromosomes \\
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv --experiment-results-dir read_depth \\
        --combined-dir combined --output-dir .
"""

import argparse
import contextlib
import gzip
import json
import statistics
from pathlib import Path

from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, READ_DEPTH_TSV_COLUMNS, \
    get_read_depth_tsv_path, get_replicate_multipliers_json_path
from transcripts_spanning_loci_utils import format_number_for_tsv, read_manifest, round_to_4_significant_digits, \
    write_bgzipped_and_tabix_indexed_row_index, write_gzip_member

DATA_FILE_NAME = "ENCODE_total_RNA_read_depth_TPM_in_each_experiment_for_each_catalog_locus.tsv.gz"


def get_combined_chromosome_paths(combined_dir, chrom):
    """Returns (rows path, row index path) of one chromosome's combine-chromosome output."""
    return (Path(combined_dir) / f"{chrom}.read_depth_rows.gzip_members",
            Path(combined_dir) / f"{chrom}.read_depth_row_index.tsv")


def get_experiments_and_tissue_groups(manifest_tsv, tissue_group=None):
    """Returns (experiments in manifest order, experiment -> tissue group), limited to tissue_group when given."""
    rows = [r for r in read_manifest(manifest_tsv) if tissue_group is None or r["tissue_group"] == tissue_group]
    if not rows:
        raise SystemExit(f"No experiments of tissue group {tissue_group!r} in {manifest_tsv}")
    return list(dict.fromkeys(r["experiment"] for r in rows)), {r["experiment"]: r["tissue_group"] for r in rows}


def read_replicate_multipliers(experiment_results_dir, experiments):
    """Returns experiment -> the contents of its replicate_multipliers.json."""
    return {e: json.loads(get_replicate_multipliers_json_path(experiment_results_dir, e).read_text())
            for e in experiments}


def print_replicate_multiplier_checks(fits_by_experiment):
    """Prints each replicate's multiplier and its check against the replicate's TPM table, then the flagged replicates
    and the range over the replicates of the fitted to formula multiplier ratio, the fraction of genes within 2-fold and
    the median intron-to-exon depth ratio."""
    flagged = []
    values_by_name = {"fitted_to_formula_multiplier_ratio": [], "fraction_of_genes_within_2_fold": [],
                      "median_intron_to_exon_depth_ratio": []}
    print("Experiment, tissue group, then per replicate: multiplier, fitted / formula multiplier, genes used, fraction "
          "of genes within 2-fold of the TPM table, median intron-to-exon depth ratio")
    for experiment, fits in fits_by_experiment.items():
        print(f"  {experiment} ({fits['tissue_group']})")
        for r in fits["replicates"]:
            print(f"    {r['replicate']}: {r['multiplier']}, {r['fitted_to_formula_multiplier_ratio']}, {r['genes_used']}, "
                  f"{r['fraction_of_genes_within_2_fold']}, {r['median_intron_to_exon_depth_ratio']}")
            reasons = [reason for reason, flag in [
                (f"{r['genes_used']} genes", r["flagged_for_too_few_genes"]),
                (f"fitted / formula multiplier {r['fitted_to_formula_multiplier_ratio']}",
                 r["flagged_for_fitted_to_formula_ratio"])] if flag]
            if reasons:
                flagged.append(f"{experiment} {r['replicate']} ({'; '.join(reasons)})")
            for name, values in values_by_name.items():
                if r[name] is not None:
                    values.append(r[name])
    print(f"{len(flagged)} flagged replicate(s): {', '.join(flagged) or 'none'}")
    for name, values in values_by_name.items():
        if values:
            print(f"{name} of the replicates: lowest {min(values):.3g}, median {statistics.median(values):.3g}, "
                  f"highest {max(values):.3g}")


def combine_chromosome(chrom, experiments, experiment_results_dir, output_dir):
    """Joins the experiments' summed read depth in TPM of one chromosome's loci (see the module docstring).

    The experiments' tables are read line by line in step, so memory doesn't grow with the number of experiments.

    Returns:
        int: the number of rows written.
    """
    rows_path, row_index_path = get_combined_chromosome_paths(output_dir, chrom)
    rows_path.parent.mkdir(parents=True, exist_ok=True)
    summed_column = READ_DEPTH_TSV_COLUMNS.index("summed_read_depth_TPM")
    row_count = 0
    row_byte_offset = 0
    with contextlib.ExitStack() as exit_stack:
        tables = [exit_stack.enter_context(gzip.open(get_read_depth_tsv_path(experiment_results_dir, e, chrom), "rt"))
                  for e in experiments]
        for table, experiment in zip(tables, experiments):
            if table.readline().rstrip("\n").split("\t") != READ_DEPTH_TSV_COLUMNS:
                raise ValueError(f"Unexpected header in {experiment}'s {chrom} table")
        rows_file = exit_stack.enter_context(open(rows_path, "wb"))
        row_index_file = exit_stack.enter_context(open(row_index_path, "w"))
        for lines in zip(*tables):
            fields_of_each_experiment = [line.rstrip("\n").split("\t") for line in lines]
            locus_id = fields_of_each_experiment[0][0]
            if any(fields[0] != locus_id for fields in fields_of_each_experiment):
                raise ValueError(f"The experiments' {chrom} tables list different loci at {locus_id}")
            values = [fields[summed_column] for fields in fields_of_each_experiment]
            if not any(values):
                continue
            row_length = write_gzip_member(rows_file, "\t".join([locus_id] + values) + "\n")
            chrom_without_chr, start, end = locus_id.split("-")[:3]
            row_index_file.write("\t".join([chrom_without_chr, start, end, locus_id, locus_id, str(row_byte_offset),
                                            str(row_length)]) + "\n")
            row_byte_offset += row_length
            row_count += 1
        if any(table.readline() for table in tables):
            raise ValueError(f"The experiments' {chrom} tables have different numbers of loci")
    return row_count


def concatenate_chromosomes(experiments, tissue_group_of_experiment, fits_by_experiment, combined_dir, output_dir):
    """Joins the chromosomes' combine-chromosome outputs into the lookup service's data file and row index (see the
    module docstring), and returns the data file's path."""
    flank_sizes = {fits["flank_size"] for fits in fits_by_experiment.values()}
    if len(flank_sizes) != 1:
        raise ValueError(f"The experiments were run with different flank sizes: {sorted(flank_sizes)}")
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    data_path = output_dir / DATA_FILE_NAME
    row_index_lines = []
    with open(data_path, "wb") as data_file:
        row_byte_offset = write_gzip_member(data_file, "\t".join(["#LocusId"] + experiments) + "\n")
        for chrom in CHROMOSOMES:
            rows_path, row_index_path = get_combined_chromosome_paths(combined_dir, chrom)
            with open(rows_path, "rb") as f:
                for chunk in iter(lambda: f.read(2**24), b""):
                    data_file.write(chunk)
            with open(row_index_path) as f:
                for line in f:
                    fields = line.rstrip("\n").split("\t")
                    fields[5] = str(int(fields[5]) + row_byte_offset)
                    row_index_lines.append("\t".join(fields))
            row_byte_offset += rows_path.stat().st_size

    def format_replicate_values(name):
        """Returns one header value: each experiment's replicate values of name, separated by commas, experiments
        separated by |, rounded to 4 significant digits and empty where unknown."""
        return "|".join(",".join(
            "" if r[name] is None else format_number_for_tsv(round_to_4_significant_digits(r[name]))
            for r in fits_by_experiment[e]["replicates"]) for e in experiments)

    write_bgzipped_and_tabix_indexed_row_index(row_index_lines, [
        f"##experiments={','.join(experiments)}",
        f"##experiment_tissue_groups={'|'.join(tissue_group_of_experiment[e] for e in experiments)}",
        f"##experiment_multipliers={format_replicate_values('multiplier')}",
        f"##experiment_fitted_to_formula_multiplier_ratios={format_replicate_values('fitted_to_formula_multiplier_ratio')}",
        f"##experiment_median_intron_to_exon_depth_ratios={format_replicate_values('median_intron_to_exon_depth_ratio')}",
        f"##flank_size_bp={flank_sizes.pop()}",
        "#chrom\tstart_0based\tend\tLocusId\trow_id\trow_byte_offset\trow_compressed_byte_length",
    ], Path(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz")))
    return data_path


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="command", required=True)
    for name in ("combine-chromosome", "concatenate-chromosomes"):
        subparser = subparsers.add_parser(name)
        subparser.add_argument("--manifest-tsv", required=True, help="Step 4's manifest")
        subparser.add_argument("--experiment-results-dir", required=True, help="Directory holding the experiments' "
                               "replicate_multipliers.json files and, for combine-chromosome, their per-chromosome "
                               "tables")
        subparser.add_argument("--tissue-group", help="Only the experiments of this tissue group")
        subparser.add_argument("--output-dir", default=".")
        if name == "combine-chromosome":
            subparser.add_argument("--chromosome", required=True, choices=CHROMOSOMES)
        else:
            subparser.add_argument("--combined-dir", required=True, help="Directory holding combine-chromosome's "
                                   "outputs for every chromosome")
    args = parser.parse_args()

    experiments, tissue_group_of_experiment = get_experiments_and_tissue_groups(args.manifest_tsv, args.tissue_group)
    fits_by_experiment = read_replicate_multipliers(args.experiment_results_dir, experiments)
    print_replicate_multiplier_checks(fits_by_experiment)
    if args.command == "combine-chromosome":
        row_count = combine_chromosome(args.chromosome, experiments, args.experiment_results_dir, args.output_dir)
        print(f"Wrote {row_count:,} rows of {len(experiments)} experiments for {args.chromosome} to {args.output_dir}")
    else:
        data_path = concatenate_chromosomes(experiments, tissue_group_of_experiment, fits_by_experiment,
                                            args.combined_dir, args.output_dir)
        print(f"Wrote {data_path} and its row index")


if __name__ == "__main__":
    main()
