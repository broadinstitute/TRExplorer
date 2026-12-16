"""Run the split-sample-by-chromosome and combine-chromosome steps of
combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py on Hail Batch.

One job per genome of the manifest splits its genotype TSV by chromosome, then one job per chromosome combines every
genome's split file of that chromosome, using the genome population and sex table. The combine jobs compute each
allele's longest pure segment (LPS) themselves, as the longest run of exact copies of the catalog motif (see the combine
script's docstring). Outputs:
    {work_dir}/split/{chrom}/{sample_id}.{chrom}.tsv.gz
    {work_dir}/combined/{chrom}.allele_table_rows.gzip_members, {chrom}.allele_table_row_index.tsv,
        {chrom}.allele_size_histograms_and_statistics.tsv, {chrom}.motif_frequencies.tsv and {chrom}.summary.json
step_pipeline skips a job whose outputs already exist, so an interrupted run can be launched again with the same
--work-dir. A combine job reads its chromosome's split files with a wildcard rather than as declared inputs, so after
any genotype TSV changes, or after genomes are added to or removed from the manifest (each genome's code is its position
among the sample ids sorted in plain string order, so this changes the codes), use a new --work-dir. Reordering the
manifest's rows changes no output. A combine job whose outputs exist is also skipped when the population and sex table
or the combine code changed, so after such a change delete the combined/ outputs or use a new --work-dir.

The default manifest, Asm305_genotype_tsvs.tsv, lists the 305 genomes of str-truth-set-v2's
filter_vcfs_v2/all_assemblies_v2.321_samples.tsv that aren't in samples_excluded_from_downstream_analyses.tsv, each with
its TRExplorer v2.1 catalog genotype TSV. HG002's TSV is the one from its HPRC release 2 assembly
(HPRC_release2/HG002/), the only HG002 assembly genotyped on the v2.1 catalog; the sample table points HG002 at its
release 1 assembly, for which no v2.1 genotype TSV was made.

The jobs use the str-analysis image built by str-analysis's CI from commit ba11a53 (2026-12-02). Its Dockerfile is the
same as that of the image that wrote the genotype TSVs (str-analysis d32b0ee, the DOCKER_IMAGE of str-truth-set-v2's
filter_vcfs_v2/run_filter_vcf_to_tandem_repeats.py), so it has the same trviz (bw2/trviz@9068d9a, the version that
split the HPRC256 alleles), pyarrow and pysam. Its convert_multisample_LPS_table_to_allele_frequency_histograms.py,
whose compute_row the combine jobs call, is the one that computes every ShortAllele and HemiAllele statistic the
HPRC256 catalog columns hold; the d32b0ee copy computes only their 99th percentile and maximum.

Usage:
    python3 run_combine_assembly_genotypes_on_hail_batch.py --work-dir gs://bw2-delete-after-5-days/asm305_combine \\
        --dry-run
    python3 run_combine_assembly_genotypes_on_hail_batch.py --work-dir gs://bw2-delete-after-5-days/asm305_combine \\
        --chromosome 21 --no-wait      # a first test on one chromosome
    python3 run_combine_assembly_genotypes_on_hail_batch.py --work-dir gs://bw2-delete-after-5-days/asm305_combine \\
        --no-wait

Then, locally:
    mkdir -p combined && gcloud storage cp "gs://bw2-delete-after-5-days/asm305_combine/combined/*" combined/
    python3 combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py concatenate-chromosomes \\
        --genotype-tsvs-manifest Asm305_genotype_tsvs.tsv --combined-dir combined \\
        --output-dir Asm305_data_for_each_locus_page
"""

from pathlib import Path

from step_pipeline import pipeline, Backend, Localize

from combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus import (
    CHROMOSOMES_IN_OUTPUT_ORDER, get_combined_output_paths, get_split_file_path, read_genome_population_and_sex_table,
    read_sample_ids_and_genotype_tsvs_from_manifest)

# Built by str-analysis's CI from commit 5591a0b (2026-12-15). Its compute_row computes every ShortAllele and
# HemiAllele statistic (see the module docstring), and its trviz (github.com/bw2/trviz at ff8097b) splits a partial
# motif copy at the end of an allele into its own piece instead of adding it to the last full motif copy.
DOCKER_IMAGE = "weisburd/str-analysis@sha256:66f828368c22aec0f86224636084b07c2d0ad2e066aec743790cd6d4e78b21d5"

REFERENCE_FASTA_PATH = "gs://str-truth-set/hg38/ref/hg38.fa"

SCRIPT_DIR = Path(__file__).resolve().parent
COMBINE_SCRIPT_PATH = SCRIPT_DIR / "combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py"
# The combine script imports these three; each job copies all four into one directory.
MODULE_PATHS_IMPORTED_BY_THE_COMBINE_SCRIPT = [
    SCRIPT_DIR.parent / "decompose_hprc_alleles.py",
    SCRIPT_DIR.parent / "hprc-lps" / "compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py",
    SCRIPT_DIR.parent.parent / "bigquery-proxy" / "longest_pure_segment_utils.py",
]

DEFAULT_GENOTYPE_TSVS_MANIFEST_PATH = SCRIPT_DIR / "Asm305_genotype_tsvs.tsv"

DEFAULT_GENOME_POPULATION_AND_SEX_TSV_PATH = SCRIPT_DIR / "Asm305_genome_population_and_sex.tsv"

# Where each job puts the combine script and the modules it imports
JOB_CODE_DIR = "code"


def add_code_files_to_step(step):
    """Localizes the combine script and the modules it imports, copies them into JOB_CODE_DIR, and returns the path of
    the combine script there."""
    # Local files are uploaded by Hail Batch (Localize.COPY); GSUTIL_COPY only takes gs:// paths
    code_file_inputs = [step.input(str(path), localize_by=Localize.COPY)
                        for path in [COMBINE_SCRIPT_PATH] + MODULE_PATHS_IMPORTED_BY_THE_COMBINE_SCRIPT]
    step.command(f"mkdir -p {JOB_CODE_DIR}")
    step.command(f"cp {' '.join(str(code_file_input) for code_file_input in code_file_inputs)} {JOB_CODE_DIR}/")
    return f"{JOB_CODE_DIR}/{COMBINE_SCRIPT_PATH.name}"


def main():
    bp = pipeline("combine_assembly_genotypes", backend=Backend.HAIL_BATCH_SERVICE,
                  config_file_path="~/.step_pipeline")
    parser = bp.get_config_arg_parser()
    parser.add_argument("--genotype-tsvs-manifest", type=Path, default=DEFAULT_GENOTYPE_TSVS_MANIFEST_PATH,
                        help="TSV with the columns sample_id and genotype_tsv (a gs:// path)")
    parser.add_argument("--genome-population-and-sex-tsv", type=Path,
                        default=DEFAULT_GENOME_POPULATION_AND_SEX_TSV_PATH,
                        help="TSV with the columns sample_id, population and sex, one row per genome of the manifest")
    parser.add_argument("--work-dir", required=True, help="gs:// directory for the split and combined files")
    parser.add_argument("--chromosome", action="append", choices=CHROMOSOMES_IN_OUTPUT_ORDER,
                        help="Combine only this chromosome. Can be given more than once. Default: every chromosome")
    parser.add_argument("--combine-cpu", type=float, default=1, help="CPUs of each combine job")
    args = bp.parse_known_args()

    work_dir = args.work_dir.rstrip("/")
    chromosomes = args.chromosome or CHROMOSOMES_IN_OUTPUT_ORDER
    sample_ids_and_genotype_tsvs = read_sample_ids_and_genotype_tsvs_from_manifest(args.genotype_tsvs_manifest)
    # Checked here so a table that doesn't match the manifest stops the run before any job starts
    read_genome_population_and_sex_table(args.genome_population_and_sex_tsv,
                                         [sample_id for sample_id, _ in sample_ids_and_genotype_tsvs])
    print(f"{len(sample_ids_and_genotype_tsvs)} genomes, chromosomes {', '.join(chromosomes)}")
    # One listing of the work directory tells step_pipeline which outputs exist, instead of one check per file (the
    # steps below are created with all_outputs_precached=True)
    bp.precache_file_paths(f"{work_dir}/**")

    split_steps = []
    for sample_id, genotype_tsv in sample_ids_and_genotype_tsvs:
        split_step = bp.new_step(
            f"split: {sample_id}", arg_suffix="split-step", image=DOCKER_IMAGE, cpu=1, memory="standard",
            storage="20G", preemptible=True, localize_by=Localize.GSUTIL_COPY, all_outputs_precached=True,
            # In seconds: 3x the slowest split job of the Dec 4 2026 run (6.8 minutes, rounded up to 7).
            timeout=3 * 7 * 60)
        combine_script = add_code_files_to_step(split_step)
        genotype_tsv_input = split_step.input(genotype_tsv)
        split_step.command("set -euxo pipefail")
        split_step.command(f"python3 -u {combine_script} split-sample-by-chromosome --genotype-tsv {genotype_tsv_input} "
                           f"--sample-id {sample_id} --output-dir split")
        # Every chromosome's split file is kept, even when --chromosome limits the combine jobs, so a later run with
        # the same --work-dir doesn't split the genomes again
        for chrom in CHROMOSOMES_IN_OUTPUT_ORDER:
            split_step.output(str(get_split_file_path("split", sample_id, chrom)), output_dir=f"{work_dir}/split/{chrom}")
        split_steps.append(split_step)

    for chrom in chromosomes:
        combine_step = bp.new_step(
            f"combine: chromosome {chrom}", arg_suffix="combine-step", image=DOCKER_IMAGE, cpu=args.combine_cpu,
            memory="standard", storage="50G", preemptible=True, localize_by=Localize.GSUTIL_COPY,
            all_outputs_precached=True,
            # In seconds: 3x the slowest combine job of the Dec 4 2026 runs (57 minutes; the median was 35 minutes).
            timeout=3 * 57 * 60)
        for split_step in split_steps:
            combine_step.depends_on(split_step)
        combine_script = add_code_files_to_step(combine_step)
        manifest_input = combine_step.input(str(args.genotype_tsvs_manifest.resolve()), localize_by=Localize.COPY)
        population_and_sex_input = combine_step.input(str(args.genome_population_and_sex_tsv.resolve()),
                                                      localize_by=Localize.COPY)
        reference_fasta_input, _ = combine_step.inputs(REFERENCE_FASTA_PATH, f"{REFERENCE_FASTA_PATH}.fai")
        combine_step.command("set -euxo pipefail")
        combine_step.gcloud_auth_activate_service_account()
        combine_step.command("mkdir -p split")
        combine_step.command(f'gcloud storage cp "{work_dir}/split/{chrom}/*.tsv.gz" split/')
        combine_step.command(f"python3 -u {combine_script} combine-chromosome --chromosome {chrom} "
                             f"--genotype-tsvs-manifest {manifest_input} "
                             f"--genome-population-and-sex-tsv {population_and_sex_input} --split-files-dir split "
                             f"--reference-fasta {reference_fasta_input} --output-dir combined")
        for output_path in get_combined_output_paths("combined", chrom).values():
            combine_step.output(str(output_path), output_dir=f"{work_dir}/combined")

    bp.run()


if __name__ == "__main__":
    main()
