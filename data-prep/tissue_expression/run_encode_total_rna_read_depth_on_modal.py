"""Runs step 6 of the tissue expression pipeline (see README.md) on Modal: one call of
compute_encode_total_rna_read_depth_for_one_experiment.py per ENCODE experiment of the manifest, then, once they have
all finished, one call of combine_encode_total_rna_read_depth_of_all_experiments.py combine-chromosome per chromosome.

The code files, the manifest, the catalog BED and the two GENCODE GTFs are added to each container from this computer.
Each experiment call downloads its ENCODE files straight from ENCODE's public Amazon bucket into the container's own
disk. Outputs go to the Modal volume VOLUME_NAME, which keeps its files:
    experiments/{experiment}.{chrom}.read_depth_TPM.tsv.gz, {experiment}.replicate_multipliers.json and
        {experiment}.*.read_depth_TPM_in_25bp_bins.bigWig (see the experiment script's docstring)
    replicate_multipliers/{experiment}.replicate_multipliers.json (a second copy, for the local concatenation step)
    combined/{chrom}.read_depth_rows.gzip_members and {chrom}.read_depth_row_index.tsv
An experiment whose replicate_multipliers.json is already in experiments/ is skipped (that file is copied last), so an
interrupted run can be launched again. To recompute an experiment, delete its files from the volume first
(`modal volume rm`). The combine calls always run again, so a full run after a trial overwrites the trial's combined/
files.

Usage (CATALOG_BED is the catalog BED whose loci the catalog table holds, as for the other steps):
    CATALOG_BED=TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz \\
        modal run run_encode_total_rna_read_depth_on_modal.py --tissue-group "liver (postnatal)"   # a trial first
    CATALOG_BED=TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz \\
        modal run --detach run_encode_total_rna_read_depth_on_modal.py

Then, locally (read_depth_work must exist first, or modal volume get writes every file to that one path):
    mkdir -p read_depth_work
    modal volume get tissue-expression-encode-read-depth combined/ read_depth_work/
    modal volume get tissue-expression-encode-read-depth replicate_multipliers/ read_depth_work/
    python3 combine_encode_total_rna_read_depth_of_all_experiments.py concatenate-chromosomes \\
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \\
        --experiment-results-dir read_depth_work/replicate_multipliers --combined-dir read_depth_work/combined \\
        --output-dir .
    (with the same --tissue-group as the run, if it had one)
Then upload the read depth table, its .row_offsets.tsv.gz and .tbi next to the other lookup files (see README.md, step
6) before deploying the lookup service with its encodeReadDepth table.
The bigWigs, for later IGV tracks, stay in the volume (`modal volume get tissue-expression-encode-read-depth
experiments/ ...` copies them all).
"""

import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import modal

from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, get_replicate_multipliers_json_path
from transcripts_spanning_loci_utils import read_manifest

VOLUME_NAME = "tissue-expression-encode-read-depth"
VOLUME_MOUNT_DIR = Path("/results")
EXPERIMENT_RESULTS_DIR = VOLUME_MOUNT_DIR / "experiments"
COMBINED_DIR = VOLUME_MOUNT_DIR / "combined"
# A second copy of each experiment's replicate_multipliers.json, so the local concatenation step can download them all
# without the bigWigs
REPLICATE_MULTIPLIERS_DIR = VOLUME_MOUNT_DIR / "replicate_multipliers"

SCRIPT_DIR = Path(__file__).resolve().parent
EXPERIMENT_SCRIPT_NAME = "compute_encode_total_rna_read_depth_for_one_experiment.py"
COMBINE_SCRIPT_NAME = "combine_encode_total_rna_read_depth_of_all_experiments.py"
CODE_MODULE_NAMES = [Path(EXPERIMENT_SCRIPT_NAME).stem, Path(COMBINE_SCRIPT_NAME).stem, "transcripts_spanning_loci_utils"]

# Where each container finds the code files (add_local_python_source puts them in /root, which is on the Python path)
# and the input files
CONTAINER_CODE_DIR = Path("/root")
CONTAINER_INPUT_DIR = Path("/root/inputs")
CONTAINER_INPUT_PATHS = {
    "manifest_tsv": CONTAINER_INPUT_DIR / "ENCODE_total_RNA_seq_tissue_files_manifest.tsv",
    "catalog_bed": CONTAINER_INPUT_DIR / "catalog.bed.gz",
    "gencode_v29_gtf": CONTAINER_INPUT_DIR / "gencode.v29.annotation.gtf.gz",
    "gencode_v50_gtf": CONTAINER_INPUT_DIR / "gencode.v50.annotation.gtf.gz",
}

image = modal.Image.debian_slim(python_version="3.11").pip_install(
    "pyBigWig==0.3.24", "numpy==2.2.6", "pandas==2.2.3", "pysam==0.23.3").add_local_python_source(*CODE_MODULE_NAMES)

# The input files on this computer. Modal imports this module again inside each container, where CATALOG_BED isn't set
# and the files aren't needed, so they are only looked up here.
if modal.is_local():
    if "CATALOG_BED" not in os.environ:
        raise SystemExit("Set CATALOG_BED to the catalog BED (see the usage above)")
    INPUT_FILE_PATHS = {
        "manifest_tsv": SCRIPT_DIR / "ENCODE_total_RNA_seq_tissue_files_manifest.tsv",
        "catalog_bed": Path(os.environ["CATALOG_BED"]).expanduser().resolve(),
        "gencode_v29_gtf": SCRIPT_DIR / "downloads" / "gencode.v29.annotation.gtf.gz",
        "gencode_v50_gtf": SCRIPT_DIR.parent / "splicing_prediction" / "gencode.v50.annotation.gtf.gz",
    }
    for name, path in INPUT_FILE_PATHS.items():
        image = image.add_local_file(path, str(CONTAINER_INPUT_PATHS[name]))

app = modal.App("encode-total-rna-read-depth", image=image)
volume = modal.Volume.from_name(VOLUME_NAME, create_if_missing=True)


@app.function(cpu=2, memory=8192, timeout=4 * 3600, retries=2, max_containers=100,
              volumes={str(VOLUME_MOUNT_DIR): volume})
def compute_read_depth_for_one_experiment(experiment, flank_size, bin_size_of_saved_depth):
    """Runs the experiment script for one experiment in a temporary directory, then copies its outputs to the volume,
    replicate_multipliers.json last. Skips an experiment whose replicate_multipliers.json is already there."""
    volume.reload()
    if get_replicate_multipliers_json_path(EXPERIMENT_RESULTS_DIR, experiment).exists():
        print(f"Skipping {experiment}: its outputs are already in the volume")
        return
    with tempfile.TemporaryDirectory() as temp_dir:
        output_dir = Path(temp_dir) / "output"
        subprocess.run([
            "python3", "-u", str(CONTAINER_CODE_DIR / EXPERIMENT_SCRIPT_NAME), "--experiment", experiment,
            "--manifest-tsv", str(CONTAINER_INPUT_PATHS["manifest_tsv"]),
            "--gencode-v29-gtf", str(CONTAINER_INPUT_PATHS["gencode_v29_gtf"]),
            "--gencode-v50-gtf", str(CONTAINER_INPUT_PATHS["gencode_v50_gtf"]),
            "--catalog-bed", str(CONTAINER_INPUT_PATHS["catalog_bed"]),
            "--flank-size", str(flank_size), "--bin-size-of-saved-depth", str(bin_size_of_saved_depth),
            "--download-dir", str(Path(temp_dir) / "downloads"), "--output-dir", str(output_dir),
        ], check=True)
        EXPERIMENT_RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        json_path = get_replicate_multipliers_json_path(output_dir, experiment)
        for path in sorted(output_dir.iterdir()):
            if path != json_path:
                shutil.copy(path, EXPERIMENT_RESULTS_DIR / path.name)
        REPLICATE_MULTIPLIERS_DIR.mkdir(parents=True, exist_ok=True)
        shutil.copy(json_path, REPLICATE_MULTIPLIERS_DIR / json_path.name)
        shutil.copy(json_path, EXPERIMENT_RESULTS_DIR / json_path.name)
    volume.commit()


@app.function(cpu=1, memory=4096, timeout=2 * 3600, retries=2, volumes={str(VOLUME_MOUNT_DIR): volume})
def combine_one_chromosome(chrom, tissue_group):
    """Runs combine-chromosome for one chromosome, reading the experiments' outputs from the volume and writing to its
    combined/ directory."""
    volume.reload()
    subprocess.run([
        "python3", "-u", str(CONTAINER_CODE_DIR / COMBINE_SCRIPT_NAME), "combine-chromosome", "--chromosome", chrom,
        "--manifest-tsv", str(CONTAINER_INPUT_PATHS["manifest_tsv"]),
        "--experiment-results-dir", str(EXPERIMENT_RESULTS_DIR), "--output-dir", str(COMBINED_DIR),
    ] + (["--tissue-group", tissue_group] if tissue_group else []), check=True)
    volume.commit()


@app.local_entrypoint()
def main(tissue_group: str = "", flank_size: int = 200, bin_size_of_saved_depth: int = 25):
    """Runs every experiment of the manifest (or only those of --tissue-group), then combines each chromosome."""
    experiments = list(dict.fromkeys(
        r["experiment"] for r in read_manifest(INPUT_FILE_PATHS["manifest_tsv"])
        if not tissue_group or r["tissue_group"] == tissue_group))
    if not experiments:
        raise SystemExit(f"No experiments of tissue group {tissue_group!r} in {INPUT_FILE_PATHS['manifest_tsv']}")
    print(f"Running {len(experiments)} experiment(s), then combining {len(CHROMOSOMES)} chromosomes")
    list(compute_read_depth_for_one_experiment.map(
        experiments, kwargs={"flank_size": flank_size, "bin_size_of_saved_depth": bin_size_of_saved_depth}))
    list(combine_one_chromosome.map(CHROMOSOMES, kwargs={"tissue_group": tissue_group}))
    print(f"Done. Outputs are in the Modal volume {VOLUME_NAME}; see this script's docstring for the local "
          f"concatenation step")
