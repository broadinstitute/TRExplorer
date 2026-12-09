"""Builds the ENCODE read depth IGV tracks on Modal: one call of combine_encode_read_depth_bigwigs_by_tissue_category.py
per (tissue category, strand), for every category that has ENCODE tissue groups (17). Each call downloads the original
per-base strand signal bigWigs of the category's replicates from ENCODE's public Amazon bucket to the container's disk
(up to 22 GB, for Brain), reads the replicates' multipliers from the replicate_multipliers/ folder that
run_encode_total_rna_read_depth_on_modal.py left in the Modal volume tissue-expression-encode-read-depth, and writes
the per-base median bigWig to the same volume, in igv_tracks_1bp/. A (category, strand) whose bigWig is already there
is skipped; delete it from the volume (`modal volume rm`) to rebuild it.

Usage:
    modal run run_encode_read_depth_igv_tracks_on_modal.py --categories Testis    # a trial first
    modal run --detach run_encode_read_depth_igv_tracks_on_modal.py

Then, locally, download the tracks and upload them (public), checking each upload's crc32c and that its public URL
answers with HTTP 200, as run.sh does (igv_tracks_work must exist first, or modal volume get writes every file to that
one path):
    mkdir -p igv_tracks_work
    modal volume get tissue-expression-encode-read-depth igv_tracks_1bp/ igv_tracks_work/
    UPLOAD_DIR=gs://tandem-repeat-explorer/tissue_expression_igv_tracks/2026_12_09
    cd igv_tracks_work/igv_tracks_1bp && ls -l *.bigWig && gsutil -m cp *.bigWig "$UPLOAD_DIR/"
    for f in *.bigWig; do
        [ "$(gsutil stat "$UPLOAD_DIR/$f" | grep 'Hash (crc32c)' | awk '{print $3}')" = \\
          "$(gsutil hash -c "$f" | grep 'Hash (crc32c)' | awk '{print $3}')" ] || { echo "crc32c of $f differs"; break; }
        curl -sSI "https://storage.googleapis.com/${UPLOAD_DIR#gs://}/$f" | head -1
    done
"""

import shutil
import subprocess
import tempfile
from pathlib import Path

import modal

from combine_encode_read_depth_bigwigs_by_tissue_category import STRANDS, \
    get_stranded_experiments_of_tissue_category, get_tissue_category_bigwig_path
from transcripts_spanning_loci_utils import ENCODE_TOTAL_RNA_SOURCE, read_manifest, read_tissue_to_tissue_category_tsv

VOLUME_NAME = "tissue-expression-encode-read-depth"
VOLUME_MOUNT_DIR = Path("/results")
REPLICATE_MULTIPLIERS_DIR = VOLUME_MOUNT_DIR / "replicate_multipliers"
IGV_TRACKS_DIR = VOLUME_MOUNT_DIR / "igv_tracks_1bp"

SCRIPT_DIR = Path(__file__).resolve().parent
COMBINE_SCRIPT_NAME = "combine_encode_read_depth_bigwigs_by_tissue_category.py"
CODE_MODULE_NAMES = [Path(COMBINE_SCRIPT_NAME).stem, "compute_encode_total_rna_read_depth_for_one_experiment",
                     "transcripts_spanning_loci_utils"]
INPUT_FILE_NAMES = ["ENCODE_total_RNA_seq_tissue_files_manifest.tsv", "tissue_to_tissue_category.tsv"]

# Where each container finds the code files (add_local_python_source puts them in /root) and the input files
CONTAINER_CODE_DIR = Path("/root")
CONTAINER_INPUT_DIR = Path("/root/inputs")

image = modal.Image.debian_slim(python_version="3.11").pip_install(
    "pyBigWig==0.3.24", "numpy==2.2.6", "pandas==2.2.3", "pysam==0.23.3").add_local_python_source(*CODE_MODULE_NAMES)
if modal.is_local():
    for input_file_name in INPUT_FILE_NAMES:
        image = image.add_local_file(SCRIPT_DIR / input_file_name, str(CONTAINER_INPUT_DIR / input_file_name))

app = modal.App("encode-read-depth-igv-tracks", image=image)
volume = modal.Volume.from_name(VOLUME_NAME)


# Brain's 136 replicates take 22 GB of signal files per strand, which fits on a container's default disk (512 GiB free
# when checked on 2026-12-09). A 1 Mb window of its 128 experiments is 0.5 GB of float32 values, about 1.5 GB at the
# median step's peak.
@app.function(cpu=1, memory=4096, timeout=8 * 3600, retries=2,
              volumes={str(VOLUME_MOUNT_DIR): volume})
def build_track_of_one_tissue_category_and_strand(tissue_category, strand):
    """Runs the combine script for one category and strand in a temporary directory (signal files included) and copies
    its bigWig to the volume's igv_tracks_1bp/. Skips one whose bigWig is already there."""
    volume.reload()
    if get_tissue_category_bigwig_path(IGV_TRACKS_DIR, tissue_category, strand).exists():
        print(f"Skipping {tissue_category} {strand}: its bigWig is already in the volume")
        return
    with tempfile.TemporaryDirectory() as temp_dir:
        subprocess.run([
            "python3", "-u", str(CONTAINER_CODE_DIR / COMBINE_SCRIPT_NAME), "--tissue-category", tissue_category,
            "--strand", strand, "--manifest-tsv", str(CONTAINER_INPUT_DIR / INPUT_FILE_NAMES[0]),
            "--tissue-to-tissue-category-tsv", str(CONTAINER_INPUT_DIR / INPUT_FILE_NAMES[1]),
            "--replicate-multipliers-dir", str(REPLICATE_MULTIPLIERS_DIR),
            "--download-dir", str(Path(temp_dir) / "downloads"), "--output-dir", temp_dir,
        ], check=True)
        IGV_TRACKS_DIR.mkdir(parents=True, exist_ok=True)
        output_path = get_tissue_category_bigwig_path(temp_dir, tissue_category, strand)
        shutil.copy(output_path, IGV_TRACKS_DIR / output_path.name)
    volume.commit()


@app.local_entrypoint()
def main(categories: str = ""):
    """Builds both strands of every category that has ENCODE tissue groups, or only of the comma-separated
    --categories."""
    category_list, tissues_by_source = read_tissue_to_tissue_category_tsv(SCRIPT_DIR / INPUT_FILE_NAMES[1])
    encode_categories = {t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]} - {""}
    tissue_categories = [c["name"] for c in category_list if c["name"] in encode_categories]
    if categories:
        unknown = set(categories.split(",")) - set(tissue_categories)
        if unknown:
            raise SystemExit(f"Not ENCODE tissue categories: {sorted(unknown)}. They are: {', '.join(tissue_categories)}")
        tissue_categories = [c for c in tissue_categories if c in categories.split(",")]
    category_by_tissue_group = {t["tissue"]: t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]}
    manifest_rows = read_manifest(SCRIPT_DIR / INPUT_FILE_NAMES[0])
    print(f"Building {len(tissue_categories)} categories x 2 strands, each the median of this many experiments:")
    for category in tissue_categories:
        print(f"  {category}: "
              f"{len(get_stranded_experiments_of_tissue_category(manifest_rows, category_by_tissue_group, category))}")
    list(build_track_of_one_tissue_category_and_strand.starmap(
        [(category, strand) for category in tissue_categories for strand in STRANDS]))
    print(f"Done. The bigWigs are in the Modal volume {VOLUME_NAME}, igv_tracks_1bp/; see this script's docstring for the "
          f"download and upload")
