"""Step 3 of the tissue expression pipeline (see README.md): for every catalog locus in or near a transcript, the GTEx v10
TPM of the transcripts spanning it, per sample, per tissue and per tissue category.

The transcript set of a locus is every GENCODE transcript, of any gene and either strand, whose span extended
--promoter-size-upstream-of-transcript-start bp upstream of its start overlaps the locus by at least 1 bp. A transcript
missing from the TPM file counts as 0. Per sample, the set's value is the sum of its transcripts' TPM; a tissue's value is
the median of those sums across its samples; a category's value is the highest of its tissues, rounded to 4 significant
digits. A category is listed as expressed when that rounded value is at least --min-tpm-to-call-a-tissue-expressed.

For an exonic locus (one that overlaps an exon), the locus page also gets two values per tissue for one gene: the gene
with the highest mean exon-level TPM (ties go to the lowest gene id) among the genes that have an exon overlapping the
locus. Its exon-level TPM is the median across the tissue's samples of the summed TPM of that gene's transcripts with an
exon overlapping the locus; its pext is those transcripts' summed median TPM (from step 1) divided by the summed median
TPM of all the gene's transcripts, and is empty where that total is 0. That is gnomAD's formula, but gnomAD counts only
the protein-coding transcripts whose coding sequence contains a base, while this counts every transcript, of any type,
with an exon overlapping the locus, so that UTR and non-coding exons get values too. At coding bases where the two
differ, the locus page's pext therefore differs from gnomAD's (step 2 checks gnomAD's version).

Per-sample values are first copied from the TPM file into one gzipped array per chromosome in --work-dir (whole
hundredths of a TPM, as 4-byte integers, which is exact since GTEx writes TPM with 2 decimals), so that loci can be
processed one chromosome at a time with only that chromosome in memory. A later run reuses these arrays.

Outputs, in --output-dir (named after --column-name-prefix, GTExV10 by default):
  GTExV10_TPM_in_each_sample_of_transcripts_spanning_each_catalog_locus.tsv.gz: the lookup service's data file. A
      header gzip member, then one gzip member per distinct transcript set: its id, the names of the genes counted, and
      one column per tissue holding the summed TPM of every sample of that tissue, separated by commas.
  ... .row_offsets.tsv.gz (+ .tbi): the row index, one line per locus that has a transcript set: chrom (without chr),
      start, end, LocusId, set id, the byte offset and length of the set's row in the data file, and for exonic loci
      the gene chosen for pext, its exon-level TPM per tissue and its pext per tissue (comma-separated, in the order of
      the header's ##tissues line).
  GTExV10_tissue_expression_columns_for_each_catalog_locus.tsv.gz: LocusId and the BigQuery columns
      (get_tissue_expression_column_names), for every locus that has a transcript set.

Usage:
    python3 compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py \
        --transcript-tpm-tsv downloads/GTEx_Analysis_v10_RSEMv1.3.3_transcripts_tpm.txt.gz \
        --sample-attributes-tsv downloads/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt \
        --median-transcript-tpm-tsv GTExV10_median_transcript_TPM_by_tissue.tsv.gz \
        --gencode-gtf downloads/gencode.v39.annotation.gtf.gz \
        --catalog-bed TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz \
        [--chromosomes chr21]
"""

import argparse
import collections
import gzip
import hashlib
import resource
import time
from pathlib import Path

import numpy as np
import pandas as pd

from compute_gtex_median_transcript_tpm_by_tissue import read_gtex_tissue_of_each_sample, \
    select_gtex_tissues_and_samples
from transcripts_spanning_loci_utils import GTEX_V10_SOURCE, compute_expression_proportion, \
    compute_tissue_category_columns, find_intervals_overlapping_each_locus, find_transcript_sets_of_loci, \
    format_number_for_tsv, format_tissue_category_columns, \
    get_tissue_expression_column_names, parse_gencode_gtf_transcripts, read_catalog_loci_by_chromosome, \
    read_tissue_to_tissue_category_tsv, round_to_4_significant_digits, write_bgzipped_and_tabix_indexed_row_index, \
    write_gzip_member

MAX_FRACTION_OF_TRANSCRIPTS_MISSING_FROM_TPM_FILE = 0.01
SETS_PER_BATCH = 200
ARRAYS_DONE_MARKER = "arrays_done.txt"

# Strings of 0.00 to 999.99 TPM, indexed by whole hundredths
NUM_PRECOMPUTED_HUNDREDTHS_STRINGS = 100_000


def format_hundredths(hundredths):
    """Formats a whole number of hundredths of a TPM as a TPM without trailing zeros, for example 1230 as "12.3"."""
    whole, fraction = divmod(int(hundredths), 100)
    return str(whole) if fraction == 0 else f"{whole}.{fraction:02d}".rstrip("0")


def build_per_chromosome_sample_tpm_arrays(transcript_tpm_tsv, kept_sample_columns, chrom_by_transcript_id, work_dir):
    """Copies the per-sample TPM of every transcript in chrom_by_transcript_id into one gzipped array per chromosome
    (<chrom>.int32.gz, whole hundredths of a TPM, one row per transcript, one column per kept sample) with its
    transcript ids in row order (<chrom>.transcript_ids.txt). Does nothing if work_dir already has them.

    Args:
        transcript_tpm_tsv (str): GTEx's per-sample transcript TPM file.
        kept_sample_columns (numpy.ndarray): the 0-based sample columns to keep, in output order.
        chrom_by_transcript_id (dict): transcript id -> chromosome, for the transcripts of the gene model.
        work_dir (Path): where to write the arrays.

    Returns:
        int: the number of transcripts in the TPM file that are not in the gene model (left out).
    """
    marker = work_dir / ARRAYS_DONE_MARKER
    expected_marker_text = (f"{len(kept_sample_columns)} samples, columns md5 "
                            f"{hashlib.md5(kept_sample_columns.astype(np.int64).tobytes()).hexdigest()}\n")
    if marker.exists() and marker.read_text() == expected_marker_text:
        print(f"Reusing the per-chromosome arrays in {work_dir}")
        return None

    work_dir.mkdir(parents=True, exist_ok=True)
    array_files = {}
    transcript_ids_by_chrom = collections.defaultdict(list)
    n_not_in_gene_model = 0
    n_rows_with_more_than_2_decimals = 0
    start_time = time.time()
    with gzip.open(transcript_tpm_tsv, "rt") as f:
        f.readline()
        for line_number, line in enumerate(f, start=1):
            transcript_id, _, values = line.rstrip("\n").split("\t", 2)
            chrom = chrom_by_transcript_id.get(transcript_id)
            if chrom is None:
                n_not_in_gene_model += 1
                continue
            tpm = np.fromstring(values, dtype=np.float64, sep="\t")[kept_sample_columns] * 100
            hundredths = np.rint(tpm)
            if np.abs(hundredths - tpm).max(initial=0) > 0.01:
                n_rows_with_more_than_2_decimals += 1
            if chrom not in array_files:
                array_files[chrom] = gzip.open(work_dir / f"{chrom}.int32.gz", "wb", compresslevel=1)
            array_files[chrom].write(hundredths.astype(np.int32).tobytes())
            transcript_ids_by_chrom[chrom].append(transcript_id)
            if line_number % 20000 == 0:
                print(f"Copied {line_number:,} transcripts in {time.time() - start_time:.0f}s", flush=True)
    for chrom, array_file in array_files.items():
        array_file.close()
        (work_dir / f"{chrom}.transcript_ids.txt").write_text("\n".join(transcript_ids_by_chrom[chrom]) + "\n")
    print(f"{n_rows_with_more_than_2_decimals:,} transcripts have a TPM with more than 2 decimals (rounded to 2)")
    marker.write_text(expected_marker_text)
    return n_not_in_gene_model


def load_chromosome_sample_tpm_array(work_dir, chrom, num_samples):
    """Returns ({transcript id: row}, (transcripts, samples) int32 array of hundredths of a TPM) for one chromosome, or
    ({}, empty array) when the TPM file has no transcript on it."""
    array_path = work_dir / f"{chrom}.int32.gz"
    if not array_path.exists():
        return {}, np.zeros((0, num_samples), dtype=np.int32)
    transcript_ids = (work_dir / f"{chrom}.transcript_ids.txt").read_text().split()
    with gzip.open(array_path, "rb") as f:
        array = np.frombuffer(f.read(), dtype=np.int32).reshape(len(transcript_ids), num_samples)
    return {t: i for i, t in enumerate(transcript_ids)}, array


def sum_rows(array, rows):
    """Returns the per-sample sum (int64) of these rows of the array; zeros for no rows."""
    if not rows:
        return np.zeros(array.shape[1], dtype=np.int64)
    return array[rows].sum(axis=0, dtype=np.int64)


def compute_tissue_medians_in_tpm(per_sample_hundredths, tissue_sample_slices):
    """Returns a (rows, tissues) array: each row's median (the usual one, averaging the two middle values) over each
    tissue's samples, in TPM.

    Args:
        per_sample_hundredths (numpy.ndarray): (rows, samples) values in hundredths of a TPM.
        tissue_sample_slices (list of slice): each tissue's samples.
    """
    return np.column_stack([np.median(per_sample_hundredths[:, s], axis=1) for s in tissue_sample_slices]) / 100


def choose_gene_for_pext(exon_level_tpm_by_gene_id):
    """Returns the gene id with the highest mean exon-level TPM across tissues; a tie goes to the lowest gene id."""
    return min(exon_level_tpm_by_gene_id, key=lambda g: (-float(np.mean(exon_level_tpm_by_gene_id[g])), g))


def compute_exonic_locus_values(exon_transcript_indices, transcripts, transcript_rows, array, tissue_sample_slices,
                                median_by_transcript_id, gene_total_by_gene_id, num_tissues):
    """Returns (gene name, exon-level TPM per tissue, pext per tissue with nan where undefined) for an exonic locus.

    Args:
        exon_transcript_indices (tuple): indices into transcripts of the transcripts with an exon overlapping the locus.
        transcripts (list): the gene model's transcripts.
        transcript_rows (dict): transcript id -> row in array (transcripts missing from the TPM file are absent).
        array (numpy.ndarray): the chromosome's per-sample values, in hundredths of a TPM.
        tissue_sample_slices (list of slice): each tissue's samples.
        median_by_transcript_id (dict): transcript id -> per-tissue lower median TPM, from step 1.
        gene_total_by_gene_id (dict): gene id -> the summed per-tissue medians of all its transcripts.
        num_tissues (int): the number of tissues.
    """
    exon_transcripts_by_gene_id = collections.defaultdict(list)
    for i in exon_transcript_indices:
        exon_transcripts_by_gene_id[transcripts[i]["gene_id"]].append(i)
    exon_level_tpm_by_gene_id = {}
    for gene_id, indices in exon_transcripts_by_gene_id.items():
        rows = [transcript_rows[transcripts[i]["transcript_id"]] for i in indices
                if transcripts[i]["transcript_id"] in transcript_rows]
        exon_level_tpm_by_gene_id[gene_id] = compute_tissue_medians_in_tpm(
            sum_rows(array, rows)[np.newaxis, :], tissue_sample_slices)[0]
    gene_id = choose_gene_for_pext(exon_level_tpm_by_gene_id)
    zeros = np.zeros(num_tissues)
    numerator = sum((median_by_transcript_id.get(transcripts[i]["transcript_id"], zeros)
                     for i in exon_transcripts_by_gene_id[gene_id]), zeros)
    pext = compute_expression_proportion(numerator, gene_total_by_gene_id.get(gene_id, zeros))
    return transcripts[exon_transcripts_by_gene_id[gene_id][0]]["gene_name"], exon_level_tpm_by_gene_id[gene_id], pext


def read_median_transcript_tpm_and_gene_totals(median_transcript_tpm_tsv, tissues):
    """Reads step 1's output. Returns ({transcript id: per-tissue medians}, {gene id: the summed medians of all its
    transcripts}), with the tissues in the given order."""
    medians = pd.read_csv(median_transcript_tpm_tsv, sep="\t")
    values = medians[tissues].to_numpy(dtype=np.float64)
    gene_totals = pd.DataFrame(values).groupby(medians["gene_id"].to_numpy()).sum()
    return dict(zip(medians["transcript_id"], values)), dict(zip(gene_totals.index, gene_totals.to_numpy()))


def format_comma_separated(values, format_value):
    """Joins values with commas, writing nan as an empty field."""
    return ",".join("" if np.isnan(v) else format_value(v) for v in values)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--transcript-tpm-tsv", required=True, help="GTEx's per-sample transcript TPM file")
    parser.add_argument("--sample-attributes-tsv", required=True, help="GTEx's sample attributes file")
    parser.add_argument("--median-transcript-tpm-tsv", required=True, help="Step 1's per-tissue transcript medians")
    parser.add_argument("--gencode-gtf", required=True, help="GENCODE v39 GTF (GTEx v10's gene model)")
    parser.add_argument("--catalog-bed", required=True, help="The catalog BED")
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--promoter-size-upstream-of-transcript-start", type=int, default=1000)
    parser.add_argument("--min-tpm-to-call-a-tissue-expressed", type=float, default=0.3)
    parser.add_argument("--min-samples-per-tissue", type=int, default=50)
    parser.add_argument("--column-name-prefix", default="GTExV10")
    parser.add_argument("--chromosomes", help="Comma-separated chromosomes to process (default: all), for a trial run")
    parser.add_argument("--work-dir", default="work_gtex_v10_per_chromosome_arrays")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()

    start_time = time.time()
    categories, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    category_names = [c["name"] for c in categories if any(
        t["category"] == c["name"] for t in tissues_by_source[GTEX_V10_SOURCE])]
    category_by_tissue = {t["tissue"]: t["category"] for t in tissues_by_source[GTEX_V10_SOURCE]}

    with gzip.open(args.transcript_tpm_tsv, "rt") as f:
        sample_ids = f.readline().rstrip("\n").split("\t")[2:]
    included_tissues, sample_columns_by_tissue, sample_count_by_tissue = select_gtex_tissues_and_samples(
        sample_ids, read_gtex_tissue_of_each_sample(args.sample_attributes_tsv), category_by_tissue,
        args.min_samples_per_tissue)
    kept_sample_columns = np.concatenate([sample_columns_by_tissue[t] for t in included_tissues])
    tissue_sample_slices = []
    for tissue in included_tissues:
        start = tissue_sample_slices[-1].stop if tissue_sample_slices else 0
        tissue_sample_slices.append(slice(start, start + sample_count_by_tissue[tissue]))
    print(f"{len(included_tissues)} tissues, {len(kept_sample_columns):,} samples")

    transcripts = parse_gencode_gtf_transcripts(args.gencode_gtf)
    print(f"Read {len(transcripts):,} transcripts from {args.gencode_gtf}")
    work_dir = Path(args.work_dir)
    n_not_in_gene_model = build_per_chromosome_sample_tpm_arrays(
        args.transcript_tpm_tsv, kept_sample_columns, {t["transcript_id"]: t["chrom"] for t in transcripts}, work_dir)
    if n_not_in_gene_model is not None:
        print(f"{n_not_in_gene_model:,} transcripts of the TPM file are not in the gene model and were left out")
    median_by_transcript_id, gene_total_by_gene_id = read_median_transcript_tpm_and_gene_totals(
        args.median_transcript_tpm_tsv, included_tissues)

    catalog_loci = read_catalog_loci_by_chromosome(args.catalog_bed)
    chromosomes = args.chromosomes.split(",") if args.chromosomes else list(catalog_loci)
    transcripts_by_chrom = collections.defaultdict(list)
    for i, t in enumerate(transcripts):
        transcripts_by_chrom[t["chrom"]].append(i)

    hundredths_strings = [format_hundredths(v) for v in range(NUM_PRECOMPUTED_HUNDREDTHS_STRINGS)]
    column_names = get_tissue_expression_column_names(args.column_name_prefix, category_names)
    output_dir = Path(args.output_dir)
    data_path = output_dir / f"{args.column_name_prefix}_TPM_in_each_sample_of_transcripts_spanning_each_catalog_locus.tsv.gz"
    row_index_path = Path(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz"))
    columns_path = output_dir / f"{args.column_name_prefix}_tissue_expression_columns_for_each_catalog_locus.tsv.gz"

    row_index_lines = []
    n_missing_transcripts_total = 0
    n_transcripts_total = 0
    count_distribution = collections.Counter()
    next_set_id = 1
    with open(data_path, "wb") as data_file, gzip.open(columns_path, "wt", compresslevel=6) as columns_file:
        row_byte_offset = write_gzip_member(data_file, "\t".join(["#transcript_set_id", "gene_names"] + included_tissues) + "\n")
        columns_file.write("\t".join(["LocusId"] + column_names) + "\n")
        for chrom in chromosomes:
            chrom_start_time = time.time()
            locus_ids, locus_starts, locus_ends = catalog_loci[chrom]
            transcript_rows, array = load_chromosome_sample_tpm_array(work_dir, chrom, len(kept_sample_columns))
            chrom_transcripts = transcripts_by_chrom.get(chrom, [])
            n_missing = sum(transcripts[i]["transcript_id"] not in transcript_rows for i in chrom_transcripts)
            n_missing_transcripts_total += n_missing
            n_transcripts_total += len(chrom_transcripts)

            transcript_sets = find_transcript_sets_of_loci(
                transcripts, chrom_transcripts, locus_starts, locus_ends, args.promoter_size_upstream_of_transcript_start)
            exons = [(s, e, i) for i in chrom_transcripts for s, e in transcripts[i]["exons"]]
            exon_transcript_sets = find_intervals_overlapping_each_locus(
                locus_starts, locus_ends, [s for s, _, _ in exons], [e for _, e, _ in exons], [i for _, _, i in exons])

            # Distinct transcript sets, in order of first appearance
            set_id_by_transcript_set = {}
            for transcript_set in transcript_sets:
                if transcript_set and transcript_set not in set_id_by_transcript_set:
                    set_id_by_transcript_set[transcript_set] = next_set_id
                    next_set_id += 1

            # Each set's data row and BigQuery columns
            row_location_by_set_id = {}
            columns_by_set_id = {}
            set_items = list(set_id_by_transcript_set.items())
            for batch_start in range(0, len(set_items), SETS_PER_BATCH):
                batch = set_items[batch_start:batch_start + SETS_PER_BATCH]
                sums = np.vstack([sum_rows(array, [transcript_rows[transcripts[i]["transcript_id"]] for i in s
                                                   if transcripts[i]["transcript_id"] in transcript_rows])
                                  for s, _ in batch])
                tissue_medians = compute_tissue_medians_in_tpm(sums, tissue_sample_slices)
                for (transcript_set, set_id), per_sample_sums, medians in zip(batch, sums, tissue_medians):
                    gene_names = ",".join(sorted({transcripts[i]["gene_name"] for i in transcript_set}))
                    sums_list = per_sample_sums.tolist()
                    tissue_fields = [",".join(hundredths_strings[v] if v < NUM_PRECOMPUTED_HUNDREDTHS_STRINGS
                                              else format_hundredths(v) for v in sums_list[s])
                                     for s in tissue_sample_slices]
                    row_length = write_gzip_member(data_file, "\t".join([str(set_id), gene_names] + tissue_fields) + "\n")
                    row_location_by_set_id[set_id] = (row_byte_offset, row_length)
                    row_byte_offset += row_length
                    value_by_category, codes, count = compute_tissue_category_columns(
                        dict(zip(included_tissues, medians)), category_by_tissue, categories,
                        args.min_tpm_to_call_a_tissue_expressed)
                    columns_by_set_id[set_id] = (format_tissue_category_columns(
                        value_by_category, codes, count, category_names), count)

            exonic_values_cache = {}
            for locus_id, start, end, transcript_set, exon_transcript_set in zip(
                    locus_ids, locus_starts.tolist(), locus_ends.tolist(), transcript_sets, exon_transcript_sets):
                if not transcript_set:
                    continue
                set_id = set_id_by_transcript_set[transcript_set]
                columns, count = columns_by_set_id[set_id]
                columns_file.write("\t".join([locus_id] + columns) + "\n")
                count_distribution[count] += 1
                pext_fields = ["", "", ""]
                if exon_transcript_set:
                    if exon_transcript_set not in exonic_values_cache:
                        gene_name, exon_level_tpm, pext = compute_exonic_locus_values(
                            exon_transcript_set, transcripts, transcript_rows, array, tissue_sample_slices,
                            median_by_transcript_id, gene_total_by_gene_id, len(included_tissues))
                        exonic_values_cache[exon_transcript_set] = [
                            gene_name,
                            format_comma_separated(exon_level_tpm, lambda v: format_number_for_tsv(round_to_4_significant_digits(v))),
                            format_comma_separated(pext, format_number_for_tsv)]
                    pext_fields = exonic_values_cache[exon_transcript_set]
                row_location = row_location_by_set_id[set_id]
                row_index_lines.append("\t".join(
                    [chrom.replace("chr", ""), str(start), str(end), locus_id, str(set_id), str(row_location[0]),
                     str(row_location[1])] + pext_fields))

            n_loci_with_set = sum(1 for s in transcript_sets if s)
            peak_memory_gb = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30
            print(f"{chrom}: {n_loci_with_set:,} of {len(locus_ids):,} loci in or near a transcript, "
                  f"{len(set_id_by_transcript_set):,} distinct transcript sets, {len(exonic_values_cache):,} distinct "
                  f"exonic transcript sets, {n_missing:,} of {len(chrom_transcripts):,} transcripts missing from the TPM "
                  f"file; {time.time() - chrom_start_time:.0f}s; data file now {row_byte_offset / 2**30:.2f} GiB; "
                  f"peak memory {peak_memory_gb:.1f} GiB", flush=True)
            del array

    fraction_missing = n_missing_transcripts_total / max(n_transcripts_total, 1)
    print(f"{n_missing_transcripts_total:,} of {n_transcripts_total:,} transcripts ({fraction_missing:.2%}) of the "
          f"processed chromosomes are missing from the TPM file and count as 0")
    if fraction_missing > MAX_FRACTION_OF_TRANSCRIPTS_MISSING_FROM_TPM_FILE:
        raise SystemExit(f"More than {MAX_FRACTION_OF_TRANSCRIPTS_MISSING_FROM_TPM_FILE:.0%} of the gene model's "
                         f"transcripts are missing from the TPM file, which points to mismatched transcript ids")

    header_lines = [
        f"##tissues={','.join(included_tissues)}",
        f"##tissue_sample_counts={','.join(str(sample_count_by_tissue[t]) for t in included_tissues)}",
        f"##transcript_region_upstream_extension_bp={args.promoter_size_upstream_of_transcript_start}",
        "#chrom\tstart_0based\tend\tLocusId\ttranscript_set_id\trow_byte_offset\trow_compressed_byte_length\t"
        "pext_gene_name\texon_level_TPM_by_tissue\tpext_by_tissue",
    ]
    write_bgzipped_and_tabix_indexed_row_index(row_index_lines, header_lines, row_index_path)
    print("Distribution of the number of expressed tissue categories:")
    for count in sorted(count_distribution):
        print(f"  {count:2d}: {count_distribution[count]:,}")
    print(f"Wrote {data_path} ({row_byte_offset / 2**30:.2f} GiB), {row_index_path} and {columns_path} in "
          f"{(time.time() - start_time) / 60:.1f} minutes")


if __name__ == "__main__":
    main()
