"""Step 5 of the tissue expression pipeline (see README.md): the same metric as step 3, from ENCODE's own per-transcript
TPM tables of its human tissue total RNA-seq experiments (step 4's manifest), on ENCODE's gene model, GENCODE v29.

For each distinct transcript set (the transcripts whose span, extended --promoter-size-upstream-of-transcript-start bp
upstream of their start, overlaps a locus), each replicate's value is the summed TPM of the set's transcripts. An
experiment's value is the mean of its replicates; a tissue group's value is the median of its experiments; a category's
value is the highest of its tissue groups (embryonic or postnatal), rounded to 4 significant digits, and a category is
listed as expressed when that is at least --min-tpm-to-call-a-tissue-expressed. A transcript missing from a table
counts as 0.

The TPM tables (about 30 MB each) are downloaded one at a time from ENCODE's public Amazon bucket into --work-dir,
checked against their md5, reduced to the per-set sums (kept as a small .npy file named after the transcript sets, so an
interrupted run resumes where it stopped), and deleted. Values are written rounded to 4 significant digits, with at most
4 decimal places.

Outputs, in --output-dir:
  ENCODE_total_RNA_TPM_in_each_experiment_of_transcripts_spanning_each_catalog_locus.tsv.gz: the lookup service's data
      file. A header gzip member, then one gzip member per distinct transcript set: its id, the names of the genes
      counted, and its value in each experiment, in the order of the row index header's ##experiments line.
  ... .row_offsets.tsv.gz (+ .tbi): the row index, one line per locus that has a transcript set: chrom (without chr),
      start, end, LocusId, set id, and the byte offset and length of the set's row in the data file. Its header lists
      the experiments, each experiment's tissue group and donors.
  ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz: LocusId and the BigQuery columns
      (get_tissue_expression_column_names, named after --column-name-prefix), for every locus that has a transcript set.

Usage:
    python3 compute_encode_tpm_of_transcripts_spanning_catalog_loci.py \
        --manifest-tsv ENCODE_total_RNA_seq_tissue_files_manifest.tsv \
        --gencode-gtf downloads/gencode.v29.annotation.gtf.gz \
        --catalog-bed TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.bed.gz \
        [--gtex-columns-tsv GTExV10_tissue_expression_columns_for_each_catalog_locus.tsv.gz]
"""

import argparse
import collections
import gzip
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse

from transcripts_spanning_loci_utils import ENCODE_TOTAL_RNA_SOURCE, compute_tissue_category_columns, \
    download_and_check_md5, find_transcript_sets_of_loci, format_number_for_tsv, format_tissue_category_columns, \
    get_tissue_expression_column_names, parse_gencode_gtf_transcripts, read_catalog_loci_by_chromosome, read_manifest, \
    read_tissue_to_tissue_category_tsv, round_to_4_significant_digits, write_bgzipped_and_tabix_indexed_row_index, \
    write_gzip_member

MAX_FRACTION_OF_TRANSCRIPTS_MISSING_FROM_TPM_TABLE = 0.01


def compute_transcript_set_sums_of_one_table(tpm_table_path, transcript_index_by_id, set_membership_matrix):
    """Returns (per-set summed TPM as float32, number of gene model transcripts missing from the table).

    Args:
        tpm_table_path (Path): an RSEM transcript quantification table (transcript_id and TPM columns).
        transcript_index_by_id (dict): gene model transcript id -> its column in set_membership_matrix.
        set_membership_matrix (scipy.sparse.csr_matrix): (sets, transcripts), 1 where the set has the transcript.
    """
    table = pd.read_csv(tpm_table_path, sep="\t", usecols=["transcript_id", "TPM"], dtype={"transcript_id": str})
    tpm = np.zeros(len(transcript_index_by_id))
    columns = table["transcript_id"].map(transcript_index_by_id)
    found = columns.notna().to_numpy()
    tpm[columns[found].astype(int).to_numpy()] = table["TPM"].to_numpy()[found]
    return (set_membership_matrix @ tpm).astype(np.float32), len(transcript_index_by_id) - int(found.sum())


def compute_tissue_group_values(experiment_values, experiments, tissue_group_of_experiment, tissue_groups):
    """Returns a (sets, tissue groups) array: the median, over each tissue group's experiments, of experiment_values,
    a (sets, experiments) array whose columns follow experiments."""
    return np.column_stack([
        np.median(experiment_values[:, [i for i, e in enumerate(experiments) if tissue_group_of_experiment[e] == g]], axis=1)
        for g in tissue_groups])


def count_category_calls_resting_on_one_experiment(group_values, tissue_groups, category_by_tissue_group,
                                                    experiment_count_by_tissue_group, min_tpm):
    """Returns (expressed category calls, how many of them have only tissue groups with a single experiment at or
    above the cutoff), over all transcript sets (rows of group_values)."""
    n_calls = n_single = 0
    rounded = np.vectorize(round_to_4_significant_digits)(group_values) >= min_tpm
    for category in sorted(set(category_by_tissue_group.values()) - {""}):
        columns = [i for i, g in enumerate(tissue_groups) if category_by_tissue_group[g] == category]
        single = [i for i in columns if experiment_count_by_tissue_group[tissue_groups[i]] == 1]
        multi = [i for i in columns if i not in single]
        called = rounded[:, columns].any(axis=1)
        n_calls += int(called.sum())
        n_single += int((called & ~rounded[:, multi].any(axis=1)).sum()) if multi else int(called.sum())
    return n_calls, n_single


def print_agreement_with_gtex(encode_columns_path, gtex_columns_path, encode_prefix, category_names, min_tpm):
    """Prints, for each category that both sources have, how often they agree on whether a locus is expressed
    (value at least min_tpm), over the loci that have values in both."""
    encode = pd.read_csv(encode_columns_path, sep="\t", index_col="LocusId")
    gtex = pd.read_csv(gtex_columns_path, sep="\t", index_col="LocusId")
    shared_loci = encode.index.intersection(gtex.index)
    print(f"Agreement with GTEx at {min_tpm} TPM over the {len(shared_loci):,} loci that have values in both:")
    for name in category_names:
        gtex_column = f"GTExV10_{name}_TranscriptsSpanningLocusTPM"
        if gtex_column not in gtex.columns:
            continue
        agree = (encode.loc[shared_loci, f"{encode_prefix}_{name}_TranscriptsSpanningLocusTPM"] >= min_tpm) == (
            gtex.loc[shared_loci, gtex_column] >= min_tpm)
        print(f"  {name}: {agree.mean():.1%}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest-tsv", required=True, help="Step 4's manifest")
    parser.add_argument("--gencode-gtf", required=True, help="GENCODE v29 GTF (ENCODE's gene model)")
    parser.add_argument("--catalog-bed", required=True, help="The catalog BED")
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--promoter-size-upstream-of-transcript-start", type=int, default=1000)
    parser.add_argument("--min-tpm-to-call-a-tissue-expressed", type=float, default=0.3)
    parser.add_argument("--column-name-prefix", default="ENCODETotalRNA")
    parser.add_argument("--gtex-columns-tsv", help="Step 3's BigQuery table, to print how often the sources agree")
    parser.add_argument("--work-dir", default="work_encode_tpm_tables")
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()

    categories, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    category_by_tissue_group = {t["tissue"]: t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]}
    category_names = [c["name"] for c in categories if c["name"] in set(category_by_tissue_group.values())]
    manifest = read_manifest(args.manifest_tsv)
    experiments = list(dict.fromkeys(r["experiment"] for r in manifest))
    tissue_group_of_experiment = {r["experiment"]: r["tissue_group"] for r in manifest}
    tissue_groups = list(dict.fromkeys(tissue_group_of_experiment[e] for e in experiments))
    unknown = set(tissue_groups) - set(category_by_tissue_group)
    if unknown:
        raise SystemExit(f"Tissue groups missing from {args.tissue_to_tissue_category_tsv}: {sorted(unknown)}")
    donors_of_experiment = collections.defaultdict(set)
    for r in manifest:
        donors_of_experiment[r["experiment"]].update(r["donor"].split(","))
    print(f"{len(manifest)} replicates of {len(experiments)} experiments in {len(tissue_groups)} tissue groups")

    # The distinct transcript sets of the loci, in order of first appearance
    transcripts = parse_gencode_gtf_transcripts(args.gencode_gtf)
    print(f"Read {len(transcripts):,} transcripts from {args.gencode_gtf}")
    transcripts_by_chrom = collections.defaultdict(list)
    for i, t in enumerate(transcripts):
        transcripts_by_chrom[t["chrom"]].append(i)
    catalog_loci = read_catalog_loci_by_chromosome(args.catalog_bed)
    set_index_by_transcript_set = {}
    set_index_of_each_locus_by_chrom = {}
    for chrom, (locus_ids, locus_starts, locus_ends) in catalog_loci.items():
        set_indices = []
        for transcript_set in find_transcript_sets_of_loci(
                transcripts, transcripts_by_chrom.get(chrom, []), locus_starts, locus_ends,
                args.promoter_size_upstream_of_transcript_start):
            if transcript_set and transcript_set not in set_index_by_transcript_set:
                set_index_by_transcript_set[transcript_set] = len(set_index_by_transcript_set)
            set_indices.append(set_index_by_transcript_set[transcript_set] if transcript_set else None)
        set_index_of_each_locus_by_chrom[chrom] = set_indices
    transcript_sets = list(set_index_by_transcript_set)
    print(f"{len(transcript_sets):,} distinct transcript sets")
    set_membership_matrix = scipy.sparse.csr_matrix(
        (np.ones(sum(len(s) for s in transcript_sets)),
         ([i for i, s in enumerate(transcript_sets) for _ in s], [t for s in transcript_sets for t in s])),
        shape=(len(transcript_sets), len(transcripts)))
    transcript_index_by_id = {t["transcript_id"]: i for i, t in enumerate(transcripts)}

    # Each replicate's per-set sums, then each experiment's mean. The saved sums are named after the transcript sets
    # they follow, so sums saved for another catalog, gene model or upstream extension are never reused.
    transcript_sets_fingerprint = hashlib.md5(repr(
        [[transcripts[i]["transcript_id"] for i in s] for s in transcript_sets]).encode()).hexdigest()[:12]
    work_dir = Path(args.work_dir)
    work_dir.mkdir(parents=True, exist_ok=True)
    sums_of_each_replicate_by_experiment = collections.defaultdict(list)
    for n, r in enumerate(manifest, start=1):
        sums_path = work_dir / f"{r['tpm_table_accession']}.transcript_set_tpm_sums.{transcript_sets_fingerprint}.npy"
        if not sums_path.exists():
            table_path = work_dir / f"{r['tpm_table_accession']}.tsv"
            download_and_check_md5(r["tpm_table_url"], r["tpm_table_md5"], table_path)
            sums, n_missing = compute_transcript_set_sums_of_one_table(table_path, transcript_index_by_id, set_membership_matrix)
            if n_missing > MAX_FRACTION_OF_TRANSCRIPTS_MISSING_FROM_TPM_TABLE * len(transcripts):
                raise SystemExit(f"{n_missing:,} of {len(transcripts):,} gene model transcripts are missing from "
                                 f"{r['tpm_table_accession']}, which points to mismatched transcript ids")
            np.save(sums_path, sums)
            table_path.unlink()
            print(f"{n}/{len(manifest)} {r['tpm_table_accession']} ({r['tissue_group']}): {n_missing:,} gene model "
                  f"transcripts missing from the table", flush=True)
        sums_of_each_replicate_by_experiment[r["experiment"]].append(np.load(sums_path))
    experiment_values = np.column_stack([np.mean(sums_of_each_replicate_by_experiment[e], axis=0) for e in experiments])
    group_values = compute_tissue_group_values(experiment_values, experiments, tissue_group_of_experiment, tissue_groups)

    # The lookup service's files and the BigQuery table
    output_dir = Path(args.output_dir)
    data_path = output_dir / "ENCODE_total_RNA_TPM_in_each_experiment_of_transcripts_spanning_each_catalog_locus.tsv.gz"
    row_index_path = Path(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz"))
    columns_path = output_dir / "ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz"
    column_names = get_tissue_expression_column_names(args.column_name_prefix, category_names)
    row_location_of_each_set = []
    columns_of_each_set = []
    count_distribution = collections.Counter()
    with open(data_path, "wb") as data_file:
        row_byte_offset = write_gzip_member(data_file, "\t".join(["#transcript_set_id", "gene_names"] + experiments) + "\n")
        for set_index, (transcript_set, values, group_row) in enumerate(zip(transcript_sets, experiment_values, group_values)):
            gene_names = ",".join(sorted({transcripts[i]["gene_name"] for i in transcript_set}))
            row_length = write_gzip_member(data_file, "\t".join(
                [str(set_index + 1), gene_names] + [format_number_for_tsv(round_to_4_significant_digits(v)) for v in values]) + "\n")
            row_location_of_each_set.append((row_byte_offset, row_length))
            row_byte_offset += row_length
            value_by_category, codes, count = compute_tissue_category_columns(
                dict(zip(tissue_groups, group_row)), category_by_tissue_group, categories,
                args.min_tpm_to_call_a_tissue_expressed)
            columns_of_each_set.append((format_tissue_category_columns(value_by_category, codes, count, category_names), count))

    row_index_lines = []
    with gzip.open(columns_path, "wt", compresslevel=6) as columns_file:
        columns_file.write("\t".join(["LocusId"] + column_names) + "\n")
        for chrom, (locus_ids, locus_starts, locus_ends) in catalog_loci.items():
            for locus_id, start, end, set_index in zip(
                    locus_ids, locus_starts.tolist(), locus_ends.tolist(), set_index_of_each_locus_by_chrom[chrom]):
                if set_index is None:
                    continue
                columns, count = columns_of_each_set[set_index]
                columns_file.write("\t".join([locus_id] + columns) + "\n")
                count_distribution[count] += 1
                offset, length = row_location_of_each_set[set_index]
                row_index_lines.append("\t".join([chrom.replace("chr", ""), str(start), str(end), locus_id,
                                                  str(set_index + 1), str(offset), str(length)]))
    write_bgzipped_and_tabix_indexed_row_index(row_index_lines, [
        f"##experiments={','.join(experiments)}",
        f"##experiment_tissue_groups={'|'.join(tissue_group_of_experiment[e] for e in experiments)}",
        f"##experiment_donors={'|'.join(','.join(sorted(donors_of_experiment[e])) for e in experiments)}",
        f"##transcript_region_upstream_extension_bp={args.promoter_size_upstream_of_transcript_start}",
        "#chrom\tstart_0based\tend\tLocusId\ttranscript_set_id\trow_byte_offset\trow_compressed_byte_length",
    ], row_index_path)

    print("Distribution of the number of expressed tissue categories:")
    for count in sorted(count_distribution):
        print(f"  {count:2d}: {count_distribution[count]:,}")
    experiment_count_by_tissue_group = collections.Counter(tissue_group_of_experiment.values())
    n_calls, n_single = count_category_calls_resting_on_one_experiment(
        group_values, tissue_groups, category_by_tissue_group, experiment_count_by_tissue_group,
        args.min_tpm_to_call_a_tissue_expressed)
    print(f"Of {n_calls:,} expressed (transcript set, category) calls, {n_single:,} ({n_single / max(n_calls, 1):.1%}) "
          f"rest only on tissue groups with a single experiment")
    if args.gtex_columns_tsv:
        print_agreement_with_gtex(columns_path, args.gtex_columns_tsv, args.column_name_prefix, category_names,
                                  args.min_tpm_to_call_a_tissue_expressed)
    print(f"Wrote {data_path} ({row_byte_offset / 2**20:.0f} MiB), {row_index_path} and {columns_path}")


if __name__ == "__main__":
    main()
