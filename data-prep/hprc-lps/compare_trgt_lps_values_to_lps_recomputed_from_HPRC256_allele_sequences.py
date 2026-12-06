"""Compare each HPRC256 allele's trgt-lps value with the longest pure segment recomputed from its allele sequence.

The HPRC256 per-sample data file (write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py) holds, for each
(LocusId, interval) row, every sample's trgt-lps cell (the LPS of each allele, in genotype order) and the row id of
each allele's sequence among the row's unique allele sequences. This script recomputes each allele's LPS from its
sequence as the largest number of consecutive copies of the LocusId's motif (the rule of
longest_pure_segment_utils.compute_longest_pure_segment_repeat_count, which HPRC256_ReferenceLPSRepeatCount falls back
to), both from
the sequence as stored (without the VCF record's padding base) and with the padding base from the reference genome put
back in front, since trgt-lps reads the VCF alleles with that base. trgt-lps gives most alleles this count, but not all:
it joins two long runs across a small interruption, leaves out a copy followed by an extra base, and counts some short
runs as 0. The script counts how often, and by how much, the stored trgt-lps value differs from each.

Outputs (with --output-prefix PREFIX):
    PREFIX.summary.tsv: counts of sample alleles by difference (stored trgt-lps value minus recomputed LPS), overall
        and by motif length and record type (standalone record or variation cluster record)
    PREFIX.row_counts.tsv: the other counts: rows by record type, rows with an allele whose trgt-lps value differs
        from the LPS recomputed with the padding base, rows without allele sequences, and skipped samples and alleles
    PREFIX.reference_alleles.tsv: for each row where some sample carries the reference allele, the trgt-lps value of
        those alleles and the LPS recomputed from the reference allele sequence
    PREFIX.examples.tsv: up to --num-examples-per-difference sample alleles for each difference

and --reference-allele-trgt-lps-values-tsv (by default the file the loaders read for a run over every row of the
default input, else a file next to the other outputs): the (LocusId, interval) rows where the trgt-lps value of the
samples that carry the reference allele differs from the LPS recomputed from the reference allele sequence (without
the padding base), with both values, after lines naming the per-sample data file and its size. The catalog loader and
add_or_update_hprc256_reference_lps_and_methylation_interval_columns_in_catalog_table.py use these values for
HPRC256_ReferenceLPSRepeatCount (see bigquery_loader_utils.compute_hprc256_reference_lps_repeat_count), so that the
LPS histograms mark the reference allele where its carriers' bar is. They refuse to run when the file was built from
another per-sample data file, so rerun this script whenever the HPRC256 data is regenerated.

Usage:
    python3 compare_trgt_lps_values_to_lps_recomputed_from_HPRC256_allele_sequences.py \\
        --output-prefix ../hprc-lps_2026-05-19/trgt_lps_vs_recomputed_lps/all_rows
"""

import argparse
import collections
import gzip
import multiprocessing
import pathlib
import sys
import zlib

import pyfaidx

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "bigquery-proxy"))
from bigquery_loader_utils import describe_hprc256_per_sample_data_tsv  # noqa: E402
from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count  # noqa: E402

DEFAULT_PER_SAMPLE_DATA_TSV = (pathlib.Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19" /
                               "HPRC256_per_sample_values_and_allele_sequences_by_locus.tsv.gz")
DEFAULT_REFERENCE_ALLELE_TRGT_LPS_VALUES_TSV = (
    pathlib.Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19" /
    "HPRC256_reference_allele_trgt_lps_values_that_differ_from_the_strict_lps.tsv.gz")

# Differences outside this range are counted at its ends
MIN_DIFFERENCE_TO_TALLY = -5
MAX_DIFFERENCE_TO_TALLY = 10

# Each worker's open data file and reference genome, set by initialize_worker
WORKER_STATE = {}


def describe_motif_length(motif_length):
    """Returns the motif length group that the summary reports, e.g. "3" or "7-12"."""
    if motif_length <= 6:
        return str(motif_length)
    return "7-12" if motif_length <= 12 else "13+"


def clip_difference(difference):
    return max(MIN_DIFFERENCE_TO_TALLY, min(MAX_DIFFERENCE_TO_TALLY, difference))


def describe_tallied_difference(clipped_difference):
    """Returns how the summary labels a clipped difference: e.g. "-1", or "<=-5" and ">=10" for the ends."""
    if clipped_difference == MIN_DIFFERENCE_TO_TALLY:
        return f"<={MIN_DIFFERENCE_TO_TALLY}"
    if clipped_difference == MAX_DIFFERENCE_TO_TALLY:
        return f">={MAX_DIFFERENCE_TO_TALLY}"
    return str(clipped_difference)


def initialize_worker(per_sample_data_tsv, reference_fasta):
    WORKER_STATE["data_file"] = open(per_sample_data_tsv, "rb")
    WORKER_STATE["reference"] = pyfaidx.Fasta(reference_fasta, one_based_attributes=False, as_raw=True)


def compare_row(line, reference, num_examples_per_difference, examples):
    """Returns the tallies of one (LocusId, interval) row of the per-sample data file (see compare_rows)."""
    chrom, start, end, locus_id, interval, vc, trid, per_sample_entries, unique_alleles = line.rstrip("\n").split("\t")
    tallies = collections.Counter()
    if not unique_alleles:
        tallies["rows_without_allele_sequences"] += 1
        return tallies, None
    motif = locus_id.split("-")[3].upper()
    # The VCF record's POS is the 1-based position of its padding base, which comes before the interval's sequence
    padding_base = reference[f"chr{chrom}"][int(start) - 1].upper()
    record_type = "variation cluster" if vc else "standalone"
    motif_length_group = describe_motif_length(len(motif))
    allele_records = [allele_record.split("|") for allele_record in unique_alleles.split(";")]
    recomputed_lps_by_row_id = {}

    def recompute_lps(row_id):
        if row_id not in recomputed_lps_by_row_id:
            sequence = allele_records[row_id][0].upper()
            recomputed_lps_by_row_id[row_id] = (
                compute_longest_pure_segment_repeat_count(sequence, motif),
                compute_longest_pure_segment_repeat_count(padding_base + sequence, motif))
        return recomputed_lps_by_row_id[row_id]

    reference_allele_row_ids = {row_id for row_id, fields in enumerate(allele_records) if len(fields) > 3 and fields[3] == "1"}
    trgt_lps_values_of_reference_alleles = collections.Counter()
    row_has_a_difference = False
    for entry in per_sample_entries.split(";"):
        fields = entry.split("|")
        lps_cell, row_ids_cell = fields[3], fields[5]
        if not lps_cell or not row_ids_cell or lps_cell == "." or row_ids_cell == ".":
            continue
        lps_values, row_ids = lps_cell.split(","), row_ids_cell.split(",")
        if len(lps_values) != len(row_ids):
            tallies["samples_with_different_numbers_of_lps_values_and_allele_sequences"] += 1
            continue
        for lps_value, row_id in zip(lps_values, row_ids):
            if lps_value == "." or row_id == ".":
                continue
            row_id = int(row_id)
            if len(allele_records[row_id]) > 4 and allele_records[row_id][4] == "spanning_del":
                tallies["spanning_deletion_alleles"] += 1
                continue
            trgt_lps_value = int(lps_value)
            lps_without_padding_base, lps_with_padding_base = recompute_lps(row_id)
            difference_without_padding_base = trgt_lps_value - lps_without_padding_base
            difference_with_padding_base = trgt_lps_value - lps_with_padding_base
            for group in ("all", f"motif length {motif_length_group}", record_type):
                tallies[("without padding base", group, clip_difference(difference_without_padding_base))] += 1
                tallies[("with padding base", group, clip_difference(difference_with_padding_base))] += 1
            if difference_with_padding_base != 0:
                row_has_a_difference = True
                example_key = clip_difference(difference_with_padding_base)
                if len(examples[example_key]) < num_examples_per_difference:
                    sequence = allele_records[row_id][0]
                    examples[example_key].append((difference_with_padding_base, locus_id, interval, fields[0],
                                                  trgt_lps_value, lps_without_padding_base, lps_with_padding_base,
                                                  padding_base, len(sequence), sequence[:300]))
            if row_id in reference_allele_row_ids:
                trgt_lps_values_of_reference_alleles[trgt_lps_value] += 1
    tallies["rows_compared"] += 1
    if row_has_a_difference:
        tallies[("rows with an allele that differs with the padding base", record_type)] += 1
    tallies[("rows", record_type)] += 1
    reference_allele_row = None
    if trgt_lps_values_of_reference_alleles:
        # trgt-lps gives every copy of the same sequence the same value, so its value is the reference allele's LPS
        if len(trgt_lps_values_of_reference_alleles) > 1:
            raise ValueError(f"The samples that carry the reference allele of {locus_id} at {interval} have different "
                             f"trgt-lps values: {dict(trgt_lps_values_of_reference_alleles)}")
        (trgt_lps_value_of_reference_allele, num_reference_alleles), = trgt_lps_values_of_reference_alleles.items()
        reference_row_id = min(reference_allele_row_ids)
        lps_without_padding_base, lps_with_padding_base = recompute_lps(reference_row_id)
        reference_allele_row = (locus_id, interval, record_type, len(allele_records[reference_row_id][0]),
                                lps_without_padding_base, lps_with_padding_base, trgt_lps_value_of_reference_allele,
                                num_reference_alleles)
    return tallies, reference_allele_row


def compare_rows(task):
    """Compares the rows at the given (byte offset, compressed length) pairs of the data file, and returns their tallies,
    their reference allele rows (see compare_row) and up to num_examples_per_difference examples per difference."""
    row_locations, num_examples_per_difference = task
    data_file, reference = WORKER_STATE["data_file"], WORKER_STATE["reference"]
    tallies = collections.Counter()
    reference_allele_rows = []
    examples = collections.defaultdict(list)
    for row_byte_offset, row_compressed_byte_length in row_locations:
        data_file.seek(row_byte_offset)
        line = zlib.decompress(data_file.read(row_compressed_byte_length), 31).decode()
        row_tallies, reference_allele_row = compare_row(line, reference, num_examples_per_difference, examples)
        tallies.update(row_tallies)
        if reference_allele_row:
            reference_allele_rows.append(reference_allele_row)
    return tallies, reference_allele_rows, examples


def read_row_locations(row_offsets_tsv, max_rows):
    """Returns the (row byte offset, compressed byte length) of every row of the data file, from its row index."""
    row_locations = []
    with gzip.open(row_offsets_tsv, "rt") as row_offsets_file:
        for line in row_offsets_file:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            row_locations.append((int(fields[5]), int(fields[6])))
            if max_rows and len(row_locations) >= max_rows:
                break
    # Ordered by position in the data file, so each worker reads forward
    return sorted(row_locations)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--per-sample-data-tsv", default=str(DEFAULT_PER_SAMPLE_DATA_TSV))
    parser.add_argument("--reference-fasta", default="~/hg38.fa", help="hg38 reference genome FASTA, indexed")
    parser.add_argument("--output-prefix", required=True)
    parser.add_argument("--reference-allele-trgt-lps-values-tsv",
                        help="Where to write the reference allele trgt-lps values that differ from the strict LPS "
                             f"(default: {DEFAULT_REFERENCE_ALLELE_TRGT_LPS_VALUES_TSV} for a run over every row of the "
                             "default --per-sample-data-tsv, else PREFIX.reference_allele_trgt_lps_values.tsv.gz)")
    parser.add_argument("--num-workers", type=int, default=6)
    parser.add_argument("--num-examples-per-difference", type=int, default=20)
    parser.add_argument("--max-rows", type=int, help="Only compare this many rows (for testing)")
    args = parser.parse_args()

    # Only a run over every row of the whole-genome input writes the file that the catalog loaders read by default, so
    # that a test run or a run on a regional file doesn't replace it
    is_whole_genome_run = not args.max_rows and (
        pathlib.Path(args.per_sample_data_tsv).resolve() == DEFAULT_PER_SAMPLE_DATA_TSV.resolve())
    reference_allele_trgt_lps_values_tsv = args.reference_allele_trgt_lps_values_tsv or (
        str(DEFAULT_REFERENCE_ALLELE_TRGT_LPS_VALUES_TSV) if is_whole_genome_run
        else f"{args.output_prefix}.reference_allele_trgt_lps_values.tsv.gz")
    row_offsets_tsv = args.per_sample_data_tsv.replace(".tsv.gz", ".row_offsets.tsv.gz")
    row_locations = read_row_locations(row_offsets_tsv, args.max_rows)
    print(f"Comparing {len(row_locations):,d} rows of {args.per_sample_data_tsv} using {args.num_workers} workers", flush=True)
    num_rows_per_task = 2_000
    tasks = [(row_locations[i:i + num_rows_per_task], args.num_examples_per_difference)
             for i in range(0, len(row_locations), num_rows_per_task)]

    tallies = collections.Counter()
    reference_allele_rows = []
    examples = collections.defaultdict(list)
    with multiprocessing.Pool(args.num_workers, initializer=initialize_worker,
                              initargs=(args.per_sample_data_tsv, str(pathlib.Path(args.reference_fasta).expanduser()))) as pool:
        for task_number, (task_tallies, task_reference_allele_rows, task_examples) in enumerate(
                # In task order, so that the examples kept are the first ones in the file on every run
                pool.imap(compare_rows, tasks), start=1):
            tallies.update(task_tallies)
            reference_allele_rows.extend(task_reference_allele_rows)
            for difference, difference_examples in task_examples.items():
                examples[difference].extend(difference_examples[:args.num_examples_per_difference - len(examples[difference])])
            if task_number % 100 == 0 or task_number == len(tasks):
                print(f"  {task_number:,d} of {len(tasks):,d} tasks done", flush=True)

    output_prefix = pathlib.Path(args.output_prefix)
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    with open(f"{output_prefix}.summary.tsv", "w") as summary_file:
        summary_file.write("comparison\tgroup\tdifference\tnum_sample_alleles\n")
        for comparison, group, difference in sorted(key for key in tallies if isinstance(key, tuple) and len(key) == 3):
            summary_file.write(f"{comparison}\t{group}\t{describe_tallied_difference(difference)}\t"
                               f"{tallies[(comparison, group, difference)]}\n")
    with open(f"{output_prefix}.row_counts.tsv", "w") as row_counts_file:
        row_counts_file.write("count\tvalue\n")
        for key in sorted((key for key in tallies if not (isinstance(key, tuple) and len(key) == 3)), key=str):
            row_counts_file.write(f"{key if isinstance(key, str) else ' / '.join(key)}\t{tallies[key]}\n")
    with open(f"{output_prefix}.reference_alleles.tsv", "w") as reference_alleles_file:
        reference_alleles_file.write("LocusId\tinterval\trecord_type\treference_allele_length\t"
                                     "lps_without_padding_base\tlps_with_padding_base\ttrgt_lps_value_of_reference_allele\t"
                                     "num_sample_alleles_that_are_the_reference_allele\n")
        for reference_allele_row in sorted(reference_allele_rows):
            reference_alleles_file.write("\t".join(map(str, reference_allele_row)) + "\n")
    with gzip.open(reference_allele_trgt_lps_values_tsv, "wt") as reference_allele_trgt_lps_values_file:
        # The loaders check these lines against the per-sample data file of the HPRC256 data they load
        reference_allele_trgt_lps_values_file.write(
            "".join(f"{line}\n" for line in describe_hprc256_per_sample_data_tsv(args.per_sample_data_tsv)))
        reference_allele_trgt_lps_values_file.write(
            "LocusId\tinterval\treference_allele_strict_lps\treference_allele_trgt_lps\n")
        num_reference_alleles_written = 0
        for locus_id, interval, _, _, lps_without_padding_base, _, trgt_lps_value, _ in sorted(reference_allele_rows):
            if trgt_lps_value != lps_without_padding_base:
                reference_allele_trgt_lps_values_file.write(
                    f"{locus_id}\t{interval}\t{lps_without_padding_base}\t{trgt_lps_value}\n")
                num_reference_alleles_written += 1
    print(f"Wrote {num_reference_alleles_written:,d} of {len(reference_allele_rows):,d} reference alleles, whose trgt-lps "
          f"value differs from the strict LPS, to {reference_allele_trgt_lps_values_tsv}")
    with open(f"{output_prefix}.examples.tsv", "w") as examples_file:
        examples_file.write("difference_with_padding_base\tLocusId\tinterval\tsample_code\ttrgt_lps_value\t"
                            "lps_without_padding_base\tlps_with_padding_base\tpadding_base\tallele_length\t"
                            "allele_sequence_first_300bp\n")
        for difference in sorted(examples):
            for example in examples[difference]:
                examples_file.write("\t".join(map(str, example)) + "\n")
    print(f"Wrote {output_prefix}.summary.tsv, .row_counts.tsv, .reference_alleles.tsv and .examples.tsv")


if __name__ == "__main__":
    main()
