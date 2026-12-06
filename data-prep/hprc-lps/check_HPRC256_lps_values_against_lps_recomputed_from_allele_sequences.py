"""Check each HPRC256 allele's stored LPS value against the longest pure segment recomputed from its allele sequence.

The HPRC256 per-sample data file (write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py) holds, for each
(LocusId, interval) row, every sample's lps cell (the LPS of each allele, in genotype order, copied from the LPS table
that run_strict_lps_on_HPRC256_TRGT_vcf.sh writes) and the row id of each allele's sequence among the row's unique
allele sequences. This script recomputes each allele's LPS from its sequence as the largest number of consecutive
copies of the LocusId's motif (longest_pure_segment_utils.compute_longest_pure_segment_repeat_count, the count that
strict-lps makes), both from the sequence as stored (without the VCF record's padding base, which strict-lps also
leaves out) and with the padding base from the reference genome put back in front, which shows where that base would
add a copy. It counts how often, and by how much, the stored value differs from each, and exits with an error when a
stored value differs from the LPS recomputed without the padding base.

Outputs (with --output-prefix PREFIX):
    PREFIX.summary.tsv: counts of sample alleles by difference (stored LPS value minus recomputed LPS), overall and by
        motif length and record type (standalone record or variation cluster record)
    PREFIX.row_counts.tsv: the other counts: rows by record type, rows with an allele whose stored value differs from
        the LPS recomputed without the padding base, rows without allele sequences, and skipped samples and alleles
    PREFIX.reference_alleles.tsv: for each row where some sample carries the reference allele, the stored LPS value of
        those alleles and the LPS recomputed from the reference allele sequence. The catalog's
        HPRC256_ReferenceLPSRepeatCount is counted from the reference genome without the padding base
        (bigquery_loader_utils.compute_reference_lps_repeat_count_in_interval), so it marks the carriers' bar on the
        LPS histograms when the two values here are equal.
    PREFIX.examples.tsv: up to --num-examples-per-difference sample alleles for each difference from the LPS
        recomputed without the padding base

Usage:
    python3 check_HPRC256_lps_values_against_lps_recomputed_from_allele_sequences.py \\
        --output-prefix ../hprc-lps_2026-05-19/strict_lps_vs_recomputed_lps/all_rows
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
from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count  # noqa: E402

DEFAULT_PER_SAMPLE_DATA_TSV = (pathlib.Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19" /
                               "HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz")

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
    stored_lps_values_of_reference_alleles = collections.Counter()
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
            stored_lps_value = int(lps_value)
            lps_without_padding_base, lps_with_padding_base = recompute_lps(row_id)
            difference_without_padding_base = stored_lps_value - lps_without_padding_base
            difference_with_padding_base = stored_lps_value - lps_with_padding_base
            for group in ("all", f"motif length {motif_length_group}", record_type):
                tallies[("without padding base", group, clip_difference(difference_without_padding_base))] += 1
                tallies[("with padding base", group, clip_difference(difference_with_padding_base))] += 1
            if difference_without_padding_base != 0:
                tallies["sample_alleles_that_differ_without_padding_base"] += 1
                row_has_a_difference = True
                example_key = clip_difference(difference_without_padding_base)
                if len(examples[example_key]) < num_examples_per_difference:
                    sequence = allele_records[row_id][0]
                    examples[example_key].append((difference_without_padding_base, locus_id, interval, fields[0],
                                                  stored_lps_value, lps_without_padding_base, lps_with_padding_base,
                                                  padding_base, len(sequence), sequence[:300]))
            if row_id in reference_allele_row_ids:
                stored_lps_values_of_reference_alleles[stored_lps_value] += 1
    tallies["rows_compared"] += 1
    if row_has_a_difference:
        tallies[("rows with an allele that differs without the padding base", record_type)] += 1
    tallies[("rows", record_type)] += 1
    reference_allele_row = None
    if stored_lps_values_of_reference_alleles:
        # The LPS of an allele depends only on its sequence, so every copy of the reference allele has the same value
        if len(stored_lps_values_of_reference_alleles) > 1:
            raise ValueError(f"The samples that carry the reference allele of {locus_id} at {interval} have different "
                             f"LPS values: {dict(stored_lps_values_of_reference_alleles)}")
        (stored_lps_value_of_reference_allele, num_reference_alleles), = stored_lps_values_of_reference_alleles.items()
        reference_row_id = min(reference_allele_row_ids)
        lps_without_padding_base, lps_with_padding_base = recompute_lps(reference_row_id)
        reference_allele_row = (locus_id, interval, record_type, len(allele_records[reference_row_id][0]),
                                lps_without_padding_base, lps_with_padding_base, stored_lps_value_of_reference_allele,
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
    parser.add_argument("--num-workers", type=int, default=6)
    parser.add_argument("--num-examples-per-difference", type=int, default=20)
    parser.add_argument("--max-rows", type=int, help="Only compare this many rows (for testing)")
    args = parser.parse_args()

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
                                     "lps_without_padding_base\tlps_with_padding_base\t"
                                     "stored_lps_value_of_reference_allele\t"
                                     "num_sample_alleles_that_are_the_reference_allele\n")
        for reference_allele_row in sorted(reference_allele_rows):
            reference_alleles_file.write("\t".join(map(str, reference_allele_row)) + "\n")
    with open(f"{output_prefix}.examples.tsv", "w") as examples_file:
        examples_file.write("difference_without_padding_base\tLocusId\tinterval\tsample_code\tstored_lps_value\t"
                            "lps_without_padding_base\tlps_with_padding_base\tpadding_base\tallele_length\t"
                            "allele_sequence_first_300bp\n")
        for difference in sorted(examples):
            for example in examples[difference]:
                examples_file.write("\t".join(map(str, example)) + "\n")
    print(f"Wrote {output_prefix}.summary.tsv, .row_counts.tsv, .reference_alleles.tsv and .examples.tsv")

    num_reference_alleles_that_differ = sum(
        stored_lps_value != lps_without_padding_base
        for _, _, _, _, lps_without_padding_base, _, stored_lps_value, _ in reference_allele_rows)
    print(f"{num_reference_alleles_that_differ:,d} of the {len(reference_allele_rows):,d} reference alleles have a "
          f"stored LPS value that differs from the LPS recomputed from their sequence")
    num_sample_alleles_compared = sum(n for key, n in tallies.items()
                                      if isinstance(key, tuple) and key[:2] == ("without padding base", "all"))
    num_sample_alleles_that_differ = tallies["sample_alleles_that_differ_without_padding_base"]
    print(f"{num_sample_alleles_that_differ:,d} of the {num_sample_alleles_compared:,d} sample alleles have a stored "
          f"LPS value that differs from the LPS recomputed from their sequence")
    if num_sample_alleles_that_differ or num_reference_alleles_that_differ:
        sys.exit("ERROR: some stored LPS values differ from the LPS recomputed from the allele sequences")


if __name__ == "__main__":
    main()
