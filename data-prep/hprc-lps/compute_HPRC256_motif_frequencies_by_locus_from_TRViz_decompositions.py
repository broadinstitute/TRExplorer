"""Count the motifs in each HPRC256 locus's TRViz allele decompositions, weighted by each allele's haplotype count.

Input: the HPRC256 per-sample data file written by write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py
(see that script's docstring), with "##" header lines, then the column header line

    #chrom  start_0based  end_1based  LocusId  interval  vc  trid  per_sample_entries  unique_alleles

then one row per (LocusId, interval). Only the LocusId, interval, vc and unique_alleles columns are used. vc is
non-empty when the interval is a variation cluster interval rather than the LocusId's own interval.

unique_alleles is the TRViz allele_data string written by decompose_hprc_alleles.py: allele records joined by ";",
each either "sequence|composition|count|is_ref" or "sequence|composition|count|is_ref|skip_reason". composition is
the allele's pieces joined by ",", decomposed with only the LocusId's own motif (the part of the LocusId after its
third "-"), and count is the number of haplotypes that carry the allele. The field is empty when TRViz has no data
for the row.

Counting rules:
1. An allele record adds nothing when its count is 0, when it has a skip_reason (e.g. too_long,
   contains_invalid_bases, spanning_del), or when its composition is empty (e.g. "||391|0").
2. An allele's first piece, when the allele has more than one piece, and its last piece are left out when they are
   shorter than the LocusId's motif: they are partial copies where the interval cuts the repeat. In a variation
   cluster interval they are also left out when they are longer than the LocusId's motif, since TRViz adds the
   bases at each end that don't match the motif (flanking or neighboring repeat sequence) to the end pieces. Left
   out pieces are counted nowhere, neither as a motif row nor in "other". An allele with no piece left adds nothing,
   like rule 1.
3. Each remaining piece of a counted allele adds the allele's haplotype count to the row of the piece's motif, so a
   piece that occurs 4 times in an allele carried by 309 haplotypes adds 4 x 309.
4. With L the length of the LocusId's motif, a piece made only of A, C, G and T gets its own motif row (keyed by its
   exact sequence; rotations and reverse complements are not merged) when its length differs from L by at most
   0 bp if L <= 4, 1 bp if 5 <= L <= 9, 2 bp if 10 <= L <= 17, or, if L >= 18, (L + 5) // 10 bp (10% of L rounded
   half up), at least 3 and at most 20. Every other piece is counted in one row called "other".

Output: a gzipped TSV with columns

    LocusId  interval  HPRC256_MotifFrequencies  HPRC256_NumUniqueMotifs  HPRC256_NumHaplotypesCountedInMotifFrequencies

and one row per (LocusId, interval) with at least one counted piece, in input order. HPRC256_MotifFrequencies lists
the motif rows as "motif:count" joined by ",", sorted by count (largest first) and then by motif, followed by
"other:count" when other's count is above 0, e.g. "TG:1845,other:715". Only the motif rows with at least
MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW (0.15%, i.e. 0.2% or more when rounded to 0.1% as the website shows
percentages) of the row's counted pieces are listed, and at most the first MAX_MOTIF_ROWS_TO_WRITE (100) of them in
that order; the counts of the other motif rows are added to "other", so the counts in the string always add up to the
same total. (Long motifs can give thousands of motif rows at one locus, since each piece is keyed by its exact
sequence.) HPRC256_NumUniqueMotifs is the number of motif rows with at least that share, before the cap of 100, not
counting "other", so it can be larger than the number of motif rows in HPRC256_MotifFrequencies; the difference is how
many of those motifs "other" includes. HPRC256_NumHaplotypesCountedInMotifFrequencies is the
sum of the haplotype counts of the counted allele records (those that rules 1 and 2 don't skip), including alleles
whose pieces all go to "other".
The gzip header has mtime 0 and no file name, and the compression level is fixed, so with the same zlib library the
same input always gives the same bytes. The output is written to a ".partial" file next to it first, which replaces
the output only when every row has been written.

Usage:
    python3 compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py \\
        --per-sample-tsv HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz \\
        --output-tsv HPRC256_motif_frequencies_by_locus_and_interval.tsv.gz
"""

import argparse
import collections
import fractions
import gzip
import sys
import time
from pathlib import Path

DEFAULT_INPUT_DIR = Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19"

# The columns of the per-sample data file, as write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py
# writes them (its OUTPUT_COLUMNS).
PER_SAMPLE_TSV_COLUMNS = ["chrom", "start_0based", "end_1based", "LocusId", "interval", "vc", "trid",
                          "per_sample_entries", "unique_alleles"]
LOCUS_ID_COLUMN_INDEX = PER_SAMPLE_TSV_COLUMNS.index("LocusId")
INTERVAL_COLUMN_INDEX = PER_SAMPLE_TSV_COLUMNS.index("interval")
VARIATION_CLUSTER_COLUMN_INDEX = PER_SAMPLE_TSV_COLUMNS.index("vc")
UNIQUE_ALLELES_COLUMN_INDEX = PER_SAMPLE_TSV_COLUMNS.index("unique_alleles")

OUTPUT_COLUMNS = ["LocusId", "interval", "HPRC256_MotifFrequencies", "HPRC256_NumUniqueMotifs",
                  "HPRC256_NumHaplotypesCountedInMotifFrequencies"]

OTHER_MOTIF_ROW = "other"

# HPRC256_MotifFrequencies lists at most this many motif rows; the counts of the rest are added to "other".
MAX_MOTIF_ROWS_TO_WRITE = 100

# HPRC256_MotifFrequencies lists a motif row only if its pieces make up at least this share of the row's counted
# pieces, i.e. if its percentage, rounded to 0.1% as the website shows it, is at least 0.2%. The counts of the less
# common motif rows are added to "other".
MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW = fractions.Fraction(15, 10000)

ACGT_BASES = frozenset("ACGT")

EMPTY_COMPOSITION_SKIP_REASON = "empty composition"

ONLY_PARTIAL_END_PIECES_SKIP_REASON = "only partial end pieces"

PRINT_PROGRESS_EVERY_N_ROWS = 100_000

# zlib's default level. Set explicitly because gzip.GzipFile's default level differs between Python versions.
OUTPUT_GZIP_COMPRESSION_LEVEL = 6

# The end-of-run summary reports how many written rows are based on fewer haplotypes than this.
FEW_COUNTED_HAPLOTYPES_THRESHOLD = 10

# The largest number of bp a piece's length may differ from the LocusId's motif length for it to get its own motif row,
# reached at motifs of 195 bp or longer.
MAX_LENGTH_DIFFERENCE_FOR_A_PIECE_TO_GET_ITS_OWN_MOTIF_ROW = 20


def get_max_length_difference_for_a_piece_to_get_its_own_motif_row(catalog_motif_length):
    """Returns how many bp a piece's length may differ from the LocusId's motif length for the piece to get its own row.

    In HPRC256 assemblies, repeat units 2 bp longer or shorter than the motif are about as common as 1 bp ones for
    motifs of 10 bp or more, and the size of unit length differences grows with motif length, so the tolerance is about
    10% of the motif length for motifs of 18 bp or longer, capped so that long motifs don't admit fused or split pieces.

    Args:
        catalog_motif_length (int): length of the LocusId's motif.

    Returns:
        int: 0 for motifs up to 4 bp, 1 for 5 to 9 bp, 2 for 10 to 17 bp, and for 18 bp or longer 10% of the motif
            length rounded half up, at least 3 and at most MAX_LENGTH_DIFFERENCE_FOR_A_PIECE_TO_GET_ITS_OWN_MOTIF_ROW.
    """
    if catalog_motif_length <= 4:
        return 0
    if catalog_motif_length <= 9:
        return 1
    if catalog_motif_length <= 17:
        return 2
    return min(MAX_LENGTH_DIFFERENCE_FOR_A_PIECE_TO_GET_ITS_OWN_MOTIF_ROW, max(3, (catalog_motif_length + 5) // 10))


def get_motif_row_of_piece(piece, catalog_motif):
    """Returns the motif row that a decomposition piece is counted in.

    Args:
        piece (str): one piece of an allele's TRViz composition.
        catalog_motif (str): the LocusId's motif.

    Returns:
        str: the piece itself when it is made only of A, C, G and T and its length is close enough to the LocusId's
            motif length, else "other".
    """
    max_length_difference = get_max_length_difference_for_a_piece_to_get_its_own_motif_row(len(catalog_motif))
    if abs(len(piece) - len(catalog_motif)) <= max_length_difference and set(piece) <= ACGT_BASES:
        return piece
    return OTHER_MOTIF_ROW


def remove_partial_end_pieces(pieces, catalog_motif_length, is_variation_cluster_interval=False):
    """Returns an allele's pieces without the partial copies at its ends.

    The first piece is removed when there is more than one piece and it is shorter than the catalog motif, and the
    last piece when it is shorter than the catalog motif. This is the same rule as the prefix and suffix of
    str-analysis's filter_vcf_to_tandem_repeats.py genotype --add-motif-composition trviz.

    In a variation cluster interval, which also spans other repeats or non-repeat sequence next to the LocusId, TRViz
    adds the bases at each end that don't match the LocusId's motif to the first and last pieces as insertions. So
    there, end pieces are removed whenever their length differs from the catalog motif's, longer as well as shorter.

    Args:
        pieces (list): the allele's pieces, in order.
        catalog_motif_length (int): length of the LocusId's motif.
        is_variation_cluster_interval (bool): whether the allele is from a variation cluster interval rather than
            the LocusId's own interval.

    Returns:
        list: the pieces in between, possibly empty. For example, ["T", "GT", "GT", "G"] with a 2 bp motif gives
            ["GT", "GT"], and ["CC"] with a 3 bp motif gives []. In a variation cluster interval, ["GATGT", "GT",
            "GTC"] with a 2 bp motif gives ["GT"].
    """
    if is_variation_cluster_interval:
        is_removed_end_piece = lambda piece: len(piece) != catalog_motif_length
    else:
        is_removed_end_piece = lambda piece: len(piece) < catalog_motif_length
    first_kept_piece_index = 1 if len(pieces) > 1 and is_removed_end_piece(pieces[0]) else 0
    end_of_kept_pieces = len(pieces) - 1 if pieces and is_removed_end_piece(pieces[-1]) else len(pieces)
    return pieces[first_kept_piece_index:end_of_kept_pieces]


def count_motif_pieces_weighted_by_haplotype_count(allele_data, catalog_motif, is_variation_cluster_interval=False):
    """Counts the pieces of a row's allele decompositions by motif row, weighted by each allele's haplotype count.

    Args:
        allele_data (str): the row's unique_alleles value (the TRViz allele_data string), possibly empty.
        catalog_motif (str): the LocusId's motif.
        is_variation_cluster_interval (bool): whether the row is a variation cluster interval rather than the
            LocusId's own interval (see remove_partial_end_pieces).

    Returns:
        tuple: (collections.Counter of motif row to weighted piece count, the sum of the haplotype counts of the
            counted allele records (count above 0, no skip_reason, a non-empty composition and at least one piece
            left after remove_partial_end_pieces, including alleles whose pieces all go to "other"),
            collections.Counter of skip reason to the number of haplotypes in the allele records skipped for that
            reason). Skip reasons are the records' skip_reason values plus "empty composition" and "only partial end
            pieces". Allele records with count 0 are skipped without being tallied, since they hold no haplotypes.

    Raises:
        ValueError: if an allele record doesn't have 4 or 5 "|"-separated fields.
    """
    weighted_piece_count_by_motif_row = collections.Counter()
    counted_haplotype_count = 0
    skipped_haplotype_count_by_reason = collections.Counter()
    if not allele_data:
        return weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason

    weighted_count_by_piece = collections.Counter()
    for allele_record in allele_data.split(";"):
        fields = allele_record.split("|")
        if len(fields) not in (4, 5):
            raise ValueError(f"Allele record has {len(fields)} '|'-separated fields instead of 4 or 5: "
                             f"{allele_record[:200]}")
        composition = fields[1]
        haplotype_count = int(fields[2])
        if haplotype_count == 0:
            continue
        if len(fields) == 5 and fields[4]:
            skipped_haplotype_count_by_reason[fields[4]] += haplotype_count
            continue
        if not composition:
            skipped_haplotype_count_by_reason[EMPTY_COMPOSITION_SKIP_REASON] += haplotype_count
            continue
        counted_pieces = remove_partial_end_pieces(composition.split(","), len(catalog_motif),
                                                   is_variation_cluster_interval)
        if not counted_pieces:
            skipped_haplotype_count_by_reason[ONLY_PARTIAL_END_PIECES_SKIP_REASON] += haplotype_count
            continue
        counted_haplotype_count += haplotype_count
        for piece, occurrences_in_allele in collections.Counter(counted_pieces).items():
            weighted_count_by_piece[piece] += occurrences_in_allele * haplotype_count

    for piece, weighted_count in weighted_count_by_piece.items():
        weighted_piece_count_by_motif_row[get_motif_row_of_piece(piece, catalog_motif)] += weighted_count

    return weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason


def list_common_motif_rows_in_output_order(weighted_piece_count_by_motif_row):
    """Returns the motif rows (not "other") whose counts make up at least MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW
    of all of the row's counted pieces, as (motif, count) pairs sorted by count (largest first) and then by motif.

    Args:
        weighted_piece_count_by_motif_row (dict): motif row (a motif sequence or "other") to weighted piece count.
    """
    total_count = sum(weighted_piece_count_by_motif_row.values())
    return sorted(
        ((motif, count) for motif, count in weighted_piece_count_by_motif_row.items()
         if motif != OTHER_MOTIF_ROW and count > 0 and count >= MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW * total_count),
        key=lambda motif_and_count: (-motif_and_count[1], motif_and_count[0]))


def format_motif_frequencies_string(weighted_piece_count_by_motif_row, max_motif_rows_to_write=MAX_MOTIF_ROWS_TO_WRITE):
    """Formats the weighted piece counts as the HPRC256_MotifFrequencies string.

    Args:
        weighted_piece_count_by_motif_row (dict): motif row (a motif sequence or "other") to weighted piece count.
        max_motif_rows_to_write (int): how many motif rows to list at most. The counts of the motif rows after them
            in output order, and of the motif rows under MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW, are added to
            "other".

    Returns:
        str: "motif:count" entries joined by ",", sorted by count (largest first) and then by motif, followed by
            "other:count" when other's count is above 0, e.g. "TG:1845,other:715".
    """
    listed_motif_rows = list_common_motif_rows_in_output_order(weighted_piece_count_by_motif_row)[
        :max_motif_rows_to_write]
    entries = [f"{motif}:{count}" for motif, count in listed_motif_rows]
    other_count = sum(weighted_piece_count_by_motif_row.values()) - sum(count for _, count in listed_motif_rows)
    if other_count > 0:
        entries.append(f"{OTHER_MOTIF_ROW}:{other_count}")
    return ",".join(entries)


def count_motif_rows_without_other(weighted_piece_count_by_motif_row):
    """Returns the number of motif rows with at least MIN_SHARE_OF_COUNTED_PIECES_FOR_A_MOTIF_ROW of the counted
    pieces, not counting "other": the motif rows that HPRC256_MotifFrequencies lists, before MAX_MOTIF_ROWS_TO_WRITE."""
    return len(list_common_motif_rows_in_output_order(weighted_piece_count_by_motif_row))


def get_motif_of_locus_id(locus_id):
    """Returns the motif part of a LocusId like "4-93448788-93448861-CCCTT" (the part after its third "-").

    Raises:
        ValueError: if the LocusId has fewer than 4 "-"-separated parts.
    """
    locus_id_parts = locus_id.split("-", 3)
    if len(locus_id_parts) != 4:
        raise ValueError(f"LocusId {locus_id} doesn't have the form chrom-start-end-motif")
    return locus_id_parts[3]


def skip_header_lines_and_check_column_names(per_sample_tsv_file, per_sample_tsv_path):
    """Reads the "##" header lines and the column header line, and exits if the columns aren't the expected ones.

    Args:
        per_sample_tsv_file (file): the per-sample data file, opened in text mode and not yet read.
        per_sample_tsv_path (Path): its path, for the error message.
    """
    line = per_sample_tsv_file.readline()
    while line.startswith("##"):
        line = per_sample_tsv_file.readline()
    expected_column_header_line = "#" + "\t".join(PER_SAMPLE_TSV_COLUMNS)
    if line.rstrip("\n") != expected_column_header_line:
        sys.exit(f"ERROR: {per_sample_tsv_path} column header line is\n    {line.rstrip()[:500]}\nbut this script "
                 f"expects\n    {expected_column_header_line}")


def write_motif_frequencies_by_locus_and_interval(per_sample_tsv_path, output_tsv_path):
    """Reads the per-sample data file and writes the motif frequencies of each (LocusId, interval) to a gzipped TSV.

    Args:
        per_sample_tsv_path (Path): the gzipped per-sample data file.
        output_tsv_path (Path): the gzipped TSV to write.

    Returns:
        dict: summary counts with keys rows_read, rows_with_empty_unique_alleles, rows_written,
            rows_written_with_few_counted_haplotypes (fewer than FEW_COUNTED_HAPLOTYPES_THRESHOLD),
            rows_written_with_more_motif_rows_than_the_cap (more than MAX_MOTIF_ROWS_TO_WRITE),
            largest_motif_row_count (before the cap), largest_motif_row_count_locus_id,
            largest_motif_row_count_interval, rows_with_unique_alleles_but_no_counted_pieces, counted_haplotype_count,
            skipped_haplotype_count_by_reason (a Counter), largest_motif_frequencies_string_length,
            largest_motif_frequencies_string_locus_id, largest_motif_frequencies_string_interval and
            total_motif_frequencies_string_length.
    """
    start_time = time.time()
    summary = {
        "rows_read": 0,
        "rows_with_empty_unique_alleles": 0,
        "rows_written": 0,
        "rows_written_with_few_counted_haplotypes": 0,
        "rows_written_with_more_motif_rows_than_the_cap": 0,
        "largest_motif_row_count": 0,
        "largest_motif_row_count_locus_id": "",
        "largest_motif_row_count_interval": "",
        "rows_with_unique_alleles_but_no_counted_pieces": 0,
        "counted_haplotype_count": 0,
        "skipped_haplotype_count_by_reason": collections.Counter(),
        "largest_motif_frequencies_string_length": 0,
        "largest_motif_frequencies_string_locus_id": "",
        "largest_motif_frequencies_string_interval": "",
        "total_motif_frequencies_string_length": 0,
    }
    # The rows go to a temporary file next to the output, which replaces the output only after every row is written,
    # so a failed run never leaves an empty or partial output behind and never replaces an earlier one.
    partial_output_tsv_path = output_tsv_path.with_name(output_tsv_path.name + ".partial")
    with gzip.open(per_sample_tsv_path, "rt") as per_sample_tsv_file:
        skip_header_lines_and_check_column_names(per_sample_tsv_file, per_sample_tsv_path)
        try:
            # The output's gzip header gets mtime 0 and no file name, and the compression level is fixed, so its
            # bytes depend only on the input.
            with open(partial_output_tsv_path, "wb") as raw_output_file, gzip.GzipFile(
                    filename="", mode="wb", fileobj=raw_output_file, mtime=0,
                    compresslevel=OUTPUT_GZIP_COMPRESSION_LEVEL) as output_tsv_file:
                output_tsv_file.write(("\t".join(OUTPUT_COLUMNS) + "\n").encode())
                for line in per_sample_tsv_file:
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) != len(PER_SAMPLE_TSV_COLUMNS):
                        raise ValueError(f"Data row {summary['rows_read'] + 1:,d} of {per_sample_tsv_path} has "
                                         f"{len(fields)} columns instead of {len(PER_SAMPLE_TSV_COLUMNS)}: {line[:200]}")
                    summary["rows_read"] += 1
                    if summary["rows_read"] % PRINT_PROGRESS_EVERY_N_ROWS == 0:
                        print(f"Read {summary['rows_read']:,d} rows and wrote {summary['rows_written']:,d} in "
                              f"{time.time() - start_time:,.0f} seconds (at {fields[LOCUS_ID_COLUMN_INDEX]})",
                              flush=True)

                    locus_id = fields[LOCUS_ID_COLUMN_INDEX]
                    interval = fields[INTERVAL_COLUMN_INDEX]
                    allele_data = fields[UNIQUE_ALLELES_COLUMN_INDEX]
                    if not allele_data:
                        summary["rows_with_empty_unique_alleles"] += 1
                        continue

                    weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason = \
                        count_motif_pieces_weighted_by_haplotype_count(
                            allele_data, get_motif_of_locus_id(locus_id),
                            is_variation_cluster_interval=bool(fields[VARIATION_CLUSTER_COLUMN_INDEX]))
                    summary["counted_haplotype_count"] += counted_haplotype_count
                    summary["skipped_haplotype_count_by_reason"].update(skipped_haplotype_count_by_reason)
                    if not weighted_piece_count_by_motif_row:
                        summary["rows_with_unique_alleles_but_no_counted_pieces"] += 1
                        continue

                    motif_frequencies_string = format_motif_frequencies_string(weighted_piece_count_by_motif_row)
                    motif_row_count = count_motif_rows_without_other(weighted_piece_count_by_motif_row)
                    output_tsv_file.write((f"{locus_id}\t{interval}\t{motif_frequencies_string}\t{motif_row_count}\t"
                                           f"{counted_haplotype_count}\n").encode())
                    summary["rows_written"] += 1
                    if counted_haplotype_count < FEW_COUNTED_HAPLOTYPES_THRESHOLD:
                        summary["rows_written_with_few_counted_haplotypes"] += 1
                    if motif_row_count > MAX_MOTIF_ROWS_TO_WRITE:
                        summary["rows_written_with_more_motif_rows_than_the_cap"] += 1
                    # The first written row sets the largest count even when it is 0 (all of its pieces in "other")
                    if motif_row_count > summary["largest_motif_row_count"] or summary["rows_written"] == 1:
                        summary["largest_motif_row_count"] = motif_row_count
                        summary["largest_motif_row_count_locus_id"] = locus_id
                        summary["largest_motif_row_count_interval"] = interval
                    summary["total_motif_frequencies_string_length"] += len(motif_frequencies_string)
                    if len(motif_frequencies_string) > summary["largest_motif_frequencies_string_length"]:
                        summary["largest_motif_frequencies_string_length"] = len(motif_frequencies_string)
                        summary["largest_motif_frequencies_string_locus_id"] = locus_id
                        summary["largest_motif_frequencies_string_interval"] = interval
        except BaseException:
            partial_output_tsv_path.unlink(missing_ok=True)
            raise

    partial_output_tsv_path.replace(output_tsv_path)
    return summary


def print_summary(summary, output_tsv_path, elapsed_seconds):
    """Prints the summary counts returned by write_motif_frequencies_by_locus_and_interval."""
    print(f"Wrote {output_tsv_path}")
    print(f"Rows read: {summary['rows_read']:,d}")
    print(f"Rows with empty unique_alleles: {summary['rows_with_empty_unique_alleles']:,d}")
    print(f"Rows written: {summary['rows_written']:,d}")
    print(f"Rows written with fewer than {FEW_COUNTED_HAPLOTYPES_THRESHOLD} counted haplotypes: "
          f"{summary['rows_written_with_few_counted_haplotypes']:,d}")
    print(f"Rows written with more than {MAX_MOTIF_ROWS_TO_WRITE} motif rows (the rest added to other): "
          f"{summary['rows_written_with_more_motif_rows_than_the_cap']:,d}")
    print(f"Largest HPRC256_NumUniqueMotifs (before the cap): {summary['largest_motif_row_count']:,d}, at "
          f"{summary['largest_motif_row_count_locus_id']} {summary['largest_motif_row_count_interval']}")
    print(f"Rows with unique_alleles but no counted pieces (not written): "
          f"{summary['rows_with_unique_alleles_but_no_counted_pieces']:,d}")
    print(f"Haplotypes counted (summed over rows): {summary['counted_haplotype_count']:,d}")
    print("Haplotypes skipped (summed over rows), by reason:")
    for reason, haplotype_count in sorted(summary["skipped_haplotype_count_by_reason"].items()):
        print(f"    {reason}: {haplotype_count:,d}")
    print(f"Largest HPRC256_MotifFrequencies string: {summary['largest_motif_frequencies_string_length']:,d} "
          f"characters, at {summary['largest_motif_frequencies_string_locus_id']} "
          f"{summary['largest_motif_frequencies_string_interval']}")
    print(f"Total length of all HPRC256_MotifFrequencies strings: "
          f"{summary['total_motif_frequencies_string_length']:,d} characters")
    print(f"Elapsed time: {elapsed_seconds:,.0f} seconds ({elapsed_seconds / 60:,.1f} minutes)")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--per-sample-tsv", type=Path,
                        default=DEFAULT_INPUT_DIR / "HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz",
                        help="The gzipped HPRC256 per-sample data file written by "
                             "write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py")
    parser.add_argument("--output-tsv", type=Path,
                        default=DEFAULT_INPUT_DIR / "HPRC256_motif_frequencies_by_locus_and_interval.tsv.gz",
                        help="The gzipped TSV to write")
    args = parser.parse_args()

    start_time = time.time()
    summary = write_motif_frequencies_by_locus_and_interval(args.per_sample_tsv, args.output_tsv)
    print_summary(summary, args.output_tsv, time.time() - start_time)


if __name__ == "__main__":
    main()
