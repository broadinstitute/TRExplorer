"""Shared code of the tissue expression scripts (see README.md): the tissue to category file, GENCODE transcript models,
the transcripts whose span (extended upstream of their start) overlaps each catalog locus, the per-category values,
list and count that go into BigQuery, pext, and the lookup service's file format.
"""

import collections
import gzip
import hashlib
import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

# The source column values in tissue_to_tissue_category.tsv
TISSUE_CATEGORY_SOURCE = "TissueCategory"
GTEX_V10_SOURCE = "GTExV10"
ENCODE_TOTAL_RNA_SOURCE = "ENCODETotalRNA"

DOWNLOAD_ATTEMPTS = 4


def read_manifest(manifest_tsv):
    """Returns the ENCODE manifest's rows (one per replicate) as dicts, sorted by tissue group, experiment and
    replicate."""
    rows = pd.read_csv(manifest_tsv, sep="\t", dtype=str, keep_default_na=False).to_dict("records")
    return sorted(rows, key=lambda r: (r["tissue_group"].lower(), r["experiment"], r["replicate"]))


def download_and_check_md5(url, md5, output_path):
    """Downloads url to output_path, retrying with longer waits, and checks its md5. Raises if every attempt fails."""
    for attempt in range(DOWNLOAD_ATTEMPTS):
        try:
            temporary_path = Path(str(output_path) + ".tmp")
            urllib.request.urlretrieve(url, temporary_path)
            md5_of_download = hashlib.md5()
            with open(temporary_path, "rb") as f:
                for chunk in iter(lambda: f.read(2**24), b""):
                    md5_of_download.update(chunk)
            if md5_of_download.hexdigest() != md5:
                raise ValueError(f"md5 of {url} differs from the manifest's {md5}")
            temporary_path.rename(output_path)
            return
        except Exception as e:
            if attempt == DOWNLOAD_ATTEMPTS - 1:
                raise
            print(f"Download of {url} failed ({e}); retrying in {10 * 2 ** attempt}s", flush=True)
            time.sleep(10 * 2 ** attempt)


def read_tissue_to_tissue_category_tsv(path):
    """Reads tissue_to_tissue_category.tsv.

    Args:
        path (str or Path): the file. Its TissueCategory lines list the categories in their fixed order, each with its
            2-letter code and the color of its ENCODE plot points. Its other lines give, for each tissue of a source
            (GTExV10 or ENCODETotalRNA), its display name, its category and code (both empty for a tissue that feeds no
            column) and, for GTEx tissues, the GTEx portal's display color.

    Returns:
        tuple: (categories, tissues_by_source), where categories is a list of dicts with keys name, code and color, in
            the fixed category order, and tissues_by_source maps a source to a list of dicts with keys tissue,
            display_name, category (or "") and color, in file order.
    """
    categories = []
    tissues_by_source = collections.defaultdict(list)
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        for line in f:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            if row["source"] == TISSUE_CATEGORY_SOURCE:
                categories.append({"name": row["tissue_category"], "code": row["tissue_category_code"],
                                   "color": row["display_color"]})
            else:
                tissues_by_source[row["source"]].append({
                    "tissue": row["tissue"], "display_name": row["tissue_display_name"],
                    "category": row["tissue_category"], "color": row["display_color"]})

    codes = [c["code"] for c in categories]
    if len(set(codes)) != len(codes) or not all(len(c) == 2 and c.isalpha() and c.isupper() for c in codes):
        raise ValueError(f"{path}: every category code must be 2 capital letters and unique: {codes}")
    category_names = {c["name"] for c in categories}
    for source, tissues in tissues_by_source.items():
        unknown = {t["category"] for t in tissues} - category_names - {""}
        if unknown:
            raise ValueError(f"{path}: {source} tissues name unknown categories: {unknown}")
        names = [t["tissue"] for t in tissues]
        if len(set(names)) != len(names):
            raise ValueError(f"{path}: {source} lists a tissue more than once")
    return categories, dict(tissues_by_source)


def convert_gtex_tissue_name_to_gnomad_style(gtex_tissue_name):
    """Converts a GTEx tissue name (the SMTSD sample attribute) to the form in gnomAD's pext file header, for example
    "Brain - Anterior cingulate cortex (BA24)" to "Brain_Anteriorcingulatecortex_BA24".
    """
    return gtex_tissue_name.replace("-", "_").replace("(", "_").replace(")", "").replace(" ", "")


def compute_lower_median(values, axis=-1):
    """Returns the lower median along an axis: for an even number of values, the lower of the two middle ones. This is
    how Hail's hl.median works, so gnomAD's pext uses it.
    """
    values = np.asarray(values)
    k = (values.shape[axis] - 1) // 2
    return np.take(np.partition(values, k, axis=axis), k, axis=axis)


def parse_gencode_gtf_transcripts(gtf_path):
    """Reads the transcripts of a GENCODE GTF.

    Args:
        gtf_path (str or Path): the GTF, which can be gzipped.

    Returns:
        list: one dict per transcript, in file order, with keys transcript_id, gene_id, gene_name, transcript_type,
            chrom, strand, start_0based, end, exons and coding_sequence_intervals. The last two are lists of 0-based
            half-open (start, end) intervals sorted by start. Ids keep their version, as in GTEx's and ENCODE's tables.
    """
    transcripts = {}
    opener = gzip.open if str(gtf_path).endswith("gz") else open
    with opener(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            feature_type = fields[2]
            if feature_type not in ("transcript", "exon", "CDS"):
                continue
            attributes = dict(
                item.strip().split(" ", 1) for item in fields[8].split(";") if item.strip() and " " in item.strip())
            transcript_id = attributes["transcript_id"].strip('"')
            start_0based, end = int(fields[3]) - 1, int(fields[4])
            if feature_type == "transcript":
                transcripts[transcript_id] = {
                    "transcript_id": transcript_id,
                    "gene_id": attributes["gene_id"].strip('"'),
                    "gene_name": attributes["gene_name"].strip('"'),
                    "transcript_type": attributes["transcript_type"].strip('"'),
                    "chrom": fields[0],
                    "strand": fields[6],
                    "start_0based": start_0based,
                    "end": end,
                    "exons": [],
                    "coding_sequence_intervals": [],
                }
            elif feature_type == "exon":
                transcripts[transcript_id]["exons"].append((start_0based, end))
            else:
                transcripts[transcript_id]["coding_sequence_intervals"].append((start_0based, end))

    for transcript in transcripts.values():
        transcript["exons"].sort()
        transcript["coding_sequence_intervals"].sort()
    return list(transcripts.values())


def compute_transcript_region_with_upstream_extension(transcript, upstream_size):
    """Returns the 0-based half-open (start, end) of a transcript's span, extended upstream_size bp upstream of its
    start: before its start on the plus strand, after its end on the minus strand.
    """
    if transcript["strand"] == "+":
        return max(0, transcript["start_0based"] - upstream_size), transcript["end"]
    return transcript["start_0based"], transcript["end"] + upstream_size


def find_intervals_overlapping_each_locus(locus_starts, locus_ends, interval_starts, interval_ends, interval_labels):
    """Finds, for each locus, the labels of the intervals that overlap it by at least 1 bp. All on one chromosome.

    The intervals' starts and ends cut the chromosome into pieces in which the set of overlapping intervals is the
    same, so each locus's labels are the union of those of the few pieces it touches.

    Args:
        locus_starts (sequence of int): 0-based locus starts.
        locus_ends (sequence of int): locus ends (exclusive).
        interval_starts (sequence of int): 0-based interval starts.
        interval_ends (sequence of int): interval ends (exclusive).
        interval_labels (sequence): the label of each interval (for example a transcript index).

    Returns:
        list: for each locus, the sorted tuple of the distinct labels of the intervals that overlap it.
    """
    starts_at = collections.defaultdict(list)
    ends_at = collections.defaultdict(list)
    for start, end, label in zip(interval_starts, interval_ends, interval_labels):
        if end > start:
            starts_at[start].append(label)
            ends_at[end].append(label)
    breakpoints = np.array(sorted(set(starts_at) | set(ends_at)), dtype=np.int64)

    # labels_of_piece[i] holds the labels that cover [breakpoints[i], breakpoints[i + 1]). A label counts once per
    # interval that covers the piece, since one label (eg. a transcript) can have several intervals (its exons).
    labels_of_piece = []
    label_counts = collections.Counter()
    for position in breakpoints:
        for label in ends_at.get(position, ()):
            label_counts[label] -= 1
            if label_counts[label] == 0:
                del label_counts[label]
        for label in starts_at.get(position, ()):
            label_counts[label] += 1
        labels_of_piece.append(tuple(sorted(label_counts)))

    locus_starts = np.asarray(locus_starts, dtype=np.int64)
    locus_ends = np.asarray(locus_ends, dtype=np.int64)
    first_pieces = np.searchsorted(breakpoints, locus_starts, side="right") - 1
    last_pieces = np.searchsorted(breakpoints, locus_ends, side="left") - 1
    result = []
    for first_piece, last_piece in zip(first_pieces.tolist(), last_pieces.tolist()):
        first_piece = max(first_piece, 0)
        if last_piece < first_piece:
            result.append(())
        elif first_piece == last_piece:
            result.append(labels_of_piece[first_piece])
        else:
            result.append(tuple(sorted(set().union(*labels_of_piece[first_piece:last_piece + 1]))))
    return result


def find_transcript_sets_of_loci(transcripts, transcript_indices, locus_starts, locus_ends, upstream_size):
    """Returns, for each locus on one chromosome, the sorted tuple of the indices (into transcripts) of the transcripts
    whose span, extended upstream_size bp upstream of their start, overlaps the locus by at least 1 bp.

    Args:
        transcripts (list): the gene model's transcripts, from parse_gencode_gtf_transcripts.
        transcript_indices (list): the indices of the transcripts on this chromosome.
        locus_starts (sequence of int): 0-based locus starts.
        locus_ends (sequence of int): locus ends.
        upstream_size (int): the upstream extension.
    """
    regions = [compute_transcript_region_with_upstream_extension(transcripts[i], upstream_size) for i in transcript_indices]
    return find_intervals_overlapping_each_locus(
        locus_starts, locus_ends, [s for s, _ in regions], [e for _, e in regions], transcript_indices)


def round_to_4_significant_digits(value):
    """Rounds a number to 4 significant digits, for example 0.29996 to 0.3."""
    return float(f"{value:.4g}")


def format_number_for_tsv(value):
    """Formats a number without trailing zeros or exponent, for example 0.3 as "0.3" and 1234.0 as "1234"."""
    text = f"{value:.4f}".rstrip("0").rstrip(".")
    return "0" if text == "-0" else text


def compute_tissue_category_columns(value_by_tissue, category_by_tissue, categories, min_tpm_to_call_expressed):
    """Computes the BigQuery columns of one locus from its value in each tissue.

    Args:
        value_by_tissue (dict): tissue -> the locus's value in that tissue (a median TPM).
        category_by_tissue (dict): tissue -> its category name, or "" for a tissue that feeds no column.
        categories (list): the categories in their fixed order, as dicts with keys name and code.
        min_tpm_to_call_expressed (float): the cutoff, applied to the rounded value.

    Returns:
        tuple: (value_by_category, expressed_category_codes, num_expressed_categories). value_by_category maps each
            category that has at least one tissue in value_by_tissue to the highest of its tissues' values, rounded to
            4 significant digits. expressed_category_codes lists the codes of the categories whose value is at least the
            cutoff, each followed by a colon, in the fixed order (for example "BR:NE:"), and num_expressed_categories is
            how many there are.
    """
    value_by_category = {}
    for tissue, value in value_by_tissue.items():
        category = category_by_tissue[tissue]
        if category:
            value_by_category[category] = max(value_by_category.get(category, value), value)
    value_by_category = {c: round_to_4_significant_digits(v) for c, v in value_by_category.items()}
    expressed_codes = [c["code"] for c in categories
                       if c["name"] in value_by_category and value_by_category[c["name"]] >= min_tpm_to_call_expressed]
    return value_by_category, "".join(f"{code}:" for code in expressed_codes), len(expressed_codes)


def get_tissue_expression_column_names(column_name_prefix, category_names):
    """Returns the names of the BigQuery columns of one source, in file order: the list of codes, the count, then one
    number column per category, for example GTExV10_ExpressedTissueCategoryCodes,
    GTExV10_NumExpressedTissueCategories, GTExV10_Brain_TranscriptsSpanningLocusTPM, ...
    """
    return [f"{column_name_prefix}_ExpressedTissueCategoryCodes", f"{column_name_prefix}_NumExpressedTissueCategories"] + [
        f"{column_name_prefix}_{name}_TranscriptsSpanningLocusTPM" for name in category_names]


def format_tissue_category_columns(value_by_category, expressed_category_codes, num_expressed_categories,
                                   category_names):
    """Returns the values of get_tissue_expression_column_names's columns as TSV fields, in the same order. A category
    with no tissue in the source gets an empty field."""
    return [expressed_category_codes, str(num_expressed_categories)] + [
        format_number_for_tsv(value_by_category[name]) if name in value_by_category else "" for name in category_names]


def compute_expression_proportion(numerator_tpm, denominator_tpm):
    """Returns pext as a numpy array: the share of a gene's expression (denominator_tpm, the sum over all its transcripts)
    that is in the given transcripts (numerator_tpm), or nan where the gene's total is 0."""
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.asarray(denominator_tpm) == 0, np.nan, np.asarray(numerator_tpm) / denominator_tpm)


def write_gzip_member(output_file, text):
    """Writes text as its own gzip member (mtime 0, so the same text always gives the same bytes) and returns the
    member's length in bytes."""
    member = gzip.compress(text.encode("utf-8"), compresslevel=6, mtime=0)
    output_file.write(member)
    return len(member)


def write_bgzipped_and_tabix_indexed_row_index(lines, header_lines, output_path):
    """Writes the lookup service's row index: header lines, then lines that start with chrom, 0-based start and end,
    sorted by start, end and the whole line within each chromosome (chromosomes in the order they first appear),
    bgzipped and indexed with tabix as a BED file.

    Args:
        lines (list of str): the index lines, without newlines; the first three fields are chrom, start and end.
        header_lines (list of str): header lines, each starting with #.
        output_path (str or Path): where to write the bgzipped file, ending in .gz; the .tbi goes next to it.
    """
    chrom_order = {}
    for line in lines:
        chrom_order.setdefault(line.split("\t", 1)[0], len(chrom_order))

    def sort_key(line):
        chrom, start, end = line.split("\t", 3)[:3]
        return chrom_order[chrom], int(start), int(end), line

    output_path = Path(output_path)
    uncompressed_path = output_path.with_suffix("")
    with open(uncompressed_path, "w") as f:
        for line in header_lines:
            f.write(line + "\n")
        for line in sorted(lines, key=sort_key):
            f.write(line + "\n")
    pysam.tabix_index(str(uncompressed_path), preset="bed", force=True)


def read_catalog_loci_by_chromosome(catalog_bed_path):
    """Reads the catalog BED (chrom, 0-based start, end, motif, ...).

    Returns:
        dict: chrom (with chr) -> (list of LocusIds, numpy array of starts, numpy array of ends), in file order. A
            LocusId is the chromosome without chr, the 0-based start, the end and the motif, joined by "-".
    """
    loci = collections.defaultdict(lambda: ([], [], []))
    with gzip.open(catalog_bed_path, "rt") as f:
        for line in f:
            chrom, start, end, motif = line.split("\t", 4)[:4]
            locus_ids, starts, ends = loci[chrom]
            locus_ids.append(f"{chrom.replace('chr', '')}-{start}-{end}-{motif.strip()}")
            starts.append(int(start))
            ends.append(int(end))
    return {chrom: (ids, np.array(starts, dtype=np.int64), np.array(ends, dtype=np.int64))
            for chrom, (ids, starts, ends) in loci.items()}
