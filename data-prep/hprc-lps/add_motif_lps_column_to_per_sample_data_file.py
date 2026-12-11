"""Add a motif_lps column to a per-sample data file (HPRC256 or Asm305) from a strict-lps table with discovered motifs,
so that the locus page can draw the longest pure segment (LPS) of every motif of a locus's TRGT record, not only of the
LocusId's own motif.

Inputs:
    --data-file: the per-sample data file that the hprc256-locus-lookup service reads, written by
        write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py (HPRC256) or by
        combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py (Asm305): header lines,
        including "##<dataset>_sample_ids_in_code_order=<sample ids>", then one row per (LocusId, interval) with the 9
        columns chrom, start_0based, end_1based, LocusId, interval, vc, trid, per_sample_entries, unique_alleles. Only
        chrom, LocusId, trid and the lps field of each per-sample entry are read; the TRViz columns (unique_alleles and
        the allele_sequence_row_ids field) are copied unchanged and never read.
    --vcf: the VCF that strict-lps read: the HPRC256 TRGT VCF, or the Asm305 VCF written by
        ../assemblies/write_Asm305_allele_table_as_vcf_for_strict_lps.py. Each record's CHROM, REF, INFO/TRID and
        INFO/MOTIFS are read with bcftools query.
    --strict-lps-table: strict-lps's output for that VCF without --only-known-motifs (columns trid, motif and one per
        sample): for each record with a called allele, a row per INFO/MOTIFS motif, then a row per discovered motif.

Output: the data file with a 10th column, motif_lps, and its tabix-indexed row index (the data file's path with
".tsv.gz" replaced by ".row_offsets.tsv.gz"), in the layout of the input's (each row its own gzip member). The rows keep
their order and the first 9 columns their values. motif_lps lists the motifs of the row's TRGT record (the row's trid)
other than the LocusId's own motif, whose values are already each entry's lps field:

    motif|is_catalog|ref_lps|cells;motif|is_catalog|ref_lps|cells;...

    motif: as strict-lps writes it. Discovered motifs keep the rotation in which they occur, so a record can list both
        AT and TA.
    is_catalog: 1 for a motif of the record's INFO/MOTIFS (the motif of another LocusId of a variation cluster), 0 for
        a discovered motif.
    ref_lps: the motif's LPS in the record's reference allele (the VCF REF without its padding base), counted the way
        strict-lps counts the alleles (see compute_reference_lps), since strict-lps doesn't report the reference allele
        unless a sample carries it.
    cells: the strict-lps table cell of each sample, in code order, joined by spaces: e.g. "13,16", "5", ".,." or ".".
        They pair with the samples' entries in per_sample_entries.

The motifs are listed in this order: the other INFO/MOTIFS motifs in their INFO/MOTIFS order, then at most
--max-discovered-motifs discovered motifs, the ones that the most haplotypes carry with 3 or more copies first (ties in
strict-lps's order: by length, then alphabetically). motif_lps is empty when the record has no other motif, or when
the row has no lps values (every entry's lps field is empty).

Check: in every row with lps values, strict-lps must have rows for the record, and the cells of the LocusId's own motif
must equal the entries' lps fields. The script stops at the first row where they don't, and also when a strict-lps
record isn't in the VCF.

Usage:
    python3 add_motif_lps_column_to_per_sample_data_file.py \\
        --data-file HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz \\
        --vcf trgt-hprc.unique_trids.vcf.gz \\
        --strict-lps-table hprc-strict-lps.with_discovered_motifs.unique_trids.txt.gz \\
        --output-data-file HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps_with_motif_lps.tsv.gz
"""

import argparse
import gzip
import re
import subprocess
import sys
import time
from pathlib import Path

# The LPS count is in bigquery-proxy/
sys.path.append(str(Path(__file__).resolve().parent.parent.parent / "bigquery-proxy"))
from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count  # noqa: E402

INPUT_COLUMNS = ["chrom", "start_0based", "end_1based", "LocusId", "interval", "vc", "trid", "per_sample_entries",
                 "unique_alleles"]
OUTPUT_COLUMNS = INPUT_COLUMNS + ["motif_lps"]

ROW_INDEX_COLUMNS = ["chrom", "locus_start_0based", "locus_end_1based", "LocusId", "interval", "row_byte_offset",
                     "row_compressed_byte_length"]

LPS_FIELD_INDEX = 3  # of a per-sample entry: code|population|sex|lps|total_length|allele_sequence_row_ids|...

SAMPLE_IDS_HEADER_LINE_REGEX = re.compile(r"^##(\w+)_sample_ids_in_code_order=(.*)$")

MOTIF_LPS_FIELDS = "motif|is_catalog|ref_lps|cells"

DEFAULT_MAX_DISCOVERED_MOTIFS = 30

# The LPS that a haplotype must have for a discovered motif to count it when ranking the discovered motifs
MIN_LPS_TO_COUNT_A_HAPLOTYPE_WHEN_RANKING = 3

# zlib's default level. The gzip members get mtime 0, so the same inputs always give the same bytes.
ROW_GZIP_COMPRESSION_LEVEL = 6

PRINT_PROGRESS_EVERY_N_ROWS = 500_000


def remove_chr_prefix(name):
    """Returns a chromosome name without a leading "chr"."""
    return name[3:] if name.startswith("chr") else name


def count_haplotypes_with_at_least_min_lps(cells):
    """Returns the number of haplotypes whose LPS is at least MIN_LPS_TO_COUNT_A_HAPLOTYPE_WHEN_RANKING, given the
    strict-lps cells of one motif (e.g. ["13,16", ".,.", "5"])."""
    return sum(1 for cell in cells for value in cell.split(",")
               if value != "." and int(value) >= MIN_LPS_TO_COUNT_A_HAPLOTYPE_WHEN_RANKING)


def select_motif_rows_of_record(catalog_motifs, strict_lps_rows, max_discovered_motifs):
    """Returns a record's motif rows in motif_lps order, with at most max_discovered_motifs discovered motifs.

    Args:
        catalog_motifs (list): the record's INFO/MOTIFS motifs.
        strict_lps_rows (list): the record's strict-lps rows as (motif, cells), in strict-lps's order.
        max_discovered_motifs (int): how many discovered motifs to keep.

    Returns:
        list: (motif, is_catalog, cells) tuples: the catalog motifs in INFO/MOTIFS order (each once), then the kept
            discovered motifs, the ones that the most haplotypes carry with 3 or more copies first, ties in strict-lps's
            order.

    Raises:
        ValueError: if a catalog motif has no row.
    """
    cells_by_motif = dict(strict_lps_rows)
    catalog_motifs = list(dict.fromkeys(catalog_motifs))
    missing_catalog_motifs = [motif for motif in catalog_motifs if motif not in cells_by_motif]
    if missing_catalog_motifs:
        raise ValueError(f"strict-lps wrote no row for the catalog motifs {missing_catalog_motifs}")
    discovered_rows = [(motif, cells) for motif, cells in strict_lps_rows if motif not in catalog_motifs]
    discovered_rows.sort(key=lambda row: -count_haplotypes_with_at_least_min_lps(row[1]))
    return [(motif, True, cells_by_motif[motif]) for motif in catalog_motifs] + [
        (motif, False, cells) for motif, cells in discovered_rows[:max_discovered_motifs]]


def compute_reference_lps(reference_sequence, motif, is_catalog, catalog_motifs):
    """Returns a motif's LPS in a record's reference allele, counted the way strict-lps counts it in the alleles: a
    catalog motif's over the whole allele, and a discovered motif's only from copies that lie entirely in bases that no
    copy of any catalog motif covers.

    Args:
        reference_sequence (str): the reference allele without its padding base, uppercased.
        motif (str): the motif.
        is_catalog (bool): whether the motif is one of the record's INFO/MOTIFS.
        catalog_motifs (list): the record's INFO/MOTIFS motifs.

    Returns:
        int: the LPS.
    """
    if is_catalog:
        return compute_longest_pure_segment_repeat_count(reference_sequence, motif)
    is_base_covered_by_a_catalog_motif_copy = [False] * len(reference_sequence)
    for catalog_motif in catalog_motifs:
        catalog_motif = catalog_motif.upper()
        position = reference_sequence.find(catalog_motif)
        while position != -1:
            is_base_covered_by_a_catalog_motif_copy[position:position + len(catalog_motif)] = \
                [True] * len(catalog_motif)
            position = reference_sequence.find(catalog_motif, position + 1)
    # "#" (not a base) replaces the covered bases, so splitting on it gives the stretches between catalog motif copies
    sequence_with_covered_bases_replaced = "".join(
        "#" if is_covered else base
        for base, is_covered in zip(reference_sequence, is_base_covered_by_a_catalog_motif_copy))
    return max(compute_longest_pure_segment_repeat_count(stretch, motif)
               for stretch in sequence_with_covered_bases_replaced.split("#"))


def iterate_vcf_records(vcf_path):
    """Yields (chrom without "chr", trid, reference sequence without the padding base, catalog motifs) of each VCF
    record, in the VCF's order."""
    with subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%REF\t%INFO/TRID\t%INFO/MOTIFS\n", str(vcf_path)],
                          stdout=subprocess.PIPE, text=True) as bcftools_process:
        for line in bcftools_process.stdout:
            chrom, ref, trid, motifs = line.rstrip("\n").split("\t")
            yield remove_chr_prefix(chrom), trid, ref[1:].upper(), motifs.split(",")
    if bcftools_process.returncode != 0:
        raise RuntimeError(f"bcftools query failed on {vcf_path} with exit code {bcftools_process.returncode}")


def iterate_strict_lps_rows_by_record(strict_lps_table_path, sample_ids):
    """Yields (trid, [(motif, cells)]) for each record of a strict-lps table, with each row's cells in the order of
    sample_ids. A record whose rows aren't consecutive is yielded more than once, which iterate_records_by_chromosome
    reports, since the VCF's TRIDs are unique.

    Raises:
        ValueError: if the table's sample columns aren't the sample ids.
    """
    with gzip.open(strict_lps_table_path, "rt") as table_file:
        header_fields = table_file.readline().rstrip("\n").split("\t")
        if header_fields[:2] != ["trid", "motif"] or sorted(header_fields[2:]) != sorted(sample_ids):
            raise ValueError(f"{strict_lps_table_path}'s columns aren't trid, motif and the data file's sample ids")
        column_index_of_each_sample = [header_fields.index(sample_id) for sample_id in sample_ids]
        identity_order = column_index_of_each_sample == list(range(2, len(header_fields)))
        current_trid = None
        current_rows = []
        for line in table_file:
            fields = line.rstrip("\n").split("\t")
            if fields[0] != current_trid:
                if current_rows:
                    yield current_trid, current_rows
                current_trid = fields[0]
                current_rows = []
            cells = fields[2:] if identity_order else [fields[i] for i in column_index_of_each_sample]
            current_rows.append((fields[1], cells))
        if current_rows:
            yield current_trid, current_rows


def iterate_records_by_chromosome(vcf_path, strict_lps_table_path, sample_ids, max_discovered_motifs):
    """Yields (chrom, records_by_trid) for each chromosome of the VCF, in the VCF's order, where records_by_trid maps
    each trid with strict-lps rows to (the cells of each catalog motif joined by spaces, as {motif: str}, the motif_lps
    entries of its motifs as [(motif, motif_lps entry)], or [] when the record has only one motif).

    The strict-lps table has its records in the VCF's order, without the records where no sample has a call.

    Raises:
        ValueError: if a strict-lps record isn't in the VCF, or isn't in the VCF's order.
    """
    strict_lps_records = iterate_strict_lps_rows_by_record(strict_lps_table_path, sample_ids)
    next_strict_lps_record = next(strict_lps_records, None)
    current_chrom = None
    records_by_trid = {}
    for chrom, trid, reference_sequence, catalog_motifs in iterate_vcf_records(vcf_path):
        if chrom != current_chrom:
            if current_chrom is not None:
                yield current_chrom, records_by_trid
            current_chrom = chrom
            records_by_trid = {}
        if next_strict_lps_record is None or next_strict_lps_record[0] != trid:
            continue  # no sample has a call
        motif_rows = select_motif_rows_of_record(catalog_motifs, next_strict_lps_record[1], max_discovered_motifs)
        # A record with one motif has nothing to list besides the LocusId's own motif
        records_by_trid[trid] = (
            {motif: " ".join(cells) for motif, is_catalog, cells in motif_rows if is_catalog},
            [(motif, "|".join([motif, "1" if is_catalog else "0",
                               str(compute_reference_lps(reference_sequence, motif, is_catalog, catalog_motifs)),
                               " ".join(cells)]))
             for motif, is_catalog, cells in motif_rows] if len(motif_rows) > 1 else [],
        )
        next_strict_lps_record = next(strict_lps_records, None)
    if next_strict_lps_record is not None:
        raise ValueError(f"The strict-lps table's record {next_strict_lps_record[0]} isn't in {vcf_path} in the same "
                         f"order")
    if current_chrom is not None:
        yield current_chrom, records_by_trid


def build_motif_lps_value(locus_id, per_sample_entries, record):
    """Returns a data file row's motif_lps value (see the module docstring).

    Args:
        locus_id (str): the row's LocusId; its motif is the part after the third "-".
        per_sample_entries (str): the row's per_sample_entries.
        record (tuple): the row's record from iterate_records_by_chromosome, or None when strict-lps wrote no row for
            it.

    Returns:
        str: empty when every entry's lps field is empty (the HPRC256 writer leaves them empty when the row has no LPS
            values, e.g. when the LocusId's motif isn't in the record's INFO/MOTIFS), since the locus page then draws
            no LPS chart for the row.

    Raises:
        ValueError: if the entries have lps values but strict-lps wrote no row for the record, the LocusId's motif isn't
            one of the record's catalog motifs, or its cells differ from the entries' lps fields.
    """
    lps_fields = " ".join(entry.split("|")[LPS_FIELD_INDEX] for entry in per_sample_entries.split(";"))
    if not lps_fields.strip():
        return ""
    if record is None:
        raise ValueError(f"{locus_id} has lps values, but the strict-lps table has no row for its record")
    catalog_cells_by_motif, motif_lps_entries = record
    own_motif = locus_id.split("-", 3)[3]
    if own_motif not in catalog_cells_by_motif:
        raise ValueError(f"{locus_id}'s motif isn't one of its record's INFO/MOTIFS {list(catalog_cells_by_motif)}")
    if lps_fields != catalog_cells_by_motif[own_motif]:
        raise ValueError(f"{locus_id}: the strict-lps cells of {own_motif} differ from the entries' lps fields: "
                         f"{catalog_cells_by_motif[own_motif][:200]!r} vs {lps_fields[:200]!r}")
    return ";".join(entry for motif, entry in motif_lps_entries if motif != own_motif)


def add_motif_lps_column(data_file_path, vcf_path, strict_lps_table_path, output_data_file_path,
                         max_discovered_motifs):
    """Writes the data file with the motif_lps column and its tabix-indexed row index (see the module docstring), via
    ".partial" files that replace the outputs only when every row has been written.

    Returns:
        dict: counts of rows by what their motif_lps holds.
    """
    start_time = time.time()
    output_data_file_path = Path(output_data_file_path)
    if not output_data_file_path.name.endswith(".tsv.gz"):
        raise ValueError(f"The output path {output_data_file_path} doesn't end with .tsv.gz")
    row_index_path = output_data_file_path.with_name(
        output_data_file_path.name.removesuffix(".tsv.gz") + ".row_offsets.tsv.gz")
    partial_data_file_path = output_data_file_path.with_name(output_data_file_path.name + ".partial")
    partial_row_index_path = row_index_path.with_name(row_index_path.name + ".partial")

    counts = {"rows": 0, "rows_without_strict_lps_rows": 0, "rows_with_motif_lps": 0, "motif_lps_entries": 0}
    with gzip.open(data_file_path, "rt") as data_file, open(partial_data_file_path, "wb") as output_file:
        header_lines = []
        sample_ids = dataset_name = None
        for line in data_file:
            if not line.startswith("#"):
                raise ValueError(f"{data_file_path} has no column header line")
            match = SAMPLE_IDS_HEADER_LINE_REGEX.match(line.rstrip("\n"))
            if match:
                dataset_name, sample_ids = match.group(1), match.group(2).split(",")
            if line.startswith("##"):
                header_lines.append(line)
                continue
            if line.rstrip("\n") != "#" + "\t".join(INPUT_COLUMNS):
                raise ValueError(f"{data_file_path} column header line is {line[:200]!r}")
            break
        if sample_ids is None:
            raise ValueError(f"{data_file_path} has no ##<dataset>_sample_ids_in_code_order header line")
        header_lines += [
            f"##source_lps_table_with_discovered_motifs={Path(strict_lps_table_path).name}\n",
            f"##max_discovered_motifs={max_discovered_motifs}\n",
            f"##motif_lps_fields={MOTIF_LPS_FIELDS}\n",
            "#" + "\t".join(OUTPUT_COLUMNS) + "\n",
        ]
        header_gzip_member = gzip.compress("".join(header_lines).encode(), compresslevel=ROW_GZIP_COMPRESSION_LEVEL,
                                           mtime=0)
        output_file.write(header_gzip_member)
        row_byte_offset = len(header_gzip_member)

        records_of_each_chromosome = iterate_records_by_chromosome(
            vcf_path, strict_lps_table_path, sample_ids, max_discovered_motifs)
        records_chrom, records_by_trid = None, {}
        row_index_rows_by_chrom = {}
        for line in data_file:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(INPUT_COLUMNS):
                raise ValueError(f"{data_file_path} has a row with {len(fields)} columns: {line[:200]}")
            chrom, locus_id, interval, trid, per_sample_entries = fields[0], fields[3], fields[4], fields[6], fields[7]
            if chrom != records_chrom:
                if chrom in row_index_rows_by_chrom:
                    raise ValueError(f"{data_file_path}'s rows of chromosome {chrom} aren't consecutive")
                row_index_rows_by_chrom[chrom] = []
                # Chromosomes without data rows are skipped; the data file has its chromosomes in the VCF's order
                for records_chrom, records_by_trid in records_of_each_chromosome:
                    if records_chrom == chrom:
                        break
                else:
                    raise ValueError(f"Chromosome {chrom} of {data_file_path} isn't in {vcf_path}, or comes in "
                                     f"another order")
            record = records_by_trid.get(trid)
            motif_lps = build_motif_lps_value(locus_id, per_sample_entries, record)
            counts["rows"] += 1
            counts["rows_without_strict_lps_rows"] += record is None
            if motif_lps:
                counts["rows_with_motif_lps"] += 1
                counts["motif_lps_entries"] += motif_lps.count(";") + 1
            row_gzip_member = gzip.compress(("\t".join(fields + [motif_lps]) + "\n").encode(),
                                            compresslevel=ROW_GZIP_COMPRESSION_LEVEL, mtime=0)
            output_file.write(row_gzip_member)
            _, locus_start, locus_end, _ = locus_id.split("-", 3)
            row_index_rows_by_chrom[chrom].append(
                (int(locus_start), int(locus_end), locus_id, interval, row_byte_offset, len(row_gzip_member)))
            row_byte_offset += len(row_gzip_member)
            if counts["rows"] % PRINT_PROGRESS_EVERY_N_ROWS == 0:
                print(f"{counts['rows']:,d} rows in {time.time() - start_time:,.0f} seconds (at {locus_id})",
                      flush=True)

    # Reads the rest of the VCF and strict-lps table, so that iterate_records_by_chromosome checks that every strict-lps
    # record was matched, also when the data file's last chromosome isn't the VCF's
    for _ in records_of_each_chromosome:
        pass

    row_index_header_lines = [
        f"##{dataset_name}_sample_ids_in_code_order={','.join(sample_ids)}\n",
        f"##data_file={output_data_file_path.name}\n",
        "#" + "\t".join(ROW_INDEX_COLUMNS) + "\n",
    ]
    with open(partial_row_index_path, "wb") as row_index_file:
        bgzip_process = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=row_index_file, text=True)
        bgzip_process.stdin.write("".join(row_index_header_lines))
        for chrom, row_index_rows in row_index_rows_by_chrom.items():
            for row_index_row in sorted(row_index_rows):
                bgzip_process.stdin.write("\t".join([chrom] + [str(value) for value in row_index_row]) + "\n")
        bgzip_process.stdin.close()
        if bgzip_process.wait() != 0:
            raise RuntimeError(f"bgzip failed while writing {row_index_path}")
    partial_data_file_path.replace(output_data_file_path)
    partial_row_index_path.replace(row_index_path)
    subprocess.run(["tabix", "-f", "-p", "bed", str(row_index_path)], check=True)
    print(f"Wrote {output_data_file_path} and {row_index_path} in {time.time() - start_time:,.0f} seconds: "
          + ", ".join(f"{value:,d} {key}" for key, value in counts.items()))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--data-file", required=True, type=Path, help="the per-sample data file (9 columns)")
    parser.add_argument("--vcf", required=True, type=Path, help="the VCF that strict-lps read")
    parser.add_argument("--strict-lps-table", required=True, type=Path,
                        help="strict-lps's output for the VCF, with discovered motifs")
    parser.add_argument("--output-data-file", required=True, type=Path, help="the data file to write (.tsv.gz)")
    parser.add_argument("--max-discovered-motifs", type=int, default=DEFAULT_MAX_DISCOVERED_MOTIFS,
                        help="how many discovered motifs of a record to keep")
    args = parser.parse_args()
    add_motif_lps_column(args.data_file, args.vcf, args.strict_lps_table, args.output_data_file,
                         args.max_discovered_motifs)


if __name__ == "__main__":
    main()
