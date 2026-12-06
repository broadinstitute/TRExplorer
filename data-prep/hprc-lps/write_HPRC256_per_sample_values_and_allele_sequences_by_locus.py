"""Write every HPRC256 sample's values and each locus's allele sequences to a TSV that can be read one row at a time.

The TSV has one row per (LocusId, interval), where the interval is the span of the TRGT VCF record that genotyped
the LocusId. A LocusId genotyped both on its own and inside a variation cluster gets a row for each interval.

Two files are written:
1. The data file (--output-tsv, e.g. HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz): the
   header lines as one gzip member, then each row, with its newline, as its own gzip member. Concatenated gzip members
   are one valid gzip file, so gzcat and gzip.open read it as one TSV. Some rows are megabytes long (a variation
   cluster's allele sequences repeat in the row of each of its LocusIds), so one row can be read without reading its
   neighbours.
2. The row index (the data file's path with ".tsv.gz" replaced by ".row_offsets.tsv.gz"), bgzipped and indexed with
   tabix -p bed, with header lines
       ##HPRC256_sample_ids_in_code_order=HG00096,HG00097,...
       ##data_file=<the data file's name>
       #chrom  locus_start_0based  locus_end_1based  LocusId  interval  row_byte_offset  row_compressed_byte_length
   and one row per data row: the LocusId's own start and end (not the interval's), and the byte offset and length
   of the row's gzip member in the data file. Sorted by chromosome, locus start, locus end, LocusId and interval.

Data file header lines:

    ##HPRC256_sample_ids_in_code_order=HG00096,HG00097,...
    ##source_vcf=trgt-hprc.unique_trids.vcf.gz
    ##source_lps_table=hprc-strict-lps.unique_trids.txt.gz
    ##source_trviz_parquet_shards=gs://.../shards.20260520_210653/
    ##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation
    #chrom  start_0based  end_1based  LocusId  interval  vc  trid  per_sample_entries  unique_alleles

Columns:
    chrom: chromosome without "chr"
    start_0based, end_1based: the record's POS and INFO/END
    LocusId: e.g. "4-93448788-93448861-CCCTT"
    interval: "{chrom}:{POS}-{END}"
    vc: the same as interval for a variation cluster record, else empty
    trid: the record's INFO/TRID
    per_sample_entries: one entry per sample, in code order, joined by ";"
    unique_alleles: the TRViz allele_data string of this (LocusId, interval), verbatim, or empty if TRViz has none

A sample's code is its position among the sorted sample ids, as 2 lowercase hex digits. Its entry holds 8 fields
joined by "|":
    code
    population: AFR, AMR, EAS, EUR or SAS
    sex: XX (female) or XY (male)
    lps: the sample's cell of the LPS table row that covers this LocusId in this record, verbatim, or empty when
        there is no such row. Its alleles are in genotype order, like allele_sequence_row_ids, so the two pair up by
        position.
    total_length: the allele lengths from FORMAT/AL in whole repeats of the LocusId's motif, in the order of
        FORMAT/AL. That order is not always the genotype order (the merged VCF often lists AL in allele index order
        while GT keeps another order, e.g. GT 211/6 with AL 47,431), so total_length doesn't pair up by position with
        lps or allele_sequence_row_ids; each value carries its own allele's size. Empty for every sample when the total-length table (convert_TRGT_vcf_to_multisample_total_allele_length_table.py
        followed by the LPS converter) has no row for this (LocusId, interval): when the record is a single-locus
        record whose LocusId a variation cluster record of the interval metadata covers, or when the interval metadata,
        as load_vcf_trid_metadata reads it, doesn't attach this LocusId to the record (for example when no sample's
        first allele is called, or the LocusId's motif isn't in MOTIFS)
    allele_sequence_row_ids: for each allele in genotype order, the 0-based position in unique_alleles of the
        allele's sequence, or "." for a missing allele; "." when no allele is called; empty when unique_alleles is
        empty
    purity, methylation: the (repeat count, binned AP or AM value) cells that
        compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py counts for this sample, each written
        as "repeat_count/binned_value" exactly as that script writes a distribution key, joined by ",", in the
        order of FORMAT/AL (like total_length, not always the genotype order)

The LPS table (--input-lps-table) is the one run_strict_lps_on_HPRC256_TRGT_vcf.sh writes with strict-lps, in
trgt-lps 0.11.0's format: columns trid and motif, then one column per sample, whose cells hold the LPS of each allele
in genotype order. Until December 2026, TRExplorer used a data file made from the trgt-lps table instead
(HPRC256_per_sample_values_and_allele_sequences_by_locus.tsv.gz).

Which LocusIds a record gets rows for: each LocusId that the record's LPS table rows cover (through the interval
metadata TSV, resolved by load_vcf_trid_metadata as the LPS converter resolves them) or that has a TRViz row. When two
records give the same (LocusId, interval), the record with the smaller TRID (by plain string comparison) is kept.

The TRViz parquet shards were written by an earlier version of decompose_hprc_alleles.py from the VCF that this
script's input was made from by rewrite_vc_trids_in_vcf.py. The shards have no TRID column, so a record's TRViz rows
are found by position: they are consecutive, share the record's POS and END, and their locus_ids are, in order, the
record's constituent LocusIds that parse as chrom-start-end-motif.

Usage:
    python3 write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py --region 4:93440000-93460000 \\
        --output-tsv example_region.tsv.gz

writes example_region.tsv.gz and example_region.row_offsets.tsv.gz (+ .tbi). To read the rows of a LocusId, query the
row index at the LocusId's first base, keep the index rows with that LocusId, and gunzip row_compressed_byte_length
bytes of the data file starting at each one's row_byte_offset.
"""

import argparse
import collections
import csv
import gzip
import multiprocessing
import re
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pyarrow.parquet as pq
import pysam
from str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms import load_vcf_trid_metadata

# decompose_hprc_alleles.py, which wrote the TRViz parquet shards, is in the parent directory
sys.path.append(str(Path(__file__).resolve().parent.parent))

from compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf import (  # noqa: E402
    extract_purity_and_methylation_cells_from_sample_field, parse_constituent_locus_ids, parse_struc_vc_span)
from convert_TRGT_vcf_to_multisample_total_allele_length_table import (  # noqa: E402
    convert_record_to_rows, convert_sample_field_to_total_lengths_in_repeats)
from decompose_hprc_alleles import chrom_to_index, parse_trid  # noqa: E402

DEFAULT_INPUT_DIR = Path(__file__).resolve().parent.parent / "hprc-lps_2026-05-19"

TRVIZ_PARQUET_SHARDS_URL = (
    "gs://tandem-repeat-catalog/v2.0/HPRC256_TRGT_vcfs_and_lps.2026_05/decomposed_alleles/shards.20260520_210653/")

CHROMOSOMES_IN_OUTPUT_ORDER = [str(c) for c in range(1, 23)] + ["X", "Y", "M"]

POPULATIONS = {"AFR", "AMR", "EAS", "EUR", "SAS"}

SEX_TO_SEX_CHROMOSOMES = {"female": "XX", "male": "XY"}

OUTPUT_COLUMNS = ["chrom", "start_0based", "end_1based", "LocusId", "interval", "vc", "trid", "per_sample_entries",
                  "unique_alleles"]

PER_SAMPLE_ENTRY_FIELDS = ["code", "population", "sex", "lps", "total_length", "allele_sequence_row_ids", "purity",
                           "methylation"]

ROW_INDEX_COLUMNS = ["chrom", "locus_start_0based", "locus_end_1based", "LocusId", "interval", "row_byte_offset",
                     "row_compressed_byte_length"]

# zlib's default level. The gzip members get mtime 0, so the same inputs always give the same bytes.
ROW_GZIP_COMPRESSION_LEVEL = 6

INTERVAL_METADATA_COLUMNS = ["trid", "locus_id", "motif", "interval", "vc"]

TRVIZ_COLUMNS_TO_READ = ["locus_id", "chrom_index", "vcf_start_0based", "vcf_end_1based", "allele_data"]

# Rows per batch read from a TRViz row group. Variation cluster rows can carry megabytes of allele_data each.
TRVIZ_ROWS_PER_BATCH = 20

GENOTYPE_SEPARATOR_REGEX = re.compile(r"[/|]")

REGION_REGEX = re.compile(r"(?:chr)?([^:]+):(\d+)-(\d+)")


def remove_chr_prefix(chrom):
    """Returns the chromosome name without a leading "chr"."""
    return chrom[3:] if chrom.startswith("chr") else chrom


def read_vcf_sample_ids(vcf_path):
    """Returns the sample ids of a bgzipped, tabix-indexed VCF, in column order."""
    header_lines = list(pysam.TabixFile(str(vcf_path)).header)
    if not header_lines or not header_lines[-1].startswith("#CHROM"):
        raise ValueError(f"{vcf_path} has no #CHROM header line")
    return header_lines[-1].rstrip("\n").split("\t")[9:]


def read_lps_table_sample_ids(lps_table_path):
    """Returns the sample ids in the header of an LPS table (columns trid, motif, then one per sample)."""
    with gzip.open(lps_table_path, "rt") as f:
        header_fields = f.readline().strip().split("\t")
    if header_fields[:2] != ["trid", "motif"]:
        raise ValueError(f"{lps_table_path} header doesn't start with trid, motif: {header_fields[:5]}")
    return header_fields[2:]


def read_sample_metadata(sample_metadata_tsv):
    """Returns {sample_id: (population, sex)} from a TSV with SampleId, Population and Sex columns."""
    population_and_sex_by_sample_id = {}
    with open(sample_metadata_tsv, newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            population_and_sex = (row["Population"], row["Sex"])
            previous = population_and_sex_by_sample_id.setdefault(row["SampleId"], population_and_sex)
            if previous != population_and_sex:
                raise ValueError(f"{sample_metadata_tsv} lists {row['SampleId']} twice with different values: "
                                 f"{previous} and {population_and_sex}")
    return population_and_sex_by_sample_id


def build_sample_table(vcf_sample_ids, lps_sample_ids, population_and_sex_by_sample_id, expected_sample_count):
    """Returns the samples in code order, each as (code, sample_id, population, sex chromosomes).

    Args:
        vcf_sample_ids (list): sample ids in the VCF header.
        lps_sample_ids (list): sample ids in the LPS table header.
        population_and_sex_by_sample_id (dict): sample_id -> (population, "male" or "female").
        expected_sample_count (int): the number of samples the inputs must have.

    Returns:
        list: (code, sample_id, population, "XX" or "XY") tuples, sorted by sample id. The code of the sample at
        position i is f"{i:02x}".

    Raises:
        ValueError: if the two headers differ, the sample count is not expected_sample_count, or a sample is
            missing from the metadata or has an unexpected population or sex.
    """
    if len(set(vcf_sample_ids)) != len(vcf_sample_ids) or set(vcf_sample_ids) != set(lps_sample_ids):
        raise ValueError("The VCF header and the LPS table header list different sample ids")
    if len(vcf_sample_ids) != expected_sample_count:
        raise ValueError(f"Expected {expected_sample_count} samples, found {len(vcf_sample_ids)}")
    if expected_sample_count > 256:
        raise ValueError("Sample codes have 2 hex digits, so there can be at most 256 samples")

    samples = []
    for i, sample_id in enumerate(sorted(vcf_sample_ids)):
        if sample_id not in population_and_sex_by_sample_id:
            raise ValueError(f"Sample {sample_id} is missing from the sample metadata")
        population, sex = population_and_sex_by_sample_id[sample_id]
        if population not in POPULATIONS:
            raise ValueError(f"Sample {sample_id} has population {population!r}, not one of {sorted(POPULATIONS)}")
        if sex not in SEX_TO_SEX_CHROMOSOMES:
            raise ValueError(f"Sample {sample_id} has sex {sex!r}, not male or female")
        samples.append((f"{i:02x}", sample_id, population, SEX_TO_SEX_CHROMOSOMES[sex]))
    return samples


def parse_regions(region_strings):
    """Parses "chrom:start-end" strings into {chrom: [(start, end), ...]}, merging overlapping regions.

    A record is inside a region when start <= POS <= end. A "chr" prefix on the chromosome is dropped.
    """
    regions_by_chrom = collections.defaultdict(list)
    for region_string in region_strings:
        match = REGION_REGEX.fullmatch(region_string.replace(",", ""))
        if not match:
            raise ValueError(f"Region {region_string!r} isn't in chrom:start-end form")
        chrom, start, end = match.group(1), int(match.group(2)), int(match.group(3))
        if start > end:
            raise ValueError(f"Region {region_string!r} starts after it ends")
        regions_by_chrom[chrom].append((start, end))

    merged_regions_by_chrom = {}
    for chrom, regions in regions_by_chrom.items():
        merged = []
        for start, end in sorted(regions):
            if merged and start <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], end))
            else:
                merged.append((start, end))
        merged_regions_by_chrom[chrom] = merged
    return merged_regions_by_chrom


def position_is_in_regions(position, regions):
    """Returns True if start <= position <= end for one of the (start, end) regions."""
    return any(start <= position <= end for start, end in regions)


def get_chromosome_of_trid(trid):
    """Returns the chromosome (without "chr") named by a TRID, or None if the TRID doesn't parse.

    A variation cluster TRID is "VC:{chrom}:{start}-{end}". Any other TRID is one or more comma-separated LocusIds,
    and the first one's chromosome is used.
    """
    if trid.startswith("VC:"):
        chrom = trid[3:].split(":", 1)[0]
        return remove_chr_prefix(chrom) if chrom else None
    parsed_locus_id = parse_trid(trid.split(",", 1)[0])
    return remove_chr_prefix(parsed_locus_id[0]) if parsed_locus_id else None


def split_table_by_chromosome_of_trid(input_path, chromosomes, output_dir, output_name):
    """Copies the rows of a gzipped table into one uncompressed file per chromosome, by the TRID in column 1.

    Every output file starts with the input's header line. A copy of the header line inside the table (which
    concatenating tables leaves, and which the LPS converter also skips) is dropped.

    Args:
        input_path (str or Path): gzipped table whose first line is a header and whose first column is a TRID.
        chromosomes (list): the chromosomes to write files for. Rows of other chromosomes are dropped.
        output_dir (Path): where to write the files.
        output_name (str): the files are named f"{output_name}.{chrom}.tsv".

    Returns:
        tuple: (header line, {chrom: output path}, number of rows whose TRID doesn't parse)
    """
    output_paths = {chrom: output_dir / f"{output_name}.{chrom}.tsv" for chrom in chromosomes}
    output_files = {chrom: open(path, "wb") for chrom, path in output_paths.items()}
    rows_with_unparseable_trid = 0
    try:
        with gzip.open(input_path, "rb") as f:
            header_line = f.readline()
            header_first_column = header_line.split(b"\t", 1)[0]
            for output_file in output_files.values():
                output_file.write(header_line)
            for line in f:
                first_column = line[:line.find(b"\t")]
                if first_column == header_first_column:
                    continue  # a header line repeated inside concatenated tables
                chrom = get_chromosome_of_trid(first_column.decode())
                if chrom is None:
                    rows_with_unparseable_trid += 1
                elif chrom in output_files:
                    output_files[chrom].write(line)
    finally:
        for output_file in output_files.values():
            output_file.close()
    return header_line.decode().rstrip("\n"), output_paths, rows_with_unparseable_trid


def read_locus_ids_in_variation_clusters_by_chromosome(interval_metadata_path, chromosomes):
    """Returns {chrom: set of LocusIds} of the LocusIds a variation cluster record of the interval metadata covers.

    This is the set convert_TRGT_vcf_to_multisample_total_allele_length_table.py builds from the whole-genome interval
    metadata (the locus_id of every row with a non-empty vc), split by each LocusId's own chromosome.

    Args:
        interval_metadata_path (str or Path): the gzipped (trid, locus_id, motif, interval, vc) TSV.
        chromosomes (list): the chromosomes (without "chr") to return sets for.
    """
    locus_ids_by_chrom = {chrom: set() for chrom in chromosomes}
    with gzip.open(interval_metadata_path, "rt") as f:
        next(f)
        for line in f:
            _, locus_id, _, _, vc = line.rstrip("\n").split("\t")
            chrom = remove_chr_prefix(locus_id.split("-", 1)[0])
            if vc and chrom in locus_ids_by_chrom:
                locus_ids_by_chrom[chrom].add(locus_id)
    return locus_ids_by_chrom


def index_lps_rows_by_trid_and_motif(lps_path, metadata, multi_record_keys, counts):
    """Returns {(trid, motif): byte offset of the line} for the rows of an uncompressed LPS table.

    Rows are kept or skipped by the LPS converter's rules: a row whose key matches more than one VCF record, or isn't
    in the interval metadata, is skipped; a second row for a key is skipped if it repeats the first exactly, and is
    an error otherwise.

    Args:
        lps_path (Path): uncompressed LPS table, starting with its header line.
        metadata (dict): (trid, motif) -> (interval, vc, [locus_id, ...]) from load_vcf_trid_metadata.
        multi_record_keys (set): the (trid, motif) keys load_vcf_trid_metadata found in more than one VCF record.
        counts (collections.Counter): skipped rows are counted here, by reason.

    Returns:
        dict: (trid, motif) -> byte offset of the row's line in lps_path.
    """
    line_offset_by_key = {}
    with open(lps_path, "rb") as f, open(lps_path, "rb") as earlier_lines_file:
        header_line = f.readline()
        expected_column_count = header_line.strip().count(b"\t") + 1
        offset = len(header_line)
        for line in f:
            line_offset = offset
            offset += len(line)
            stripped_line = line.strip()
            trid, _, rest = stripped_line.partition(b"\t")
            motif = rest.split(b"\t", 1)[0]
            if not rest:
                continue  # a blank or malformed line, which the converter also skips
            column_count = stripped_line.count(b"\t") + 1
            if column_count != expected_column_count:
                raise ValueError(f"{lps_path} line at byte {line_offset} has {column_count} columns, expected "
                                 f"{expected_column_count}")
            key = (trid.decode(), motif.decode())
            if key in multi_record_keys:
                counts["lps_rows_skipped_because_their_key_matches_more_than_one_vcf_record"] += 1
                continue
            if key not in metadata:
                counts["lps_rows_skipped_because_their_key_is_not_in_the_interval_metadata"] += 1
                continue
            if key in line_offset_by_key:
                earlier_lines_file.seek(line_offset_by_key[key])
                if earlier_lines_file.readline().strip() != stripped_line:
                    raise ValueError(f"{lps_path} has two different rows for (trid={key[0]!r}, motif={key[1]!r})")
                counts["lps_rows_skipped_because_they_repeat_an_earlier_row_exactly"] += 1
                continue
            line_offset_by_key[key] = line_offset
    return line_offset_by_key


def read_lps_cells_in_code_order(lps_file, line_offset, lps_column_of_each_sample):
    """Returns the cells of the LPS table row at line_offset, one per sample in code order."""
    lps_file.seek(line_offset)
    fields = lps_file.readline().decode().strip().split("\t")
    return [fields[column] for column in lps_column_of_each_sample]


def list_trviz_parquet_shards_in_record_order(shards_dir):
    """Returns the shard_<first record>_<last record>.parquet files in a directory, sorted by first record number."""
    shard_paths = [path for path in Path(shards_dir).glob("shard_*_*.parquet")
                   if re.fullmatch(r"shard_\d+_\d+\.parquet", path.name)]
    if not shard_paths:
        raise ValueError(f"No shard_<first>_<last>.parquet files in {shards_dir}")
    return sorted(shard_paths, key=lambda path: int(path.name.split("_")[1]))


def iterate_trviz_rows_of_chromosome(shard_paths, chrom, regions):
    """Yields (locus_id, vcf_start_0based, vcf_end_1based, allele_data) for a chromosome's TRViz rows, in VCF order.

    Args:
        shard_paths (list): the TRViz parquet shards, sorted by first record number.
        chrom (str): chromosome without "chr".
        regions (list): (start, end) regions; only rows whose vcf_start_0based (the record's POS) lies in one are
            yielded. An empty list means the whole chromosome.
    """
    chrom_index = chrom_to_index(chrom)
    for shard_path in shard_paths:
        with pq.ParquetFile(shard_path) as parquet_file:
            column_names = parquet_file.schema_arrow.names
            row_groups_to_read = []
            later_chromosome_reached = False
            for row_group_index in range(parquet_file.metadata.num_row_groups):
                row_group = parquet_file.metadata.row_group(row_group_index)
                chrom_index_statistics = row_group.column(column_names.index("chrom_index")).statistics
                if chrom_index_statistics is not None and chrom_index_statistics.has_min_max:
                    if chrom_index_statistics.min > chrom_index:
                        later_chromosome_reached = True
                        break
                    if chrom_index_statistics.max < chrom_index:
                        continue
                # A row group can span two chromosomes, so its POS statistics can't rule out a region. Reading its
                # two integer columns can, which avoids decoding its allele_data.
                if regions:
                    positions = parquet_file.read_row_group(row_group_index, columns=["chrom_index",
                                                                                      "vcf_start_0based"])
                    if not any(row_chrom_index == chrom_index and position_is_in_regions(vcf_start, regions)
                               for row_chrom_index, vcf_start in zip(positions.column("chrom_index").to_pylist(),
                                                                     positions.column("vcf_start_0based").to_pylist())):
                        continue
                row_groups_to_read.append(row_group_index)

            if row_groups_to_read:
                for batch in parquet_file.iter_batches(batch_size=TRVIZ_ROWS_PER_BATCH, row_groups=row_groups_to_read,
                                                       columns=TRVIZ_COLUMNS_TO_READ):
                    locus_ids, chrom_indexes, vcf_starts, vcf_ends, allele_data_strings = (
                        batch.column(name).to_pylist() for name in TRVIZ_COLUMNS_TO_READ)
                    for locus_id, row_chrom_index, vcf_start, vcf_end, allele_data in zip(
                            locus_ids, chrom_indexes, vcf_starts, vcf_ends, allele_data_strings):
                        if row_chrom_index == chrom_index and (
                                not regions or position_is_in_regions(vcf_start, regions)):
                            yield locus_id, vcf_start, vcf_end, allele_data

        if later_chromosome_reached:
            return


def iterate_vcf_lines_of_chromosome(tabix_file, contig, regions):
    """Yields the VCF record lines of a contig, or of the records whose POS lies in one of the (start, end) regions."""
    if not regions:
        yield from tabix_file.fetch(contig)
        return
    for start, end in regions:
        for line in tabix_file.fetch(contig, max(0, start - 1), end):
            if start <= int(line.split("\t", 2)[1]) <= end:
                yield line


def parse_vcf_record_line(line, vcf_column_of_each_sample):
    """Parses a TRGT VCF record line.

    Args:
        line (str): the record line.
        vcf_column_of_each_sample (list): for each sample in code order, its column in the line.

    Returns:
        dict: with keys chrom (without "chr"), pos, end, trid, struc, motifs, ref, alts, format_keys and
        sample_fields (each sample's FORMAT values, in code order).
    """
    fields = line.rstrip("\n").split("\t")
    info = {}
    for key_and_value in fields[7].split(";"):
        key, _, value = key_and_value.partition("=")
        info[key] = value
    return {
        "chrom": remove_chr_prefix(fields[0]),
        "pos": int(fields[1]),
        "end": int(info["END"]),
        "trid": info["TRID"],
        "struc": info.get("STRUC", ""),
        "motifs": info["MOTIFS"],
        "ref": fields[3],
        "alts": [] if fields[4] == "." else fields[4].split(","),
        "format_keys": fields[8].split(":"),
        "sample_fields": [fields[column] for column in vcf_column_of_each_sample],
    }


def get_locus_ids_with_trviz_rows(record):
    """Returns the LocusIds the TRViz shards have rows for in this record, in their order.

    These are the record's constituent LocusIds (from TRID, or from STRUC for a "VC:" TRID, which holds the TRID of
    the VCF the shards were made from) that parse as chrom-start-end-motif with a non-empty motif.
    """
    locus_ids = []
    for locus_id in parse_constituent_locus_ids(record["trid"], record["struc"]):
        parsed_locus_id = parse_trid(locus_id)
        if parsed_locus_id is not None and parsed_locus_id[3]:
            locus_ids.append(locus_id)
    return locus_ids


def join_vcf_records_with_trviz_rows(records, trviz_rows, counts):
    """Pairs each VCF record with its TRViz rows.

    Both inputs must be in VCF order. A record's TRViz rows are the next rows if they share the record's POS and END
    and their locus_ids are, in order, get_locus_ids_with_trviz_rows(record).

    Args:
        records (iterable): parsed VCF records (see parse_vcf_record_line).
        trviz_rows (iterator): (locus_id, vcf_start_0based, vcf_end_1based, allele_data) tuples.
        counts (collections.Counter): joined records and records without TRViz rows are counted here.

    Yields:
        tuple: (record, {locus_id: allele_data}), the dict empty for a record without TRViz rows.

    Raises:
        ValueError: if a TRViz row matches no record, or a record matches only some of the TRViz rows it should.
    """
    next_trviz_row = next(trviz_rows, None)
    for record in records:
        pos, end = record["pos"], record["end"]
        if next_trviz_row is not None and next_trviz_row[1] < pos:
            raise ValueError(f"The TRViz row for {next_trviz_row[0]} at POS {next_trviz_row[1]} matches no VCF record")

        allele_data_by_locus_id = {}
        # The LocusIds of a variation cluster often have identical allele_data strings of megabytes each, so every
        # LocusId with the same string shares the first copy, which lets the others be freed. Different motif
        # decompositions of the same sequences are different strings and stay separate.
        first_copy_of_each_allele_data_string = {}
        expected_locus_ids = get_locus_ids_with_trviz_rows(record)
        if expected_locus_ids and next_trviz_row is not None and next_trviz_row[:3] == (expected_locus_ids[0], pos,
                                                                                         end):
            if len(set(expected_locus_ids)) != len(expected_locus_ids):
                raise ValueError(f"The record {record['trid']} lists a LocusId twice")
            for locus_id in expected_locus_ids:
                if next_trviz_row is None or next_trviz_row[:3] != (locus_id, pos, end):
                    raise ValueError(f"The TRViz rows of the record {record['trid']} at POS {pos} stop before "
                                     f"{locus_id}; the TRViz shards and the VCF are out of sync")
                allele_data_by_locus_id[locus_id] = first_copy_of_each_allele_data_string.setdefault(
                    next_trviz_row[3], next_trviz_row[3])
                next_trviz_row = next(trviz_rows, None)
            counts["records_joined_with_trviz_rows"] += 1
        else:
            counts["records_without_trviz_rows"] += 1
        yield record, allele_data_by_locus_id

    if next_trviz_row is not None:
        raise ValueError(f"The TRViz row for {next_trviz_row[0]} at POS {next_trviz_row[1]} matches no VCF record")


def group_records_by_position(joined_records):
    """Yields lists of consecutive (record, allele_data_by_locus_id) pairs that share a POS.

    Raises:
        ValueError: if the records are not sorted by POS.
    """
    group = []
    for joined_record in joined_records:
        if group and joined_record[0]["pos"] != group[0][0]["pos"]:
            if joined_record[0]["pos"] < group[0][0]["pos"]:
                raise ValueError(f"VCF records are not sorted: POS {joined_record[0]['pos']} comes after POS "
                                 f"{group[0][0]['pos']}")
            yield group
            group = []
        group.append(joined_record)
    if group:
        yield group


def find_lps_rows_of_record(record, metadata, lps_row_offsets):
    """Returns {locus_id: byte offset of its LPS table row} for the LocusIds that have an LPS row in this record.

    The LPS row for (TRID, motif) covers the LocusIds that the interval metadata lists for that key.

    Raises:
        ValueError: if the metadata puts a key of this record in a different interval.
    """
    interval = f"{record['chrom']}:{record['pos']}-{record['end']}"
    lps_row_offset_by_locus_id = {}
    for motif in dict.fromkeys(record["motifs"].split(",")):
        key = (record["trid"], motif)
        if key not in metadata:
            continue
        metadata_interval, _, locus_ids = metadata[key]
        if metadata_interval != interval:
            raise ValueError(f"The interval metadata puts (trid={key[0]!r}, motif={key[1]!r}) at {metadata_interval}, "
                             f"but the VCF record is at {interval}")
        for locus_id in locus_ids:
            lps_row_offset_by_locus_id[locus_id] = lps_row_offsets[key]
    return lps_row_offset_by_locus_id


def compute_allele_sequence_row_ids(genotypes, allele_sequences, unique_alleles):
    """Returns each sample's allele_sequence_row_ids field.

    Args:
        genotypes (list): each sample's GT value, e.g. "0/1", "2|1", "1" (hemizygous), "./1", ".".
        allele_sequences (list): the sequence of each GT allele index without the anchor base: REF[1:], then
            ALT[1:] for each ALT, with "*" for a spanning deletion.
        unique_alleles (str): the TRViz allele_data string, "seq|composition|count|isRef[|skipReason]" records
            joined by ";". Each sequence appears in one record, whose count is the number of called alleles with it.

    Returns:
        list: one string per sample: the row id (0-based position in unique_alleles) of each allele in GT order,
        joined by ",", with "." for a missing allele, or "." when no allele is called.

    Raises:
        ValueError: if an allele's sequence isn't in unique_alleles, or the number of alleles with each row id
            differs from that record's count.
    """
    row_id_by_sequence = {}
    expected_counts = []
    for row_id, allele_record in enumerate(unique_alleles.split(";")):
        allele_record_fields = allele_record.split("|")
        if allele_record_fields[0] in row_id_by_sequence:
            raise ValueError(f"unique_alleles lists the sequence {allele_record_fields[0][:50]!r} twice")
        row_id_by_sequence[allele_record_fields[0]] = row_id
        expected_counts.append(int(allele_record_fields[2]))

    observed_counts = [0] * len(expected_counts)
    row_ids_of_each_sample = []
    for genotype in genotypes:
        alleles = GENOTYPE_SEPARATOR_REGEX.split(genotype)
        if all(allele in (".", "") for allele in alleles):
            row_ids_of_each_sample.append(".")
            continue
        row_ids = []
        for allele in alleles:
            if allele in (".", ""):
                row_ids.append(".")
                continue
            sequence = allele_sequences[int(allele)]
            if sequence not in row_id_by_sequence:
                raise ValueError(f"The sequence of allele {allele} ({sequence[:50]!r}) isn't in unique_alleles")
            row_id = row_id_by_sequence[sequence]
            observed_counts[row_id] += 1
            row_ids.append(str(row_id))
        row_ids_of_each_sample.append(",".join(row_ids))

    if observed_counts != expected_counts:
        raise ValueError(f"Allele counts from the genotypes {observed_counts} differ from the counts in "
                         f"unique_alleles {expected_counts}")
    return row_ids_of_each_sample


def compute_purity_and_methylation_fields_of_record(record):
    """Returns the LocusIds that get purity and methylation values in this record, and each sample's two fields.

    These follow compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py, which skips a record with
    more than one motif or without AL or AP in FORMAT, and writes rows only for the record's constituent LocusIds that
    end with "-{motif}".

    Returns:
        tuple: (set of LocusIds, list of purity fields, list of methylation fields), the lists one string per sample
        in code order, each cell written as "repeat_count/binned_value" and joined by ",". The set is empty and the
        lists are None when the record gets no purity or methylation values.
    """
    motifs = record["motifs"]
    format_keys = record["format_keys"]
    if "," in motifs or "AL" not in format_keys or "AP" not in format_keys:
        return set(), None, None
    locus_ids = {locus_id for locus_id in parse_constituent_locus_ids(record["trid"], record["struc"])
                 if locus_id.endswith(f"-{motifs}")}
    if not locus_ids:
        return set(), None, None

    al_index = format_keys.index("AL")
    ap_index = format_keys.index("AP")
    am_index = format_keys.index("AM") if "AM" in format_keys else None
    purity_fields = []
    methylation_fields = []
    for sample_field in record["sample_fields"]:
        purity_cells, methylation_cells = extract_purity_and_methylation_cells_from_sample_field(
            sample_field, al_index, ap_index, am_index, len(motifs))
        purity_fields.append(",".join(f"{repeat_count}/{binned_value}" for repeat_count, binned_value in purity_cells))
        methylation_fields.append(
            ",".join(f"{repeat_count}/{binned_value}" for repeat_count, binned_value in methylation_cells))
    return locus_ids, purity_fields, methylation_fields


def build_rows_for_record(record, locus_ids, lps_cells_by_locus_id, locus_ids_with_total_length,
                          allele_data_by_locus_id, samples):
    """Yields the output rows of one VCF record.

    Args:
        record (dict): a parsed VCF record (see parse_vcf_record_line).
        locus_ids (list): the LocusIds to write rows for, in order.
        lps_cells_by_locus_id (dict): locus_id -> its LPS table row's cells in code order, for the LocusIds that have
            an LPS row in this record.
        locus_ids_with_total_length (set): the LocusIds whose total_length fields are filled in. The others get an
            empty total_length for every sample.
        allele_data_by_locus_id (dict): locus_id -> its TRViz allele_data string, for the LocusIds that have one.
        samples (list): (code, sample_id, population, sex chromosomes) tuples in code order.

    Yields:
        tuple: (LocusId, interval, the row's tab-separated columns without a newline)
    """
    chrom, pos, end, trid = record["chrom"], record["pos"], record["end"], record["trid"]
    interval = f"{chrom}:{pos}-{end}"
    vc = parse_struc_vc_span(record["struc"], trid, chrom, pos, end)
    sample_count = len(samples)
    codes = [sample[0] for sample in samples]
    populations = [sample[2] for sample in samples]
    sexes = [sample[3] for sample in samples]
    empty_fields = [""] * sample_count

    # The VCF values the converters read with bcftools query "%GT" and "%AL", which print "." for a missing value
    format_keys = record["format_keys"]
    gt_index = format_keys.index("GT")
    al_index = format_keys.index("AL") if "AL" in format_keys else None
    sample_values = [sample_field.split(":") for sample_field in record["sample_fields"]]
    genotypes = [values[gt_index] if gt_index < len(values) else "." for values in sample_values]
    allele_lengths = [values[al_index] if al_index is not None and al_index < len(values) else "."
                      for values in sample_values]
    allele_sequences = [record["ref"][1:]] + [alt if alt == "*" else alt[1:] for alt in record["alts"]]

    locus_ids_with_purity, purity_fields, methylation_fields = compute_purity_and_methylation_fields_of_record(record)
    total_length_fields_by_motif_length = {}
    for locus_id in locus_ids:
        parsed_locus_id = parse_trid(locus_id)
        if parsed_locus_id is None or not parsed_locus_id[3]:
            raise ValueError(f"LocusId {locus_id!r} isn't in chrom-start-end-motif form")
        motif_length = len(parsed_locus_id[3])
        if locus_id not in locus_ids_with_total_length:
            total_length_fields = empty_fields
        else:
            if motif_length not in total_length_fields_by_motif_length:
                total_length_fields_by_motif_length[motif_length] = [
                    convert_sample_field_to_total_lengths_in_repeats(f"{genotype}:{allele_length}", motif_length)
                    for genotype, allele_length in zip(genotypes, allele_lengths)]
            total_length_fields = total_length_fields_by_motif_length[motif_length]

        unique_alleles = allele_data_by_locus_id.get(locus_id, "")
        if unique_alleles:
            row_id_fields = compute_allele_sequence_row_ids(genotypes, allele_sequences, unique_alleles)
        else:
            row_id_fields = empty_fields

        has_purity = locus_id in locus_ids_with_purity
        per_sample_entries = ";".join("|".join(entry_fields) for entry_fields in zip(
            codes, populations, sexes,
            lps_cells_by_locus_id.get(locus_id, empty_fields),
            total_length_fields,
            row_id_fields,
            purity_fields if has_purity else empty_fields,
            methylation_fields if has_purity else empty_fields))
        yield locus_id, interval, "\t".join(
            [chrom, str(pos), str(end), locus_id, interval, vc, trid, per_sample_entries, unique_alleles])


def build_rows_for_records_at_one_position(group, metadata, lps_row_offsets, lps_file, lps_column_of_each_sample,
                                           locus_ids_in_variation_clusters, samples, counts):
    """Yields the output rows of the VCF records that share a POS, keeping one record per (LocusId, interval).

    When two records give the same (LocusId, interval), the one with the smaller TRID is kept.

    A row's total_length fields are filled in only when the total-length table has a row for it. That table gets no
    row for any LocusId of a record that convert_record_to_rows skips (a single-locus record whose LocusId a
    variation cluster record covers), and none for a LocusId the interval metadata doesn't attach to the record,
    since the LPS converter then has no LocusId to give the record's values to. The LocusIds the metadata attaches are
    the ones with an LPS row, since every metadata key has one.

    Args:
        group (list): (record, allele_data_by_locus_id) pairs from join_vcf_records_with_trviz_rows.
        metadata (dict): (trid, motif) -> (interval, vc, [locus_id, ...]) from load_vcf_trid_metadata.
        lps_row_offsets (dict): (trid, motif) -> byte offset of the row in lps_file.
        lps_file (file): the chromosome's uncompressed LPS table, opened in binary mode.
        lps_column_of_each_sample (list): for each sample in code order, its column in the LPS table.
        locus_ids_in_variation_clusters (set): the LocusIds of this chromosome that a variation cluster record of the
            interval metadata covers.
        samples (list): (code, sample_id, population, sex chromosomes) tuples in code order.
        counts (collections.Counter): records without rows, dropped duplicate pairs and rows without total_length
            values are counted here.

    Yields:
        tuple: (LocusId, interval, the row's tab-separated columns without a newline)
    """
    records_with_locus_ids = []
    smallest_trid_by_locus_id_and_end = {}
    for record, allele_data_by_locus_id in group:
        lps_row_offset_by_locus_id = find_lps_rows_of_record(record, metadata, lps_row_offsets)
        locus_ids = list(dict.fromkeys(list(allele_data_by_locus_id) + list(lps_row_offset_by_locus_id)))
        if not locus_ids:
            counts["records_without_rows"] += 1
        for locus_id in locus_ids:
            key = (locus_id, record["end"])
            if key in smallest_trid_by_locus_id_and_end:
                counts["duplicate_locus_id_and_interval_pairs_dropped"] += 1
                if record["trid"] >= smallest_trid_by_locus_id_and_end[key]:
                    continue
            smallest_trid_by_locus_id_and_end[key] = record["trid"]
        records_with_locus_ids.append((record, allele_data_by_locus_id, lps_row_offset_by_locus_id, locus_ids))

    for record, allele_data_by_locus_id, lps_row_offset_by_locus_id, locus_ids in records_with_locus_ids:
        kept_locus_ids = [locus_id for locus_id in locus_ids
                          if smallest_trid_by_locus_id_and_end[(locus_id, record["end"])] == record["trid"]]
        lps_cells_by_line_offset = {}
        lps_cells_by_locus_id = {}
        for locus_id in kept_locus_ids:
            if locus_id in lps_row_offset_by_locus_id:
                line_offset = lps_row_offset_by_locus_id[locus_id]
                if line_offset not in lps_cells_by_line_offset:
                    lps_cells_by_line_offset[line_offset] = read_lps_cells_in_code_order(
                        lps_file, line_offset, lps_column_of_each_sample)
                lps_cells_by_locus_id[locus_id] = lps_cells_by_line_offset[line_offset]

        # convert_record_to_rows returns no rows for a record whose values the total-length table leaves out. Given
        # no sample fields, it only makes that decision.
        if not convert_record_to_rows(record["trid"], record["motifs"], record["struc"], [],
                                      locus_ids_in_variation_clusters):
            locus_ids_with_total_length = set()
            counts["rows_without_total_length_because_a_variation_cluster_record_covers_the_locus"] += len(
                kept_locus_ids)
        else:
            locus_ids_with_total_length = set(lps_row_offset_by_locus_id)
            counts["rows_without_total_length_because_the_interval_metadata_does_not_attach_the_locus"] += sum(
                locus_id not in locus_ids_with_total_length for locus_id in kept_locus_ids)
        yield from build_rows_for_record(record, kept_locus_ids, lps_cells_by_locus_id, locus_ids_with_total_length,
                                         allele_data_by_locus_id, samples)


def get_peak_memory_bytes():
    """Returns this process's peak resident memory in bytes."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def write_rows_of_chromosome_to_gzip_members(chrom, vcf_path, lps_path, interval_metadata_path,
                                             locus_ids_in_variation_clusters, shard_paths, samples, regions,
                                             data_chunk_path, row_index_chunk_path):
    """Writes one chromosome's output rows, each as its own gzip member, and a row index of them.

    Deletes lps_path and interval_metadata_path once it has read them, so the temporary files of finished
    chromosomes don't take disk space while the other chromosomes run.

    Args:
        chrom (str): chromosome without "chr".
        vcf_path (Path): the bgzipped, tabix-indexed TRGT VCF.
        lps_path (Path): this chromosome's rows of the LPS table, uncompressed, starting with the header line.
            Deleted at the end.
        interval_metadata_path (Path): this chromosome's rows of the interval metadata TSV, starting with its header.
            Deleted once loaded.
        locus_ids_in_variation_clusters (set): the LocusIds of this chromosome that a variation cluster record of the
            whole-genome interval metadata covers.
        shard_paths (list): the TRViz parquet shards, sorted by first record number.
        samples (list): (code, sample_id, population, sex chromosomes) tuples in code order.
        regions (list): (start, end) regions to keep records from, or an empty list for the whole chromosome.
        data_chunk_path (Path): the rows' gzip members are written here, in row order, without a header.
        row_index_chunk_path (Path): an uncompressed TSV with one line per row, in row order: locus start, locus end,
            LocusId, interval, the byte offset of the row's gzip member in data_chunk_path, and the member's length.

    Returns:
        tuple: (chrom, dict of counts, including peak_memory_bytes and seconds)
    """
    start_time = time.time()
    counts = collections.Counter()
    metadata, multi_record_keys = load_vcf_trid_metadata(interval_metadata_path)
    interval_metadata_path.unlink()
    lps_row_offsets = index_lps_rows_by_trid_and_motif(lps_path, metadata, multi_record_keys, counts)
    keys_without_lps_row = [key for key in metadata if key not in lps_row_offsets]
    if keys_without_lps_row:
        raise ValueError(f"{len(keys_without_lps_row):,d} (trid, motif) keys of the interval metadata on chromosome "
                         f"{chrom} have no LPS table row, e.g. {keys_without_lps_row[:3]}; the inputs are out of sync")

    with open(lps_path, "rb") as lps_file:
        lps_sample_ids = lps_file.readline().decode().strip().split("\t")[2:]
    lps_column_by_sample_id = {sample_id: 2 + i for i, sample_id in enumerate(lps_sample_ids)}
    lps_column_of_each_sample = [lps_column_by_sample_id[sample[1]] for sample in samples]

    tabix_file = pysam.TabixFile(str(vcf_path))
    vcf_column_by_sample_id = {sample_id: 9 + i for i, sample_id in enumerate(read_vcf_sample_ids(vcf_path))}
    vcf_column_of_each_sample = [vcf_column_by_sample_id[sample[1]] for sample in samples]
    contig_by_chrom = {remove_chr_prefix(contig): contig for contig in tabix_file.contigs}

    with open(lps_path, "rb") as lps_file, open(data_chunk_path, "wb") as data_chunk_file, \
            open(row_index_chunk_path, "wt") as row_index_chunk_file:
        records = (parse_vcf_record_line(line, vcf_column_of_each_sample)
                   for line in iterate_vcf_lines_of_chromosome(tabix_file, contig_by_chrom[chrom], regions))
        joined_records = join_vcf_records_with_trviz_rows(
            records, iterate_trviz_rows_of_chromosome(shard_paths, chrom, regions), counts)
        row_byte_offset = 0
        for group in group_records_by_position(joined_records):
            counts["records"] += len(group)
            for locus_id, interval, row in build_rows_for_records_at_one_position(
                    group, metadata, lps_row_offsets, lps_file, lps_column_of_each_sample,
                    locus_ids_in_variation_clusters, samples, counts):
                row_gzip_member = gzip.compress((row + "\n").encode(), compresslevel=ROW_GZIP_COMPRESSION_LEVEL,
                                                mtime=0)
                data_chunk_file.write(row_gzip_member)
                _, locus_start, locus_end, _ = parse_trid(locus_id)
                row_index_chunk_file.write(f"{locus_start}\t{locus_end}\t{locus_id}\t{interval}\t{row_byte_offset}\t"
                                           f"{len(row_gzip_member)}\n")
                row_byte_offset += len(row_gzip_member)
                counts["rows_written"] += 1
    lps_path.unlink()

    counts["peak_memory_bytes"] = get_peak_memory_bytes()
    counts["seconds"] = round(time.time() - start_time)
    print(f"Chromosome {chrom}: wrote {counts['rows_written']:,d} rows from {counts['records']:,d} records in "
          f"{counts['seconds']:,d} seconds", flush=True)
    return chrom, dict(counts)


def build_data_file_header_text(samples, input_vcf, input_lps_table):
    """Returns the data file's header lines, each ending with a newline."""
    return "".join([
        f"##HPRC256_sample_ids_in_code_order={','.join(sample[1] for sample in samples)}\n",
        f"##source_vcf={Path(input_vcf).name}\n",
        f"##source_lps_table={Path(input_lps_table).name}\n",
        f"##source_trviz_parquet_shards={TRVIZ_PARQUET_SHARDS_URL}\n",
        f"##per_sample_entry_fields={'|'.join(PER_SAMPLE_ENTRY_FIELDS)}\n",
        "#" + "\t".join(OUTPUT_COLUMNS) + "\n",
    ])


def build_row_index_header_text(samples, data_file_name):
    """Returns the row index's header lines, each ending with a newline."""
    return "".join([
        f"##HPRC256_sample_ids_in_code_order={','.join(sample[1] for sample in samples)}\n",
        f"##data_file={data_file_name}\n",
        "#" + "\t".join(ROW_INDEX_COLUMNS) + "\n",
    ])


def get_row_index_path(data_file_path):
    """Returns the row index path for a data file path: ".tsv.gz" replaced by ".row_offsets.tsv.gz"."""
    data_file_path = Path(data_file_path)
    if not data_file_path.name.endswith(".tsv.gz"):
        raise ValueError(f"The output path {data_file_path} doesn't end with .tsv.gz")
    return data_file_path.with_name(data_file_path.name.removesuffix(".tsv.gz") + ".row_offsets.tsv.gz")


def concatenate_chunks_into_data_file_and_row_index(data_file_header_text, row_index_header_text, chromosomes,
                                                    data_chunk_paths, row_index_chunk_paths, data_file_path,
                                                    row_index_path):
    """Writes the data file and the bgzipped row index from each chromosome's chunks, deleting each chunk once it is
    read.

    The data file is the header's gzip member followed by the chromosomes' data chunks in output order. The row
    index gets each row's offset in the data file, sorted by chromosome, locus start, locus end, LocusId and interval.

    Args:
        data_file_header_text (str): the data file's header lines.
        row_index_header_text (str): the row index's header lines.
        chromosomes (list): the chromosomes, in output order.
        data_chunk_paths (dict): chrom -> the file of that chromosome's row gzip members.
        row_index_chunk_paths (dict): chrom -> that chromosome's row index lines, with offsets within its data chunk.
        data_file_path (Path): where to write the data file.
        row_index_path (Path): where to write the bgzipped row index.

    Raises:
        ValueError: if the rows' gzip members aren't contiguous: each row's offset must be the previous row's offset
            plus its length, the first row's offset the header member's length, and the data file's size the last
            row's offset plus its length.
    """
    header_gzip_member = gzip.compress(data_file_header_text.encode(), compresslevel=ROW_GZIP_COMPRESSION_LEVEL,
                                       mtime=0)
    with open(data_file_path, "wb") as data_file, open(row_index_path, "wb") as row_index_file:
        bgzip_process = subprocess.Popen(["bgzip", "-c"], stdin=subprocess.PIPE, stdout=row_index_file, text=True)
        try:
            bgzip_process.stdin.write(row_index_header_text)
            data_file.write(header_gzip_member)
            next_row_byte_offset = len(header_gzip_member)
            for chrom in chromosomes:
                data_chunk_start = data_file.tell()
                with open(data_chunk_paths[chrom], "rb") as data_chunk_file:
                    shutil.copyfileobj(data_chunk_file, data_file)
                data_chunk_paths[chrom].unlink()

                row_index_rows = []
                with open(row_index_chunk_paths[chrom]) as row_index_chunk_file:
                    for line in row_index_chunk_file:
                        locus_start, locus_end, locus_id, interval, offset_in_chunk, length = \
                            line.rstrip("\n").split("\t")
                        row_byte_offset = data_chunk_start + int(offset_in_chunk)
                        if row_byte_offset != next_row_byte_offset:
                            raise ValueError(f"The gzip member of {locus_id} {interval} starts at byte "
                                             f"{row_byte_offset}, not right after the previous one at byte "
                                             f"{next_row_byte_offset}")
                        next_row_byte_offset += int(length)
                        row_index_rows.append(
                            (int(locus_start), int(locus_end), locus_id, interval, row_byte_offset, int(length)))
                row_index_chunk_paths[chrom].unlink()
                if data_file.tell() != next_row_byte_offset:
                    raise ValueError(f"Chromosome {chrom}'s rows end at byte {next_row_byte_offset}, but its data "
                                     f"chunk ends at byte {data_file.tell()}")
                for row_index_row in sorted(row_index_rows):
                    bgzip_process.stdin.write("\t".join([chrom] + [str(value) for value in row_index_row]) + "\n")
        finally:
            bgzip_process.stdin.close()
            bgzip_return_code = bgzip_process.wait()
    if bgzip_return_code != 0:
        raise RuntimeError(f"bgzip failed with exit code {bgzip_return_code} while writing {row_index_path}")
    if data_file_path.stat().st_size != next_row_byte_offset:
        raise ValueError(f"{data_file_path} has {data_file_path.stat().st_size:,d} bytes, but its last row ends at "
                         f"byte {next_row_byte_offset:,d}")


def choose_chromosomes_to_process(vcf_contigs, requested_chromosomes, regions_by_chrom):
    """Returns the chromosomes to process, in output order.

    Args:
        vcf_contigs (list): the contigs in the VCF's tabix index.
        requested_chromosomes (list): chromosomes to process, or None for every chromosome in the VCF.
        regions_by_chrom (dict): chrom -> regions. When not empty, only chromosomes with a region are processed.

    Raises:
        ValueError: if a requested chromosome or a region's chromosome isn't in the VCF or isn't one of 1 to 22,
            X, Y, M, or no chromosome is left to process.
    """
    vcf_chromosomes = {remove_chr_prefix(contig) for contig in vcf_contigs}
    other_contigs = sorted(vcf_chromosomes - set(CHROMOSOMES_IN_OUTPUT_ORDER))
    if other_contigs:
        print(f"WARNING: skipping {len(other_contigs)} VCF contigs that aren't chromosomes 1 to 22, X, Y or M: "
              f"{', '.join(other_contigs[:10])}")

    chromosomes = [chrom for chrom in CHROMOSOMES_IN_OUTPUT_ORDER if chrom in vcf_chromosomes]
    for chrom in list(requested_chromosomes or []) + list(regions_by_chrom):
        if chrom not in chromosomes:
            raise ValueError(f"Chromosome {chrom!r} isn't in the VCF or isn't one of 1 to 22, X, Y, M")
    if requested_chromosomes:
        chromosomes = [chrom for chrom in chromosomes if chrom in set(requested_chromosomes)]
    if regions_by_chrom:
        chromosomes = [chrom for chrom in chromosomes if chrom in regions_by_chrom]
    if not chromosomes:
        raise ValueError("No chromosome is left to process")
    return chromosomes


def write_per_sample_tsv(input_vcf, input_lps_table, input_interval_metadata_tsv, sample_metadata_tsv,
                         trviz_parquet_shards_dir, output_tsv, chromosomes=None, regions=(), n_processes=3,
                         temp_dir=None, expected_sample_count=256):
    """Writes the data file, the row index and the row index's tabix index. See the module docstring for the format.

    Args:
        input_vcf (str or Path): the bgzipped, tabix-indexed unique-TRID TRGT VCF.
        input_lps_table (str or Path): the gzipped LPS table made from that VCF.
        input_interval_metadata_tsv (str or Path): the gzipped (trid, locus_id, motif, interval, vc) TSV of that VCF.
        sample_metadata_tsv (str or Path): TSV with SampleId, Population and Sex columns.
        trviz_parquet_shards_dir (str or Path): directory holding the TRViz shard_<first>_<last>.parquet files.
        output_tsv (str or Path): the data file path, ending with ".tsv.gz". The row index is written next to it (see
            get_row_index_path).
        chromosomes (list): chromosomes to process (without "chr"), or None for all.
        regions (list): "chrom:start-end" strings; when given, only records whose POS lies in one are kept.
        n_processes (int): how many chromosomes to process at once.
        temp_dir (str or Path): where to create the temporary directory for intermediate files. Defaults to the
            output's directory.
        expected_sample_count (int): the number of samples the inputs must have.

    Returns:
        dict: chrom -> counts.
    """
    output_tsv = Path(output_tsv)
    row_index_path = get_row_index_path(output_tsv)
    samples = build_sample_table(read_vcf_sample_ids(input_vcf), read_lps_table_sample_ids(input_lps_table),
                                 read_sample_metadata(sample_metadata_tsv), expected_sample_count)
    regions_by_chrom = parse_regions(regions)
    chromosomes = choose_chromosomes_to_process(pysam.TabixFile(str(input_vcf)).contigs, chromosomes,
                                                regions_by_chrom)
    shard_paths = list_trviz_parquet_shards_in_record_order(trviz_parquet_shards_dir)
    print(f"Processing chromosomes {', '.join(chromosomes)} with {len(samples)} samples and "
          f"{len(shard_paths)} TRViz parquet shards")

    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    temp_parent_dir = Path(temp_dir) if temp_dir else output_tsv.parent
    temp_parent_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"{output_tsv.name}.temp_", dir=temp_parent_dir) as temp_subdir:
        temp_subdir = Path(temp_subdir)
        print(f"Splitting {input_lps_table} and {input_interval_metadata_tsv} by chromosome")
        _, lps_paths, lps_rows_with_unparseable_trid = split_table_by_chromosome_of_trid(
            input_lps_table, chromosomes, temp_subdir, "lps_table")
        metadata_header, metadata_paths, metadata_rows_with_unparseable_trid = split_table_by_chromosome_of_trid(
            input_interval_metadata_tsv, chromosomes, temp_subdir, "interval_metadata")
        if metadata_header.split("\t") != INTERVAL_METADATA_COLUMNS:
            raise ValueError(f"{input_interval_metadata_tsv} columns are {metadata_header.split()}, expected "
                             f"{INTERVAL_METADATA_COLUMNS}")
        locus_ids_in_variation_clusters_by_chrom = read_locus_ids_in_variation_clusters_by_chromosome(
            input_interval_metadata_tsv, chromosomes)

        data_chunk_paths = {chrom: temp_subdir / f"rows.{chrom}.gzip_members" for chrom in chromosomes}
        row_index_chunk_paths = {chrom: temp_subdir / f"row_index.{chrom}.tsv" for chrom in chromosomes}
        # Larger chromosomes first, so the last ones to finish are small
        arguments_for_each_chromosome = [
            (chrom, input_vcf, lps_paths[chrom], metadata_paths[chrom], locus_ids_in_variation_clusters_by_chrom[chrom],
             shard_paths, samples, regions_by_chrom.get(chrom, []), data_chunk_paths[chrom],
             row_index_chunk_paths[chrom])
            for chrom in sorted(chromosomes, key=lambda chrom: -lps_paths[chrom].stat().st_size)]
        # One process per chromosome, so each one's peak memory is its own
        with multiprocessing.Pool(n_processes, maxtasksperchild=1) as pool:
            counts_by_chrom = dict(pool.starmap(write_rows_of_chromosome_to_gzip_members,
                                                arguments_for_each_chromosome, chunksize=1))

        # Both files are written in the temporary directory first, so a failure leaves no partial output
        temp_data_file_path = temp_subdir / output_tsv.name
        temp_row_index_path = temp_subdir / row_index_path.name
        concatenate_chunks_into_data_file_and_row_index(
            build_data_file_header_text(samples, input_vcf, input_lps_table),
            build_row_index_header_text(samples, output_tsv.name), chromosomes, data_chunk_paths,
            row_index_chunk_paths, temp_data_file_path, temp_row_index_path)
        shutil.move(temp_data_file_path, output_tsv)
        shutil.move(temp_row_index_path, row_index_path)
    subprocess.run(["tabix", "-f", "-p", "bed", str(row_index_path)], check=True)

    print_counts(counts_by_chrom, chromosomes, lps_rows_with_unparseable_trid, metadata_rows_with_unparseable_trid)
    print(f"Wrote {output_tsv}, {row_index_path} and {row_index_path}.tbi")
    return counts_by_chrom


def print_counts(counts_by_chrom, chromosomes, lps_rows_with_unparseable_trid, metadata_rows_with_unparseable_trid):
    """Prints each chromosome's counts and their totals."""
    count_names = ["rows_written", "records", "records_joined_with_trviz_rows", "records_without_trviz_rows",
                   "records_without_rows", "duplicate_locus_id_and_interval_pairs_dropped",
                   "rows_without_total_length_because_a_variation_cluster_record_covers_the_locus",
                   "rows_without_total_length_because_the_interval_metadata_does_not_attach_the_locus",
                   "lps_rows_skipped_because_their_key_matches_more_than_one_vcf_record",
                   "lps_rows_skipped_because_their_key_is_not_in_the_interval_metadata",
                   "lps_rows_skipped_because_they_repeat_an_earlier_row_exactly"]
    for chrom in chromosomes:
        counts = counts_by_chrom[chrom]
        print(f"Chromosome {chrom}: " + ", ".join(f"{name} {counts.get(name, 0):,d}" for name in count_names)
              + f", peak memory {counts['peak_memory_bytes'] / 2**20:,.0f} MiB, {counts['seconds']:,d} seconds")
    print("Totals (the lps_rows_skipped counts cover each processed chromosome's whole LPS table):")
    for name in count_names:
        print(f"  {name}: {sum(counts_by_chrom[chrom].get(name, 0) for chrom in chromosomes):,d}")
    print(f"  lps_rows_skipped_because_their_trid_does_not_parse: {lps_rows_with_unparseable_trid:,d}")
    print(f"  interval_metadata_rows_skipped_because_their_trid_does_not_parse: "
          f"{metadata_rows_with_unparseable_trid:,d}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-vcf", type=Path, default=DEFAULT_INPUT_DIR / "trgt-hprc.unique_trids.vcf.gz",
                        help="Bgzipped, tabix-indexed unique-TRID TRGT VCF")
    parser.add_argument("--input-lps-table", type=Path,
                        default=DEFAULT_INPUT_DIR / "hprc-strict-lps.unique_trids.txt.gz",
                        help="Gzipped LPS table made from --input-vcf by run_strict_lps_on_HPRC256_TRGT_vcf.sh")
    parser.add_argument("--input-interval-metadata-tsv", type=Path,
                        default=DEFAULT_INPUT_DIR / "trgt-hprc.unique_trids.interval_metadata.tsv.gz",
                        help="Gzipped (trid, locus_id, motif, interval, vc) TSV of --input-vcf")
    parser.add_argument("--sample-metadata-tsv", type=Path, default=DEFAULT_INPUT_DIR / "1kGP_metadata.tsv",
                        help="TSV with SampleId, Population and Sex columns")
    parser.add_argument("--trviz-parquet-shards-dir", type=Path,
                        default=DEFAULT_INPUT_DIR / "trviz_decomposed_alleles_shards.20260520_210653",
                        help=f"Directory holding a copy of the TRViz parquet shards in {TRVIZ_PARQUET_SHARDS_URL}")
    parser.add_argument("--output-tsv", type=Path,
                        default=DEFAULT_INPUT_DIR / (
                            "HPRC256_per_sample_values_and_allele_sequences_by_locus.strict_lps.tsv.gz"),
                        help="The data file path, ending with .tsv.gz. The row index is written next to it, with "
                             ".tsv.gz replaced by .row_offsets.tsv.gz, and its tabix index next to that")
    parser.add_argument("--chromosomes", help="Comma-separated chromosomes to process, e.g. 21,X. Default: all "
                                              "chromosomes in the VCF, in the order 1 to 22, X, Y, M")
    parser.add_argument("--region", action="append", default=[],
                        help="Keep only records whose POS lies in this chrom:start-end region (inclusive). Can be "
                             "repeated")
    parser.add_argument("--n-processes", type=int, default=3, help="How many chromosomes to process at once")
    parser.add_argument("--temp-dir", type=Path,
                        help="Where to create the temporary directory for intermediate files. Default: the output's "
                             "directory")
    args = parser.parse_args()

    chromosomes = [remove_chr_prefix(chrom.strip()) for chrom in args.chromosomes.split(",")] \
        if args.chromosomes else None
    write_per_sample_tsv(args.input_vcf, args.input_lps_table, args.input_interval_metadata_tsv,
                         args.sample_metadata_tsv, args.trviz_parquet_shards_dir, args.output_tsv,
                         chromosomes=chromosomes, regions=args.region, n_processes=args.n_processes,
                         temp_dir=args.temp_dir)


if __name__ == "__main__":
    main()
