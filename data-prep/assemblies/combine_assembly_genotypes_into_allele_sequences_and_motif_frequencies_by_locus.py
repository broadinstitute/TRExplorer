"""Combine the Asm305 genomes' tandem repeat genotypes into per-locus allele lists, per-genome entries, allele size
histograms and statistics, and motif counts.

Input: one genotype TSV per genome, written by str-truth-set-v2's filter_vcfs_v2/run_filter_vcf_to_tandem_repeats.py
with `str_analysis.filter_vcf_to_tandem_repeats genotype` on the TRExplorer v2.1 catalog (one row per catalog locus
inside the genome's dipcall confident regions and outside CenSat regions other than ct), listed in a manifest TSV with
the columns sample_id and genotype_tsv; and the genome population and sex table (Asm305_genome_population_and_sex.tsv,
written by write_Asm305_genome_population_and_sex_table.py).

Three subcommands, run in this order (run_combine_assembly_genotypes_on_hail_batch.py runs the first two on Hail
Batch):

1. split-sample-by-chromosome: writes one genome's rows to one gzipped file per chromosome, keeping only the columns
   used here: LocusId (without "chr"), Zygosity, NoCallReason, Allele1Sequence and Allele2Sequence.
2. combine-chromosome: reads the split files of every genome in the manifest for one chromosome together, locus by
   locus, and for each locus with at least one called haplotype writes a row of the allele table (as its own gzip
   member, plus a row index line giving its byte offset), a row of allele size histograms and statistics, and a motif
   frequencies row when any piece is counted.
3. concatenate-chromosomes (local): joins the chromosomes' outputs into the allele table data file, its bgzipped and
   tabix-indexed row index, the allele size histograms and statistics TSV, and the motif frequencies TSV.

LPS: an allele's longest pure segment is the longest run of exact copies of the LocusId's motif in it, starting at any
position (compute_longest_pure_segment_repeat_count in bigquery-proxy/longest_pure_segment_utils.py), so it is what
users see in the allele sequences. It differs from HPRC256's LPS values at complex loci: those come from trgt-lps
0.11.0, which can join runs across interruptions (TRExplorer issue #28: at TYMS, 18-666891-667632-GATGGT, its median is
20, though no allele has more than 11 exact GATGGT copies in a row).

Haplotypes: a genome adds 2 haplotypes at a locus where its Zygosity is HOM or HET (Allele1Sequence and
Allele2Sequence; an empty sequence there is a called allele with no bases), 1 where it is HEMI (the non-empty one of
the two sequences, or an empty allele when both are empty), and none where NoCallReason is set, where Zygosity is empty,
or where the genome has no row (the locus is outside its confident regions or overlaps a CenSat region other than ct).

The allele table has the layout of the HPRC256 per-sample data file that the hprc256-locus-lookup service reads (see
data-prep/hprc-lps/write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py), with these values:
    chrom, start_0based, end_1based: the LocusId's chromosome (without "chr"), start and end
    LocusId: e.g. "4-93448788-93448861-CCCTT"
    interval: "{chrom}:{start_0based}-{end_1based}", the locus itself
    vc: empty
    trid: the LocusId
    per_sample_entries: one entry per genome of the manifest, in code order, joined by ";". Each entry has the 8
        fields of an HPRC256 entry, joined by "|":
            code: the genome's position among the manifest's sample ids sorted in plain string order, as HPRC256's
                are (so "HG00438" comes before "HG005"), in lowercase hexadecimal, zero-padded to the number of digits
                the last position needs (3 for 305 genomes: 000 to 130). The order of the manifest's rows changes no
                output; adding or removing a genome changes the codes of the genomes after it.
            population: AFR, AMR, EAS, EUR, SAS or MID, from the genome population and sex table
            sex: XX (female) or XY (male)
            lps: the LPS (see above) of each called haplotype's allele
            total_length: each called haplotype's allele length divided by the motif length, rounded down, as for
                HPRC256 (data-prep/hprc-lps/convert_TRGT_vcf_to_multisample_total_allele_length_table.py)
            allele_sequence_row_ids: the 0-based position in unique_alleles of each called haplotype's allele
            purity, methylation: empty
        The 3 per-haplotype fields list Allele1Sequence's value then Allele2Sequence's, joined by ",", for a HOM or HET
        genome, and 1 value for a HEMI genome, so they pair up by position. A genome with no called haplotype (a
        no-call, or no row at the locus) gets "." in all 3, as a no-call sample does in the HPRC256 data file.
    unique_alleles: allele records joined by ";", each "sequence|composition|count|is_ref" or
        "sequence|composition|count|is_ref|skip_reason". composition and skip_reason come from decompose_or_skip in
        data-prep/decompose_hprc_alleles.py with the LocusId's motif, as for HPRC256. The reference allele (hg38 from
        start_0based to end_1based, uppercased) is always listed, with count 0 when no haplotype carries it. The records
        are sorted by count (largest first), then with the reference allele first, then by sequence.
The data file's header lines are "##Asm305_sample_ids_in_code_order=<the sample ids in code order, comma-separated>",
"##allele_record_fields=sequence|composition|count|is_ref|skip_reason",
"##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation" and the
column header line. The row index's are "##Asm305_sample_ids_in_code_order=...", "##data_file=<the data file's name>"
and its column header line.

The allele size histograms and statistics TSV has one row per allele table row and the columns
ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS: LocusId, then for the LPS sizes (prefix Asm305_) and then for the total
lengths (prefix Asm305TotalLength_) the 24 values that the HPRC256 and HPRC256TotalLength catalog columns take from the
converter behind them, str-analysis's convert_multisample_LPS_table_to_allele_frequency_histograms.py, under the same
column names (AlleleHistogram from its AlleleSizeHistogram, MinAllele from Min, MaxAllele from Max, ModeAllele from
Mode, and the other 20 from fields of the same name; see ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS).
The values are those of the converter's compute_row, given the 1 or 2 sizes of each genome with a called haplotype and
each genome's sex, written as the converter writes them.

The motif frequencies TSV has the columns LocusId, Asm305_MotifFrequencies, Asm305_NumUniqueMotifs and
Asm305_NumHaplotypesCountedInMotifFrequencies, computed from unique_alleles by the HPRC256 counting functions in
data-prep/hprc-lps/compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py (see its docstring for the
rules), and one row per locus with at least one counted piece.

All gzip output has mtime 0, no file name and a fixed compression level, so the same inputs give the same bytes.

Usage:
    python3 combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py \\
        split-sample-by-chromosome --genotype-tsv HG00438.tandem_repeat_genotypes.tsv.gz --sample-id HG00438 \\
        --output-dir split
    python3 combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py \\
        combine-chromosome --chromosome 21 --genotype-tsvs-manifest Asm305_genotype_tsvs.tsv \\
        --genome-population-and-sex-tsv Asm305_genome_population_and_sex.tsv \\
        --split-files-dir split --reference-fasta hg38.fa --output-dir combined
    python3 combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py \\
        concatenate-chromosomes --genotype-tsvs-manifest Asm305_genotype_tsvs.tsv --combined-dir combined \\
        --output-dir Asm305_data_for_each_locus_page
"""

import argparse
import collections
import contextlib
import csv
import gzip
import heapq
import json
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import pysam
from str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms import compute_row

# The HPRC256 splitting and counting code is in data-prep/ and data-prep/hprc-lps/, and the LPS count in
# bigquery-proxy/. On Hail Batch, the job puts those files next to this one.
SCRIPT_DIR = Path(__file__).resolve().parent
for module_dir in [SCRIPT_DIR, SCRIPT_DIR.parent, SCRIPT_DIR.parent / "hprc-lps",
                   SCRIPT_DIR.parent.parent / "bigquery-proxy"]:
    if str(module_dir) not in sys.path:
        sys.path.append(str(module_dir))

from compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions import (  # noqa: E402
    count_motif_pieces_weighted_by_haplotype_count, count_motif_rows_without_other, format_motif_frequencies_string)
from decompose_hprc_alleles import decompose_or_skip  # noqa: E402
from longest_pure_segment_utils import compute_longest_pure_segment_repeat_count  # noqa: E402

DATASET_NAME = "Asm305"

CHROMOSOMES_IN_OUTPUT_ORDER = [str(c) for c in range(1, 23)] + ["X", "Y", "M"]

GENOTYPE_TSV_COLUMNS_USED = ["Chrom", "LocusId", "Zygosity", "NoCallReason", "Allele1Sequence", "Allele2Sequence"]

SPLIT_FILE_COLUMNS = ["LocusId", "Zygosity", "NoCallReason", "Allele1Sequence", "Allele2Sequence"]

# The columns of the HPRC256 per-sample data file (OUTPUT_COLUMNS of
# write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py), which the lookup service reads.
ALLELE_TABLE_COLUMNS = ["chrom", "start_0based", "end_1based", "LocusId", "interval", "vc", "trid",
                        "per_sample_entries", "unique_alleles"]

# The fields of an HPRC256 per-sample entry (PER_SAMPLE_ENTRY_FIELDS of
# write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py)
PER_SAMPLE_ENTRY_FIELDS = ["code", "population", "sex", "lps", "total_length", "allele_sequence_row_ids", "purity",
                           "methylation"]

# The lps, total_length, allele_sequence_row_ids, purity and methylation fields of the entry of a genome with no called
# haplotype at a locus, as the HPRC256 data file has them for a no-call sample (e.g. "02|EUR|XX|.|.|.||")
NO_CALLED_HAPLOTYPE_ENTRY_FIELDS = ".|.|.||"

# HPRC256's 5 populations, and MID (Middle Eastern), which only Asm305 has
POPULATIONS = ["AFR", "AMR", "EAS", "EUR", "SAS", "MID"]

# The sex field of a per-sample entry, as in the HPRC256 data file
SEX_TO_SEX_CHROMOSOMES = {"female": "XX", "male": "XY"}

GENOME_POPULATION_AND_SEX_COLUMNS_USED = ["sample_id", "population", "sex"]

MOTIF_FREQUENCIES_COLUMNS = ["LocusId", f"{DATASET_NAME}_MotifFrequencies", f"{DATASET_NAME}_NumUniqueMotifs",
                             f"{DATASET_NAME}_NumHaplotypesCountedInMotifFrequencies"]

# The values that the HPRC256 and HPRC256TotalLength catalog columns take from the output of str-analysis's
# convert_multisample_LPS_table_to_allele_frequency_histograms.py (see bigquery-proxy/load_bigquery_main_table.py), as
# (catalog column name without its dataset prefix, the compute_row field it comes from), in the catalog table's column
# order (MAIN_BIGQUERY_TABLE_COLUMNS of bigquery-proxy/global_constants.py). The catalog's other HPRC256 columns don't
# come from these fields: the loader ranks Stdev across loci for StdevRankByMotif, StdevRankTotalNumberByMotif and
# StdevRankPercentile, and takes NumIntervalsThatIncludeThisLocusId, NarrowestInterval and TotalLength_Interval from the
# converter's Interval column, which for Asm305 is always the locus itself.
ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS = [
    ("AlleleHistogram", "AlleleSizeHistogram"),
    ("BiallelicHistogram", "BiallelicHistogram"),
    ("MinAllele", "Min"),
    ("ModeAllele", "Mode"),
    ("Stdev", "Stdev"),
    ("Median", "Median"),
    ("99thPercentile", "99thPercentile"),
    ("MaxAllele", "Max"),
    ("ShortAllele99thPercentile", "ShortAllele99thPercentile"),
    ("ShortAlleleMax", "ShortAlleleMax"),
    ("HemiAllele99thPercentile", "HemiAllele99thPercentile"),
    ("HemiAlleleMax", "HemiAlleleMax"),
    ("ShortAlleleMin", "ShortAlleleMin"),
    ("ShortAlleleMode", "ShortAlleleMode"),
    ("ShortAlleleStdev", "ShortAlleleStdev"),
    ("ShortAlleleMedian", "ShortAlleleMedian"),
    ("ShortAlleleNumCalledAlleles", "ShortAlleleNumCalledAlleles"),
    ("HemiAlleleMin", "HemiAlleleMin"),
    ("HemiAlleleMode", "HemiAlleleMode"),
    ("HemiAlleleStdev", "HemiAlleleStdev"),
    ("HemiAlleleMedian", "HemiAlleleMedian"),
    ("HemiAlleleNumCalledAlleles", "HemiAlleleNumCalledAlleles"),
    ("UniqueAlleleLengths", "UniqueAlleleLengths"),
    ("NumCalledAlleles", "NumCalledAlleles"),
]

# The column name prefixes of the LPS and total length sizes, like HPRC256's "HPRC256_" and "HPRC256TotalLength_"
LPS_COLUMN_PREFIX = f"{DATASET_NAME}_"
TOTAL_LENGTH_COLUMN_PREFIX = f"{DATASET_NAME}TotalLength_"

ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS = ["LocusId"] + [
    f"{column_prefix}{column_suffix}"
    for column_prefix in (LPS_COLUMN_PREFIX, TOTAL_LENGTH_COLUMN_PREFIX)
    for column_suffix, _ in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS
]

ALLELE_RECORD_FIELDS = ["sequence", "composition", "count", "is_ref", "skip_reason"]

DIPLOID_ZYGOSITIES = {"HOM", "HET"}
HEMIZYGOUS_ZYGOSITY = "HEMI"

# zlib's default level, set explicitly because gzip's default differs between Python versions
GZIP_COMPRESSION_LEVEL = 6

PRINT_PROGRESS_EVERY_N_LOCI = 100_000


def remove_chr_prefix(name):
    """Returns a chromosome name or LocusId without a leading "chr"."""
    return name[3:] if name.startswith("chr") else name


def parse_locus_id(locus_id):
    """Splits a LocusId like "4-93448788-93448861-CCCTT" into (chrom, start_0based, end_1based, motif).

    Raises:
        ValueError: if the LocusId doesn't have the form chrom-start-end-motif.
    """
    locus_id_parts = locus_id.split("-", 3)
    if len(locus_id_parts) != 4:
        raise ValueError(f"LocusId {locus_id} doesn't have the form chrom-start-end-motif")
    chrom, start_0based, end_1based, motif = locus_id_parts
    return chrom, int(start_0based), int(end_1based), motif


def get_split_file_path(split_files_dir, sample_id, chrom):
    """Returns the path of one genome's split file for one chromosome."""
    return Path(split_files_dir) / f"{sample_id}.{chrom}.tsv.gz"


def get_combined_output_paths(combined_dir, chrom):
    """Returns the paths of one chromosome's combine-chromosome outputs, as a dict."""
    combined_dir = Path(combined_dir)
    return {
        "allele_table_rows": combined_dir / f"{chrom}.allele_table_rows.gzip_members",
        "allele_table_row_index": combined_dir / f"{chrom}.allele_table_row_index.tsv",
        "allele_size_histograms_and_statistics": combined_dir / f"{chrom}.allele_size_histograms_and_statistics.tsv",
        "motif_frequencies": combined_dir / f"{chrom}.motif_frequencies.tsv",
        "summary": combined_dir / f"{chrom}.summary.json",
    }


def open_gzip_file_for_deterministic_writing(path, exit_stack):
    """Opens a gzip file for writing with mtime 0, no file name and a fixed compression level.

    Args:
        path (Path): the file to write.
        exit_stack (contextlib.ExitStack): closes the file when it exits.

    Returns:
        gzip.GzipFile: open in binary mode.
    """
    raw_file = exit_stack.enter_context(open(path, "wb"))
    return exit_stack.enter_context(gzip.GzipFile(filename="", mode="wb", fileobj=raw_file, mtime=0,
                                                  compresslevel=GZIP_COMPRESSION_LEVEL))


def read_sample_ids_and_genotype_tsvs_from_manifest(genotype_tsvs_manifest_path):
    """Returns the manifest's (sample_id, genotype_tsv) pairs, in its order.

    Raises:
        ValueError: if the manifest lacks the sample_id or genotype_tsv column, or lists a sample id twice.
    """
    with open(genotype_tsvs_manifest_path) as manifest_file:
        reader = csv.DictReader(manifest_file, delimiter="\t")
        if not {"sample_id", "genotype_tsv"} <= set(reader.fieldnames or []):
            raise ValueError(f"{genotype_tsvs_manifest_path} needs the columns sample_id and genotype_tsv")
        sample_ids_and_genotype_tsvs = [(row["sample_id"], row["genotype_tsv"]) for row in reader]
    duplicate_sample_ids = sorted(sample_id for sample_id, count in collections.Counter(
        sample_id for sample_id, _ in sample_ids_and_genotype_tsvs).items() if count > 1)
    if duplicate_sample_ids:
        raise ValueError(f"{genotype_tsvs_manifest_path} lists these sample ids more than once: {duplicate_sample_ids}")
    return sample_ids_and_genotype_tsvs


def read_genome_population_and_sex_table(genome_population_and_sex_tsv_path, sample_ids):
    """Returns {sample_id: (population, sex)} from the genome population and sex table.

    Args:
        genome_population_and_sex_tsv_path (Path): TSV with the columns sample_id, population and sex, written by
            write_Asm305_genome_population_and_sex_table.py.
        sample_ids (list): the manifest's sample ids. The table must list exactly these genomes.

    Returns:
        dict: sample_id -> (population, "female" or "male").

    Raises:
        ValueError: if the table lacks a column, lists a genome twice, gives a genome a population not in POPULATIONS
            or a sex other than female or male, or doesn't list exactly the manifest's genomes.
    """
    population_and_sex_by_sample_id = {}
    with open(genome_population_and_sex_tsv_path, newline="") as genome_population_and_sex_file:
        reader = csv.DictReader(genome_population_and_sex_file, delimiter="\t")
        if not set(GENOME_POPULATION_AND_SEX_COLUMNS_USED) <= set(reader.fieldnames or []):
            raise ValueError(f"{genome_population_and_sex_tsv_path} needs the columns "
                             f"{GENOME_POPULATION_AND_SEX_COLUMNS_USED}")
        for row in reader:
            sample_id, population, sex = (row[column] for column in GENOME_POPULATION_AND_SEX_COLUMNS_USED)
            if sample_id in population_and_sex_by_sample_id:
                raise ValueError(f"{genome_population_and_sex_tsv_path} lists {sample_id} more than once")
            if population not in POPULATIONS:
                raise ValueError(f"{genome_population_and_sex_tsv_path} gives {sample_id} the population "
                                 f"{population!r}, which isn't one of {POPULATIONS}")
            if sex not in SEX_TO_SEX_CHROMOSOMES:
                raise ValueError(f"{genome_population_and_sex_tsv_path} gives {sample_id} the sex {sex!r}, which "
                                 f"isn't female or male")
            population_and_sex_by_sample_id[sample_id] = (population, sex)
    missing_sample_ids = [sample_id for sample_id in sample_ids if sample_id not in population_and_sex_by_sample_id]
    extra_sample_ids = sorted(set(population_and_sex_by_sample_id) - set(sample_ids))
    if missing_sample_ids or extra_sample_ids:
        raise ValueError(f"{genome_population_and_sex_tsv_path} doesn't list the manifest's genomes: it lacks "
                         f"{missing_sample_ids[:5]} ({len(missing_sample_ids)} in all) and has {extra_sample_ids[:5]} "
                         f"({len(extra_sample_ids)} in all), which the manifest doesn't list")
    return population_and_sex_by_sample_id


def sort_sample_ids_into_code_order(sample_ids):
    """Returns the sample ids in code order: sorted in plain string order, as HPRC256's are (build_sample_table in
    data-prep/hprc-lps/write_HPRC256_per_sample_values_and_allele_sequences_by_locus.py sorts them with sorted()). A
    genome's code is its position in this list, so the order of the manifest's rows changes no output, while adding or
    removing a genome changes the codes of the genomes after it."""
    return sorted(sample_ids)


def get_sample_code_width(sample_count):
    """Returns the number of lowercase hexadecimal digits of each sample's code: as many as the last position needs,
    e.g. 2 for 256 samples (00 to ff) and 3 for 305 (000 to 130)."""
    return len(f"{max(sample_count - 1, 0):x}")


def build_entry_prefixes_of_genomes(sample_ids, population_and_sex_by_sample_id):
    """Returns the first 3 fields of each genome's per-sample entry, "code|population|sex", in the order of sample_ids.

    Args:
        sample_ids (list): the sample ids in code order (see sort_sample_ids_into_code_order).
        population_and_sex_by_sample_id (dict): sample_id -> (population, "female" or "male").

    Returns:
        list: e.g. ["000|EUR|XX", "001|EUR|XY", ...]. The code is the genome's position in sample_ids in lowercase
            hexadecimal, zero-padded to get_sample_code_width(len(sample_ids)) digits.
    """
    code_width = get_sample_code_width(len(sample_ids))
    entry_prefixes = []
    for position, sample_id in enumerate(sample_ids):
        population, sex = population_and_sex_by_sample_id[sample_id]
        entry_prefixes.append(f"{position:0{code_width}x}|{population}|{SEX_TO_SEX_CHROMOSOMES[sex]}")
    return entry_prefixes


def split_genotype_tsv_by_chromosome(genotype_tsv_path, sample_id, output_dir):
    """Writes one genome's genotype rows to one gzipped file per chromosome of CHROMOSOMES_IN_OUTPUT_ORDER.

    Every chromosome gets a file, with just the header line when the genome has no rows there.

    Args:
        genotype_tsv_path (Path): the genome's gzipped genotype TSV.
        sample_id (str): the genome's sample id, used in the output file names.
        output_dir (Path): where to write {sample_id}.{chrom}.tsv.gz.

    Returns:
        collections.Counter: chrom -> number of rows written.

    Raises:
        ValueError: if a column is missing, a row has the wrong number of fields, a row's chromosome isn't in
            CHROMOSOMES_IN_OUTPUT_ORDER or doesn't match its LocusId, or a chromosome's rows aren't sorted by start,
            end and motif without repeats.
    """
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows_written_by_chrom = collections.Counter()
    previous_sort_key_by_chrom = {}
    with gzip.open(genotype_tsv_path, "rt") as genotype_tsv_file, contextlib.ExitStack() as exit_stack:
        header_fields = genotype_tsv_file.readline().rstrip("\n").split("\t")
        missing_columns = [column for column in GENOTYPE_TSV_COLUMNS_USED if column not in header_fields]
        if missing_columns:
            raise ValueError(f"{genotype_tsv_path} lacks the columns {missing_columns}")
        column_indexes = [header_fields.index(column) for column in GENOTYPE_TSV_COLUMNS_USED]

        split_file_by_chrom = {}
        for chrom in CHROMOSOMES_IN_OUTPUT_ORDER:
            split_file = open_gzip_file_for_deterministic_writing(
                get_split_file_path(output_dir, sample_id, chrom), exit_stack)
            split_file.write(("#" + "\t".join(SPLIT_FILE_COLUMNS) + "\n").encode())
            split_file_by_chrom[chrom] = split_file

        for line_number, line in enumerate(genotype_tsv_file, start=2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header_fields):
                raise ValueError(f"Line {line_number:,d} of {genotype_tsv_path} has {len(fields)} fields instead of "
                                 f"{len(header_fields)}")
            chrom_field, locus_id, zygosity, no_call_reason, allele1_sequence, allele2_sequence = (
                fields[column_index] for column_index in column_indexes)
            chrom = remove_chr_prefix(chrom_field)
            locus_id = remove_chr_prefix(locus_id)
            if chrom not in split_file_by_chrom:
                raise ValueError(f"Line {line_number:,d} of {genotype_tsv_path} is on chromosome {chrom_field}, which "
                                 f"isn't one of {CHROMOSOMES_IN_OUTPUT_ORDER}")
            locus_chrom, start_0based, end_1based, motif = parse_locus_id(locus_id)
            if locus_chrom != chrom:
                raise ValueError(f"Line {line_number:,d} of {genotype_tsv_path}: LocusId {locus_id} isn't on "
                                 f"chromosome {chrom_field}")
            sort_key = (start_0based, end_1based, motif)
            if chrom in previous_sort_key_by_chrom and sort_key <= previous_sort_key_by_chrom[chrom]:
                raise ValueError(f"Line {line_number:,d} of {genotype_tsv_path}: LocusId {locus_id} doesn't come after "
                                 f"the previous locus of chromosome {chrom} in start, end and motif order")
            previous_sort_key_by_chrom[chrom] = sort_key
            split_file_by_chrom[chrom].write(
                f"{locus_id}\t{zygosity}\t{no_call_reason}\t{allele1_sequence}\t{allele2_sequence}\n".encode())
            rows_written_by_chrom[chrom] += 1
    return rows_written_by_chrom


def iterate_split_file_rows(split_file_path, sample_id):
    """Yields one genome's split file rows as (sort_key, sample_id, locus_id, zygosity, no_call_reason,
    allele1_sequence, allele2_sequence), where sort_key is (start_0based, end_1based, motif).

    Raises:
        ValueError: if the header line isn't the expected one or a row has the wrong number of fields.
    """
    with gzip.open(split_file_path, "rt") as split_file:
        header_line = split_file.readline().rstrip("\n")
        if header_line != "#" + "\t".join(SPLIT_FILE_COLUMNS):
            raise ValueError(f"{split_file_path} header line is {header_line[:200]!r}")
        for line in split_file:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(SPLIT_FILE_COLUMNS):
                raise ValueError(f"{split_file_path} has a row with {len(fields)} fields: {line[:200]}")
            locus_id = fields[0]
            _, start_0based, end_1based, motif = parse_locus_id(locus_id)
            yield ((start_0based, end_1based, motif), sample_id, *fields)


def iterate_loci_with_rows_of_all_genomes(split_file_path_by_sample_id):
    """Yields (locus_id, rows) for each locus of the split files, in start, end and motif order, where rows are the
    (sample_id, zygosity, no_call_reason, allele1_sequence, allele2_sequence) tuples of the genomes that have a row
    for the locus. Each split file is sorted by start, end and motif without repeats (split_genotype_tsv_by_chromosome
    checks this), so the merged rows of a locus are consecutive.
    """
    current_locus_id = None
    current_rows = []
    for _, sample_id, locus_id, zygosity, no_call_reason, allele1_sequence, allele2_sequence in heapq.merge(
            *[iterate_split_file_rows(path, sample_id) for sample_id, path in split_file_path_by_sample_id.items()]):
        if locus_id != current_locus_id:
            if current_rows:
                yield current_locus_id, current_rows
            current_locus_id = locus_id
            current_rows = []
        current_rows.append((sample_id, zygosity, no_call_reason, allele1_sequence, allele2_sequence))
    if current_rows:
        yield current_locus_id, current_rows


def get_called_allele_sequences(zygosity, no_call_reason, allele1_sequence, allele2_sequence):
    """Returns the uppercased sequences of one genome's called haplotypes at a locus.

    Args:
        zygosity (str): HOM, HET, HEMI or empty.
        no_call_reason (str): empty unless the locus is a no-call in this genome.
        allele1_sequence (str): the first allele's sequence; empty for a missing allele or an allele with no bases.
        allele2_sequence (str): the second allele's sequence, likewise.

    Returns:
        list: 2 sequences for HOM or HET, 1 for HEMI (the non-empty one, or "" when both are empty), and none for a
            no-call or an empty Zygosity.
    """
    if no_call_reason:
        return []
    if zygosity in DIPLOID_ZYGOSITIES:
        return [allele1_sequence.upper(), allele2_sequence.upper()]
    if zygosity == HEMIZYGOUS_ZYGOSITY:
        return [(allele1_sequence or allele2_sequence).upper()]
    return []


def build_unique_alleles_string(haplotype_count_by_sequence, reference_sequence, motif):
    """Returns the unique_alleles string of a locus: one allele record per distinct sequence plus the reference allele.

    Args:
        haplotype_count_by_sequence (dict): allele sequence -> number of haplotypes that carry it.
        reference_sequence (str): the reference allele's sequence, uppercased.
        motif (str): the LocusId's motif.

    Returns:
        str: "sequence|composition|count|is_ref[|skip_reason]" records joined by ";", sorted by count (largest
            first), then with the reference allele first, then by sequence.
    """
    sequences = set(haplotype_count_by_sequence) | {reference_sequence}
    allele_records = []
    for sequence in sorted(sequences, key=lambda sequence: (
            -haplotype_count_by_sequence.get(sequence, 0), sequence != reference_sequence, sequence)):
        composition, skip_reason = decompose_or_skip(sequence, [motif])
        allele_record = (f"{sequence}|{composition}|{haplotype_count_by_sequence.get(sequence, 0)}|"
                         f"{1 if sequence == reference_sequence else 0}")
        if skip_reason:
            allele_record += f"|{skip_reason}"
        allele_records.append(allele_record)
    return ";".join(allele_records)


def get_allele_sequences_from_unique_alleles(unique_alleles):
    """Returns the sequences of a unique_alleles string's allele records, in its order."""
    return [allele_record.split("|", 1)[0] for allele_record in unique_alleles.split(";")]


def compute_lps_of_each_allele_record(allele_sequences, motif):
    """Returns the longest pure segment (LPS) of each allele record of a locus: the longest run of exact copies of the
    LocusId's motif in its sequence, starting at any position, which is what users see in the allele sequences. At
    complex loci this can differ from the trgt-lps 0.11.0 values of HPRC256 in either direction: trgt-lps joins two
    long runs across a small interruption (a larger value), but leaves out a copy followed by an extra base and counts
    some short runs as 0 (a smaller value).

    Args:
        allele_sequences (list): the sequences of the locus's allele records, in unique_alleles order.
        motif (str): the LocusId's motif.

    Returns:
        list: the LPS (int) of each allele record, in the same order.
    """
    return [compute_longest_pure_segment_repeat_count(allele_sequence, motif) for allele_sequence in allele_sequences]


def build_per_sample_entries_and_allele_sizes(genome_rows_by_sample_id, sample_ids, entry_prefixes_of_genomes,
                                              allele_sequences, lps_of_each_allele_record, motif):
    """Returns a locus's per_sample_entries value and the LPS and total length sizes of each genome's haplotypes.

    Args:
        genome_rows_by_sample_id (dict): sample_id -> (zygosity, no_call_reason, allele1_sequence, allele2_sequence),
            for the genomes that have a row at the locus.
        sample_ids (list): the sample ids in code order (see sort_sample_ids_into_code_order). The entries and the
            two returned dicts follow this order.
        entry_prefixes_of_genomes (list): "code|population|sex" of each genome, in the same order (see
            build_entry_prefixes_of_genomes).
        allele_sequences (list): the sequences of the locus's allele records, in unique_alleles order. Every called
            haplotype's allele must be one of them.
        lps_of_each_allele_record (list): the LPS of each allele record, in the same order (see
            compute_lps_of_each_allele_record).
        motif (str): the LocusId's motif.

    Returns:
        tuple: (per_sample_entries string, lps_sizes_by_sample_id, total_length_sizes_by_sample_id). The two dicts
            give the 1 or 2 sizes of each genome with a called haplotype, in the order of
            get_called_allele_sequences, and leave out the other genomes.
    """
    row_id_by_allele_sequence = {allele_sequence: row_id for row_id, allele_sequence in enumerate(allele_sequences)}
    entries = []
    lps_sizes_by_sample_id = {}
    total_length_sizes_by_sample_id = {}
    for sample_id, entry_prefix in zip(sample_ids, entry_prefixes_of_genomes):
        genome_row = genome_rows_by_sample_id.get(sample_id)
        called_allele_sequences = get_called_allele_sequences(*genome_row) if genome_row else []
        if not called_allele_sequences:
            entries.append(f"{entry_prefix}|{NO_CALLED_HAPLOTYPE_ENTRY_FIELDS}")
            continue
        row_ids = [row_id_by_allele_sequence[allele_sequence] for allele_sequence in called_allele_sequences]
        lps_sizes = [lps_of_each_allele_record[row_id] for row_id in row_ids]
        total_length_sizes = [len(allele_sequence) // len(motif) for allele_sequence in called_allele_sequences]
        lps_sizes_by_sample_id[sample_id] = lps_sizes
        total_length_sizes_by_sample_id[sample_id] = total_length_sizes
        entries.append("|".join([
            entry_prefix,
            ",".join(str(size) for size in lps_sizes),
            ",".join(str(size) for size in total_length_sizes),
            ",".join(str(row_id) for row_id in row_ids),
            "",  # purity
            "",  # methylation
        ]))
    return ";".join(entries), lps_sizes_by_sample_id, total_length_sizes_by_sample_id


def compute_allele_size_histograms_and_statistics(locus_id, motif, allele_sizes_by_sample_id, sex_by_sample_id):
    """Returns the compute_row values that the HPRC256 catalog columns hold, for a locus's allele sizes.

    Args:
        locus_id (str): the locus.
        motif (str): its motif.
        allele_sizes_by_sample_id (dict): sample_id -> the 1 or 2 sizes of the genome's called haplotypes, for at least
            one genome.
        sex_by_sample_id (dict): sample_id -> "female" or "male".

    Returns:
        list: the value of each compute_row field of ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS, in
            its order, as str() writes it, which is how the converter writes its TSV: e.g. "3x:2,4x:1" for the allele
            size histogram, "3/3:1,3/4:1" for the genotype histogram, "0.47" for the standard deviation, and "" for
            the HemiAllele statistics of an autosomal locus.
    """
    allele_sizes = [size for sizes in allele_sizes_by_sample_id.values() for size in sizes]
    row = compute_row(locus_id, motif, allele_sizes, allele_sizes_by_sample_id, sample_id_to_sex=sex_by_sample_id)
    return [str(row[compute_row_field])
            for _, compute_row_field in ALLELE_SIZE_STATISTICS_COLUMN_SUFFIXES_AND_COMPUTE_ROW_FIELDS]


def get_reference_contig_name(reference_fasta, chrom):
    """Returns the reference FASTA's name for a chromosome given without "chr" (e.g. "chr21" or "21").

    Raises:
        ValueError: if the FASTA has neither name.
    """
    for contig in [f"chr{chrom}", chrom]:
        if contig in reference_fasta.references:
            return contig
    raise ValueError(f"The reference FASTA has no contig for chromosome {chrom}")


def get_peak_memory_bytes():
    """Returns this process's peak resident memory in bytes."""
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return peak if sys.platform == "darwin" else peak * 1024


def combine_chromosome(chrom, sample_ids, population_and_sex_by_sample_id, split_files_dir, reference_fasta_path,
                       combined_dir):
    """Combines every genome's split file of one chromosome into allele table rows, allele size histograms and
    statistics rows, and motif frequencies rows.

    Writes the files of get_combined_output_paths: the allele table rows as gzip members in locus order, the row index
    lines (start, end, LocusId, interval, byte offset of the row's gzip member in the rows file, its length), the
    allele size histograms and statistics rows and the motif frequencies rows without a header, and a JSON summary of
    counts. Each
    file is written under a ".partial" name and renamed when the chromosome is complete, the summary last, so a run
    that fails leaves the outputs of an earlier run as they were.

    Args:
        chrom (str): the chromosome, without "chr".
        sample_ids (list): the manifest's sample ids, in any order: the genomes are put in code order (see
            sort_sample_ids_into_code_order), so the order changes no output byte. Each must have a split file for this
            chromosome.
        population_and_sex_by_sample_id (dict): sample_id -> (population, "female" or "male") for each genome of the
            manifest, from read_genome_population_and_sex_table.
        split_files_dir (Path): the directory of the split files.
        reference_fasta_path (Path): the indexed hg38 FASTA.
        combined_dir (Path): where to write the outputs.

    Returns:
        dict: the summary counts.

    Raises:
        FileNotFoundError: if a genome's split file is missing.
    """
    start_time = time.time()
    sample_ids = sort_sample_ids_into_code_order(sample_ids)
    split_file_path_by_sample_id = {sample_id: get_split_file_path(split_files_dir, sample_id, chrom)
                                    for sample_id in sample_ids}
    missing_split_files = [str(path) for path in split_file_path_by_sample_id.values() if not path.is_file()]
    if missing_split_files:
        raise FileNotFoundError(f"{len(missing_split_files)} split files are missing, e.g. {missing_split_files[:3]}")
    entry_prefixes_of_genomes = build_entry_prefixes_of_genomes(sample_ids, population_and_sex_by_sample_id)
    sex_by_sample_id = {sample_id: population_and_sex_by_sample_id[sample_id][1] for sample_id in sample_ids}

    combined_dir = Path(combined_dir)
    combined_dir.mkdir(parents=True, exist_ok=True)
    output_paths = get_combined_output_paths(combined_dir, chrom)
    partial_output_paths = {kind: path.with_name(f"{path.name}.partial") for kind, path in output_paths.items()}
    summary = collections.Counter()
    skipped_haplotype_count_by_reason = collections.Counter()
    reference_fasta = pysam.FastaFile(str(reference_fasta_path))
    reference_contig = None
    with contextlib.ExitStack() as exit_stack:
        allele_table_rows_file = exit_stack.enter_context(open(partial_output_paths["allele_table_rows"], "wb"))
        row_index_file = exit_stack.enter_context(open(partial_output_paths["allele_table_row_index"], "wt"))
        allele_size_histograms_and_statistics_file = exit_stack.enter_context(
            open(partial_output_paths["allele_size_histograms_and_statistics"], "wt"))
        motif_frequencies_file = exit_stack.enter_context(open(partial_output_paths["motif_frequencies"], "wt"))
        row_byte_offset = 0
        for locus_id, rows in iterate_loci_with_rows_of_all_genomes(split_file_path_by_sample_id):
            summary["loci_with_rows"] += 1
            if summary["loci_with_rows"] % PRINT_PROGRESS_EVERY_N_LOCI == 0:
                print(f"Chromosome {chrom}: {summary['loci_with_rows']:,d} loci in {time.time() - start_time:,.0f} "
                      f"seconds (at {locus_id})", flush=True)
            haplotype_count_by_sequence = collections.Counter()
            for _, zygosity, no_call_reason, allele1_sequence, allele2_sequence in rows:
                summary[f"genome_rows_with_zygosity_{zygosity or 'empty'}"] += 1
                if no_call_reason:
                    summary["genome_rows_with_a_no_call_reason"] += 1
                haplotype_count_by_sequence.update(
                    get_called_allele_sequences(zygosity, no_call_reason, allele1_sequence, allele2_sequence))
            if not haplotype_count_by_sequence:
                summary["loci_with_no_called_haplotype"] += 1
                continue

            if reference_contig is None:
                reference_contig = get_reference_contig_name(reference_fasta, chrom)
            _, start_0based, end_1based, motif = parse_locus_id(locus_id)
            reference_sequence = reference_fasta.fetch(reference_contig, start_0based, end_1based).upper()
            unique_alleles = build_unique_alleles_string(haplotype_count_by_sequence, reference_sequence, motif)
            allele_sequences = get_allele_sequences_from_unique_alleles(unique_alleles)
            per_sample_entries, lps_sizes_by_sample_id, total_length_sizes_by_sample_id = \
                build_per_sample_entries_and_allele_sizes(
                    {sample_id: genome_row for sample_id, *genome_row in rows}, sample_ids, entry_prefixes_of_genomes,
                    allele_sequences, compute_lps_of_each_allele_record(allele_sequences, motif), motif)
            for sizes in total_length_sizes_by_sample_id.values():
                summary[f"genome_entries_with_{len(sizes)}_called_haplotypes"] += 1
            summary["genome_entries_with_0_called_haplotypes"] += (
                len(sample_ids) - len(total_length_sizes_by_sample_id))

            interval = f"{chrom}:{start_0based}-{end_1based}"
            row = "\t".join([chrom, str(start_0based), str(end_1based), locus_id, interval, "", locus_id,
                             per_sample_entries, unique_alleles])
            row_gzip_member = gzip.compress((row + "\n").encode(), compresslevel=GZIP_COMPRESSION_LEVEL, mtime=0)
            allele_table_rows_file.write(row_gzip_member)
            row_index_file.write(f"{start_0based}\t{end_1based}\t{locus_id}\t{interval}\t{row_byte_offset}\t"
                                 f"{len(row_gzip_member)}\n")
            row_byte_offset += len(row_gzip_member)
            summary["allele_table_rows_written"] += 1
            summary["called_haplotypes"] += sum(haplotype_count_by_sequence.values())
            summary["distinct_allele_sequences"] += len(haplotype_count_by_sequence)

            allele_size_histograms_and_statistics_file.write("\t".join([
                locus_id,
                *compute_allele_size_histograms_and_statistics(locus_id, motif, lps_sizes_by_sample_id,
                                                               sex_by_sample_id),
                *compute_allele_size_histograms_and_statistics(locus_id, motif, total_length_sizes_by_sample_id,
                                                               sex_by_sample_id),
            ]) + "\n")

            weighted_piece_count_by_motif_row, counted_haplotype_count, skipped_haplotype_count_by_reason_of_locus = \
                count_motif_pieces_weighted_by_haplotype_count(unique_alleles, motif)
            skipped_haplotype_count_by_reason.update(skipped_haplotype_count_by_reason_of_locus)
            summary["haplotypes_counted_in_motif_frequencies"] += counted_haplotype_count
            if not weighted_piece_count_by_motif_row:
                summary["loci_with_no_counted_piece"] += 1
                continue
            motif_frequencies_file.write(
                f"{locus_id}\t{format_motif_frequencies_string(weighted_piece_count_by_motif_row)}\t"
                f"{count_motif_rows_without_other(weighted_piece_count_by_motif_row)}\t{counted_haplotype_count}\n")
            summary["motif_frequencies_rows_written"] += 1

    summary_dict = dict(summary)
    summary_dict["haplotypes_left_out_of_motif_frequencies_by_reason"] = dict(skipped_haplotype_count_by_reason)
    summary_dict["peak_memory_bytes"] = get_peak_memory_bytes()
    summary_dict["seconds"] = round(time.time() - start_time)
    with open(partial_output_paths["summary"], "wt") as summary_file:
        json.dump(summary_dict, summary_file, indent=1, sort_keys=True)
    # get_combined_output_paths lists the summary last
    for kind, output_path in output_paths.items():
        partial_output_paths[kind].replace(output_path)
    print(f"Chromosome {chrom}: wrote {summary['allele_table_rows_written']:,d} allele table rows and "
          f"{summary['motif_frequencies_rows_written']:,d} motif frequencies rows from {len(sample_ids)} genomes in "
          f"{summary_dict['seconds']:,d} seconds", flush=True)
    return summary_dict


def build_allele_table_header_text(sample_ids):
    """Returns the allele table data file's header lines, each ending with a newline, given the sample ids in code
    order."""
    return "".join([
        f"##{DATASET_NAME}_sample_ids_in_code_order={','.join(sample_ids)}\n",
        f"##allele_record_fields={'|'.join(ALLELE_RECORD_FIELDS)}\n",
        f"##per_sample_entry_fields={'|'.join(PER_SAMPLE_ENTRY_FIELDS)}\n",
        "#" + "\t".join(ALLELE_TABLE_COLUMNS) + "\n",
    ])


def build_row_index_header_text(sample_ids, data_file_name, row_index_columns):
    """Returns the row index's header lines, each ending with a newline, given the sample ids in code order."""
    return "".join([
        f"##{DATASET_NAME}_sample_ids_in_code_order={','.join(sample_ids)}\n",
        f"##data_file={data_file_name}\n",
        "#" + "\t".join(row_index_columns) + "\n",
    ])


def add_up_chromosome_summaries(summaries):
    """Returns the sums of the chromosomes' summary counts (the largest peak_memory_bytes and seconds instead)."""
    total = collections.Counter()
    skipped_haplotype_count_by_reason = collections.Counter()
    for summary in summaries:
        for key, value in summary.items():
            if key == "haplotypes_left_out_of_motif_frequencies_by_reason":
                skipped_haplotype_count_by_reason.update(value)
            elif key in ("peak_memory_bytes", "seconds"):
                total[key] = max(total[key], value)
            else:
                total[key] += value
    total_dict = dict(total)
    total_dict["haplotypes_left_out_of_motif_frequencies_by_reason"] = dict(skipped_haplotype_count_by_reason)
    return total_dict


def concatenate_chromosomes(sample_ids, combined_dir, output_dir):
    """Joins the chromosomes' combine-chromosome outputs into the allele table, its row index, the allele size
    histograms and statistics TSV and the motif frequencies TSV.

    combined_dir is left unchanged, so a failed run can be repeated. The outputs are built in a temporary directory in
    output_dir and moved into place only when all of them are complete, so a failure leaves none of them behind.

    Args:
        sample_ids (list): the manifest's sample ids, in any order. The header lines list them in code order (see
            sort_sample_ids_into_code_order), the order of the per-sample entries.
        combined_dir (Path): the directory of every chromosome's combine-chromosome outputs.
        output_dir (Path): where to write {DATASET_NAME}_allele_sequences_by_locus.tsv.gz, its row index
            (.row_offsets.tsv.gz and .tbi), {DATASET_NAME}_allele_size_histograms_and_statistics_by_locus.tsv.gz and
            {DATASET_NAME}_motif_frequencies_by_locus.tsv.gz.

    Returns:
        dict: the summed summary counts.

    Raises:
        FileNotFoundError: if a chromosome's output is missing.
        ValueError: if the allele table layout or the per-sample entry fields differ from the HPRC256 ones.
    """
    # The HPRC256 writer imports modules that only the local data-prep directory has, so it is imported here.
    from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import (
        OUTPUT_COLUMNS, PER_SAMPLE_ENTRY_FIELDS as HPRC256_PER_SAMPLE_ENTRY_FIELDS, ROW_INDEX_COLUMNS,
        concatenate_chunks_into_data_file_and_row_index, get_row_index_path)
    if ALLELE_TABLE_COLUMNS != OUTPUT_COLUMNS:
        raise ValueError(f"ALLELE_TABLE_COLUMNS {ALLELE_TABLE_COLUMNS} differ from the HPRC256 data file's columns "
                         f"{OUTPUT_COLUMNS}")
    if PER_SAMPLE_ENTRY_FIELDS != HPRC256_PER_SAMPLE_ENTRY_FIELDS:
        raise ValueError(f"PER_SAMPLE_ENTRY_FIELDS {PER_SAMPLE_ENTRY_FIELDS} differ from the HPRC256 data file's "
                         f"{HPRC256_PER_SAMPLE_ENTRY_FIELDS}")

    output_paths_by_chrom = {chrom: get_combined_output_paths(combined_dir, chrom)
                             for chrom in CHROMOSOMES_IN_OUTPUT_ORDER}
    missing_paths = [str(path) for output_paths in output_paths_by_chrom.values() for path in output_paths.values()
                     if not path.is_file()]
    if missing_paths:
        raise FileNotFoundError(f"{len(missing_paths)} combine-chromosome outputs are missing, e.g. {missing_paths[:3]}")
    summaries = []
    for output_paths in output_paths_by_chrom.values():
        with open(output_paths["summary"]) as summary_file:
            summaries.append(json.load(summary_file))

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    data_file_path = output_dir / f"{DATASET_NAME}_allele_sequences_by_locus.tsv.gz"
    row_index_path = get_row_index_path(data_file_path)
    allele_size_histograms_and_statistics_path = (
        output_dir / f"{DATASET_NAME}_allele_size_histograms_and_statistics_by_locus.tsv.gz")
    motif_frequencies_path = output_dir / f"{DATASET_NAME}_motif_frequencies_by_locus.tsv.gz"
    with tempfile.TemporaryDirectory(dir=output_dir, prefix=".partial_") as temp_dir:
        temp_dir_path = Path(temp_dir)
        temp_data_file_path = temp_dir_path / data_file_path.name
        temp_row_index_path = temp_dir_path / row_index_path.name
        temp_allele_size_histograms_and_statistics_path = (
            temp_dir_path / allele_size_histograms_and_statistics_path.name)
        temp_motif_frequencies_path = temp_dir_path / motif_frequencies_path.name
        # concatenate_chunks_into_data_file_and_row_index deletes each chunk once it has read it, so it gets links to
        # the chunks (or copies, when combined_dir is on another file system) instead of the files in combined_dir
        chunk_path_by_chrom_by_kind = {"allele_table_rows": {}, "allele_table_row_index": {}}
        for chrom, output_paths in output_paths_by_chrom.items():
            for kind, chunk_path_by_chrom in chunk_path_by_chrom_by_kind.items():
                chunk_path_by_chrom[chrom] = temp_dir_path / output_paths[kind].name
                try:
                    os.link(output_paths[kind], chunk_path_by_chrom[chrom])
                except OSError:
                    shutil.copyfile(output_paths[kind], chunk_path_by_chrom[chrom])
        sample_ids_in_code_order = sort_sample_ids_into_code_order(sample_ids)
        concatenate_chunks_into_data_file_and_row_index(
            build_allele_table_header_text(sample_ids_in_code_order),
            build_row_index_header_text(sample_ids_in_code_order, data_file_path.name, ROW_INDEX_COLUMNS),
            CHROMOSOMES_IN_OUTPUT_ORDER,
            chunk_path_by_chrom_by_kind["allele_table_rows"],
            chunk_path_by_chrom_by_kind["allele_table_row_index"],
            temp_data_file_path, temp_row_index_path)
        subprocess.run(["tabix", "-f", "-p", "bed", str(temp_row_index_path)], check=True)

        for temp_tsv_path, columns, kind in [
                (temp_allele_size_histograms_and_statistics_path, ALLELE_SIZE_HISTOGRAMS_AND_STATISTICS_COLUMNS,
                 "allele_size_histograms_and_statistics"),
                (temp_motif_frequencies_path, MOTIF_FREQUENCIES_COLUMNS, "motif_frequencies")]:
            with contextlib.ExitStack() as exit_stack:
                tsv_file = open_gzip_file_for_deterministic_writing(temp_tsv_path, exit_stack)
                tsv_file.write(("\t".join(columns) + "\n").encode())
                for output_paths in output_paths_by_chrom.values():
                    with open(output_paths[kind], "rb") as chromosome_tsv_file:
                        shutil.copyfileobj(chromosome_tsv_file, tsv_file)

        for temp_path, final_path in [
                (temp_data_file_path, data_file_path), (temp_row_index_path, row_index_path),
                (Path(f"{temp_row_index_path}.tbi"), Path(f"{row_index_path}.tbi")),
                (temp_allele_size_histograms_and_statistics_path, allele_size_histograms_and_statistics_path),
                (temp_motif_frequencies_path, motif_frequencies_path)]:
            temp_path.replace(final_path)

    total = add_up_chromosome_summaries(summaries)
    print(f"Wrote {data_file_path}, {row_index_path} (+ .tbi), {allele_size_histograms_and_statistics_path} and "
          f"{motif_frequencies_path}")
    for key, value in sorted(total.items()):
        print(f"    {key}: {value:,d}" if isinstance(value, int) else f"    {key}: {value}")
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    subparsers = parser.add_subparsers(dest="subcommand", required=True)

    split_parser = subparsers.add_parser("split-sample-by-chromosome",
                                         help="Write one genome's genotype rows to one file per chromosome")
    split_parser.add_argument("--genotype-tsv", type=Path, required=True, help="The genome's gzipped genotype TSV")
    split_parser.add_argument("--sample-id", required=True, help="The genome's sample id, used in the file names")
    split_parser.add_argument("--output-dir", type=Path, required=True)

    combine_parser = subparsers.add_parser("combine-chromosome",
                                           help="Combine every genome's split file of one chromosome")
    combine_parser.add_argument("--chromosome", required=True, choices=CHROMOSOMES_IN_OUTPUT_ORDER)
    combine_parser.add_argument("--genotype-tsvs-manifest", type=Path, required=True,
                                help="TSV with the columns sample_id and genotype_tsv")
    combine_parser.add_argument("--genome-population-and-sex-tsv", type=Path, required=True,
                                help="TSV with the columns sample_id, population and sex, one row per genome of the "
                                     "manifest (Asm305_genome_population_and_sex.tsv)")
    combine_parser.add_argument("--split-files-dir", type=Path, required=True)
    combine_parser.add_argument("--reference-fasta", type=Path, required=True, help="The indexed hg38 FASTA")
    combine_parser.add_argument("--output-dir", type=Path, required=True)

    concatenate_parser = subparsers.add_parser("concatenate-chromosomes",
                                               help="Join the chromosomes' outputs into the final files")
    concatenate_parser.add_argument("--genotype-tsvs-manifest", type=Path, required=True,
                                    help="TSV with the columns sample_id and genotype_tsv")
    concatenate_parser.add_argument("--combined-dir", type=Path, required=True,
                                    help="The directory of every chromosome's combine-chromosome outputs")
    concatenate_parser.add_argument("--output-dir", type=Path, required=True)

    args = parser.parse_args()
    if args.subcommand == "split-sample-by-chromosome":
        rows_written_by_chrom = split_genotype_tsv_by_chromosome(args.genotype_tsv, args.sample_id, args.output_dir)
        print(f"Split {sum(rows_written_by_chrom.values()):,d} rows of {args.genotype_tsv} into "
              f"{len(CHROMOSOMES_IN_OUTPUT_ORDER)} files in {args.output_dir}")
        return

    sample_ids = [sample_id for sample_id, _ in read_sample_ids_and_genotype_tsvs_from_manifest(
        args.genotype_tsvs_manifest)]
    if args.subcommand == "combine-chromosome":
        combine_chromosome(args.chromosome, sample_ids,
                           read_genome_population_and_sex_table(args.genome_population_and_sex_tsv, sample_ids),
                           args.split_files_dir, args.reference_fasta, args.output_dir)
    else:
        concatenate_chromosomes(sample_ids, args.combined_dir, args.output_dir)


if __name__ == "__main__":
    main()
