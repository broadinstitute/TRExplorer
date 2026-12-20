"""Write the Asm305 allele table as a multi-sample VCF that strict-lps (https://github.com/broadinstitute/strict-lps) can read, so
that strict-lps counts the Asm305 alleles' longest pure segments (LPS) and discovers their novel motifs the same way it
does for the HPRC256 TRGT VCF.

Input: the Asm305 allele table data file written by
combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py (see its docstring), which starts
with the header line "##Asm305_sample_ids_in_code_order=<sample ids>" and has one row per locus with at least one called
haplotype. Only the allele sequences and genotypes are read: the sequence of each unique_alleles record, and the
allele_sequence_row_ids field of each per-sample entry, which gives the allele records of the genome's called
haplotypes in Allele1Sequence, Allele2Sequence order. The decompositions (the composition and skip_reason fields of the
allele records) and the other entry fields are not used.

Output: a bgzipped VCF with one sample column per genome, in code order, and one record per row of the allele table, in
the table's order (by chromosome, then start, end and motif):
    CHROM: "chr" + the row's chrom
    POS: the 1-based position of the padding base, the hg38 base just before the locus (start_0based)
    ID: the LocusId
    REF: the padding base + the reference allele (the allele record with is_ref 1, which the table always lists)
    ALT: the padding base + the sequence of each other allele record that a haplotype carries, in unique_alleles
        order; "." when every haplotype carries the reference allele. An allele with no bases is just the padding base.
    INFO: TRID=<LocusId>;END=<end_1based>;MOTIFS=<the LocusId's motif>
    FORMAT: GT. A genome with 2 called haplotypes gets "a/b", one with 1 called haplotype (HEMI) gets "a", and one with
        no called haplotype gets ".". The allele indexes follow the order of the entry's allele_sequence_row_ids, which
        is the order of its lps field, so strict-lps's value of the catalog motif in a genome's column equals the
        genome's lps field.
BGZF blocks hold no time stamp or file name, so the same input gives the same bytes.

Usage:
    python3 write_Asm305_allele_table_as_vcf_for_strict_lps.py \\
        --allele-table Asm305_data_for_each_locus_page/Asm305_allele_sequences_by_locus.tsv.gz \\
        --reference-fasta ~/hg38.fa \\
        --output-vcf Asm305_data_for_each_locus_page/Asm305_alleles_for_strict_lps.vcf.gz
"""

import argparse
import gzip
import time
from pathlib import Path

import pysam

from combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus import (
    ALLELE_TABLE_COLUMNS, PER_SAMPLE_ENTRY_FIELDS, parse_locus_id)

SAMPLE_IDS_HEADER_PREFIX = "##Asm305_sample_ids_in_code_order="

ALLELE_SEQUENCE_ROW_IDS_FIELD_INDEX = PER_SAMPLE_ENTRY_FIELDS.index("allele_sequence_row_ids")

PRINT_PROGRESS_EVERY_N_ROWS = 500_000


def build_vcf_header_text(sample_ids):
    """Returns the VCF header lines, each ending with a newline, for genomes given in code order."""
    return "".join([
        "##fileformat=VCFv4.2\n",
        '##INFO=<ID=TRID,Number=1,Type=String,Description="Tandem repeat ID: the LocusId">\n',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the locus">\n',
        '##INFO=<ID=MOTIFS,Number=.,Type=String,Description="The LocusId\'s motif">\n',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *sample_ids]) + "\n",
    ])


def convert_allele_table_row_to_vcf_record(fields, padding_base):
    """Returns the VCF record line (with a newline) of one allele table row.

    Args:
        fields (list): the row's values, in ALLELE_TABLE_COLUMNS order.
        padding_base (str): the hg38 base just before the locus.

    Returns:
        str: the record line.

    Raises:
        ValueError: if the row's unique_alleles has no reference allele record, or an entry refers to an allele record
            that doesn't exist.
    """
    row = dict(zip(ALLELE_TABLE_COLUMNS, fields))
    chrom, start_0based, end_1based, motif = parse_locus_id(row["LocusId"])
    allele_records = [allele_record.split("|") for allele_record in row["unique_alleles"].split(";")]
    reference_row_ids = [row_id for row_id, allele_record in enumerate(allele_records) if allele_record[3] == "1"]
    if len(reference_row_ids) != 1:
        raise ValueError(f"{row['LocusId']}: unique_alleles has {len(reference_row_ids)} reference allele records")
    reference_row_id = reference_row_ids[0]

    vcf_allele_index_by_row_id = {reference_row_id: 0}
    alt_alleles = []
    for row_id, allele_record in enumerate(allele_records):
        if row_id != reference_row_id and allele_record[2] != "0":
            alt_alleles.append(padding_base + allele_record[0])
            vcf_allele_index_by_row_id[row_id] = len(alt_alleles)

    genotypes = []
    for entry in row["per_sample_entries"].split(";"):
        row_ids = entry.split("|")[ALLELE_SEQUENCE_ROW_IDS_FIELD_INDEX]
        if row_ids == ".":
            genotypes.append(".")
            continue
        try:
            genotypes.append("/".join(str(vcf_allele_index_by_row_id[int(row_id)]) for row_id in row_ids.split(",")))
        except KeyError as e:
            raise ValueError(f"{row['LocusId']}: an entry refers to allele record {e}, which no haplotype carries "
                             f"according to unique_alleles") from e

    return "\t".join([
        f"chr{chrom}", str(start_0based), row["LocusId"], padding_base + allele_records[reference_row_id][0],
        ",".join(alt_alleles) or ".", ".", ".", f"TRID={row['LocusId']};END={end_1based};MOTIFS={motif}", "GT",
        *genotypes,
    ]) + "\n"


def write_allele_table_as_vcf(allele_table_path, reference_fasta_path, output_vcf_path):
    """Writes the Asm305 allele table as a bgzipped VCF (see the module docstring), via a ".partial" file that replaces
    the output only when every record has been written.

    Raises:
        ValueError: if the header lines aren't the expected ones, a row has the wrong number of columns or entries, or
            convert_allele_table_row_to_vcf_record raises.
    """
    start_time = time.time()
    reference_fasta = pysam.FastaFile(str(reference_fasta_path))
    output_vcf_path = Path(output_vcf_path)
    partial_output_path = output_vcf_path.with_name(f"{output_vcf_path.name}.partial")
    row_count = 0
    with gzip.open(allele_table_path, "rt") as allele_table_file, \
            pysam.BGZFile(str(partial_output_path), "wb") as output_file:
        sample_ids = None
        for line in allele_table_file:
            if line.startswith(SAMPLE_IDS_HEADER_PREFIX):
                sample_ids = line.rstrip("\n")[len(SAMPLE_IDS_HEADER_PREFIX):].split(",")
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#"):
                if line.rstrip("\n") != "#" + "\t".join(ALLELE_TABLE_COLUMNS):
                    raise ValueError(f"{allele_table_path} column header line is {line[:200]!r}")
                if sample_ids is None:
                    raise ValueError(f"{allele_table_path} has no {SAMPLE_IDS_HEADER_PREFIX} header line")
                output_file.write(build_vcf_header_text(sample_ids).encode())
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(ALLELE_TABLE_COLUMNS):
                raise ValueError(f"{allele_table_path} has a row with {len(fields)} columns: {line[:200]}")
            entry_count = fields[ALLELE_TABLE_COLUMNS.index("per_sample_entries")].count(";") + 1
            if entry_count != len(sample_ids):
                raise ValueError(f"{fields[3]} has {entry_count} per-sample entries instead of {len(sample_ids)}")
            chrom, start_0based = fields[0], int(fields[1])
            padding_base = reference_fasta.fetch(f"chr{chrom}", start_0based - 1, start_0based).upper()
            output_file.write(convert_allele_table_row_to_vcf_record(fields, padding_base).encode())
            row_count += 1
            if row_count % PRINT_PROGRESS_EVERY_N_ROWS == 0:
                print(f"{row_count:,d} records in {time.time() - start_time:,.0f} seconds (at {fields[3]})",
                      flush=True)
    partial_output_path.replace(output_vcf_path)
    print(f"Wrote {row_count:,d} records for {len(sample_ids)} genomes to {output_vcf_path} in "
          f"{time.time() - start_time:,.0f} seconds")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--allele-table", required=True, type=Path, help="the Asm305 allele table data file")
    parser.add_argument("--reference-fasta", required=True, type=Path, help="the indexed hg38 FASTA")
    parser.add_argument("--output-vcf", required=True, type=Path, help="the bgzipped VCF to write")
    args = parser.parse_args()
    write_allele_table_as_vcf(args.allele_table, args.reference_fasta, args.output_vcf)


if __name__ == "__main__":
    main()
