"""Builds the MotifAminoAcids and AminoAcidPurity columns: the longest amino acid repeat in a coding locus's part of the
reference protein, and how pure it is.

For every locus whose motif size is a multiple of 3 and that has a protein in PfamAndMobiDBLiteProteinId (see
build_pfam_and_mobidblite_annotations_for_catalog_loci.py):
  1. The protein's coding exon that shares the most bases with the locus gives the locus's amino acids: those whose
     codons are entirely within both the locus and that exon.
  2. Every sequence of as many amino acids as the motif has codons is a candidate. If it consists of copies of a shorter
     unit, the unit is what has to repeat. The candidate whose unit covers the longest stretch of uninterrupted
     back-to-back copies, with at least 2 copies, is the MotifAminoAcids value, starting at the stretch's first amino
     acid. Loci without such a stretch are left out.
  3. A value that consists of copies of a shorter unit is written as the unit and the number of copies per motif:
     Gln-Gln-Gln -> Gln x 3, and Gln-Ala-Gln-Ala -> (Gln-Ala) x 2. Otherwise every amino acid is written out.
  4. AminoAcidPurity is computed like ReferenceRepeatPurity, but with amino acids: it's the fraction of the locus's
     amino acids that match a pure repeat of the value that has the same length and is in phase with the stretch.

Loci whose repeat isn't coding in the gene's MANE Select, MANE Plus Clinical or Ensembl canonical transcript get the
amino acids of the longest isoform where it is, and their value ends with " (minor isoform)".

Output, written to the output directory:
  TRExplorer_v2.1_MotifAminoAcids_columns.tsv.gz: LocusId, MotifAminoAcids, e.g. "(Gln-Ala) x 2", and AminoAcidPurity

Usage:
    python3 build_motif_amino_acids_for_catalog_loci.py
"""

import argparse
import collections
import gzip
import statistics
from pathlib import Path

from build_pfam_and_mobidblite_annotations_for_catalog_loci import (
    GENCODE_PROTEIN_FASTA, SPOT_CHECK_GENES, open_text, parse_gencode_protein_coding_transcripts, strip_version)
from build_protein_structure_details_for_catalog_loci import parse_fasta_sequences

MINOR_ISOFORM_SUFFIX = " (minor isoform)"

THREE_LETTER_CODES = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
    "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "U": "Sec", "X": "Xaa",
}


def find_coding_overlap(protein, start, end):
    """Returns the part of a genomic interval that is in the protein's coding exon that shares the most bases with it.

    Args:
        protein (dict): from parse_gencode_protein_coding_transcripts
        start (int): 0-based start of the interval
        end (int): 1-based end of the interval

    Returns:
        tuple: (0-based start, 1-based end, position in the protein's codons, counted in bases from the first base of
            the first codon, of the overlap's first base in the protein's direction)
    """
    best = None
    offset = (3 - protein["firstFrame"]) % 3    # the bases missing from an incomplete first codon
    for piece_start, piece_end in protein["cdsPieces"]:
        overlap_start, overlap_end = max(start, piece_start), min(end, piece_end)
        if overlap_start < overlap_end and (best is None or overlap_end - overlap_start > best[1] - best[0]):
            best = (overlap_start, overlap_end, offset + (
                overlap_start - piece_start if protein["strand"] == "+" else piece_end - overlap_end))
        offset += piece_end - piece_start
    return best


def get_locus_amino_acids(protein, protein_sequence, start, end):
    """Returns the one-letter amino acids whose codons are entirely within both a genomic interval and the protein's
    coding exon that shares the most bases with it, in the protein's direction.

    Args:
        protein (dict): from parse_gencode_protein_coding_transcripts, with a coding exon that overlaps the interval
        protein_sequence (str): the protein's one-letter amino acids
        start (int): 0-based start of the interval
        end (int): 1-based end of the interval
    """
    overlap_start, overlap_end, codon_offset = find_coding_overlap(protein, start, end)
    return protein_sequence[-(-codon_offset // 3):(codon_offset + overlap_end - overlap_start) // 3]


def get_repeat_unit_length(amino_acids):
    """Returns the length of the shortest unit that the amino acids are whole copies of, e.g. 2 for QAQA and 3 for QAA."""
    # It's the smallest rotation that leaves the amino acids unchanged
    return (amino_acids * 2).find(amino_acids, 1)


def find_longest_amino_acid_repeat(amino_acids, motif_length):
    """Finds the sequence of motif_length amino acids that covers the longest uninterrupted repeat stretch.

    Args:
        amino_acids (str): the locus's one-letter amino acids
        motif_length (int): the number of codons in the locus's motif

    Returns:
        tuple: (0-based start of the stretch, its number of amino acids including a partial last copy). The sequence is
            the motif_length amino acids at the start of the stretch. For equally long stretches, it's the first one.
            None if no sequence has at least 2 back-to-back copies of its shortest unit.
    """
    best = None
    for start in range(len(amino_acids) - motif_length + 1):
        unit_length = get_repeat_unit_length(amino_acids[start:start + motif_length])
        end = start + motif_length
        while end < len(amino_acids) and amino_acids[end] == amino_acids[end - unit_length]:
            end += 1
        if end - start >= 2 * unit_length and (best is None or end - start > best[1]):
            best = (start, end - start)
    return best


def compute_amino_acid_purity(amino_acids, motif_amino_acids, motif_start):
    """Returns the fraction of the amino acids that match a pure repeat of motif_amino_acids which has a copy that starts at
    the 0-based position motif_start."""
    return sum(amino_acid == motif_amino_acids[(i - motif_start) % len(motif_amino_acids)]
               for i, amino_acid in enumerate(amino_acids)) / len(amino_acids)


def format_amino_acids(amino_acids):
    """Returns one-letter amino acids as three-letter ones joined by "-". If all of them are copies of a shorter unit, the
    unit is written once, followed by the number of copies.

    Examples: Q -> Gln, QQQ -> Gln x 3, QAQA -> (Gln-Ala) x 2, QAA -> Gln-Ala-Ala
    """
    unit_length = get_repeat_unit_length(amino_acids)
    unit = "-".join(THREE_LETTER_CODES[amino_acid] for amino_acid in amino_acids[:unit_length])
    if unit_length == len(amino_acids):
        return unit
    return f"{unit if unit_length == 1 else f'({unit})'} x {len(amino_acids) // unit_length}"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pfam-and-mobidblite-tsv", default="TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz",
                        help="The output of build_pfam_and_mobidblite_annotations_for_catalog_loci.py, which gives "
                             "each coding locus's protein")
    parser.add_argument("--gencode-gtf", default="../splicing_prediction/gencode.v50.annotation.gtf.gz",
                        help="GENCODE v50 comprehensive GTF")
    parser.add_argument("--download-dir", default="downloads", help="Where the GENCODE protein FASTA is")
    parser.add_argument("--output-dir", default=".", help="Where the output goes")
    args = parser.parse_args()

    print(f"Parsing {args.gencode_gtf}")
    with open_text(args.gencode_gtf) as f:
        proteins = parse_gencode_protein_coding_transcripts(f)
    with open_text(Path(args.download_dir) / GENCODE_PROTEIN_FASTA) as f:
        protein_sequences = {strip_version(header.split("|")[0]): sequence
                             for header, sequence in parse_fasta_sequences(f).items()}
    with open_text(args.pfam_and_mobidblite_tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        loci = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]

    counters = collections.Counter()
    values = collections.Counter()
    rows = []
    for locus in loci:
        _, start, end, motif = locus["LocusId"].split("-")
        if len(motif) % 3 != 0:
            counters["skipped: motif size isn't a multiple of 3"] += 1
            continue
        protein_id, rule = locus["PfamAndMobiDBLiteProteinId"].split(" ", 1)
        amino_acids = get_locus_amino_acids(proteins[protein_id], protein_sequences[protein_id], int(start), int(end))
        repeat = find_longest_amino_acid_repeat(amino_acids, len(motif) // 3)
        if repeat is None:
            counters["skipped: no amino acid sequence has 2 or more back-to-back copies"] += 1
            continue
        repeat_start, _ = repeat
        motif_amino_acids = amino_acids[repeat_start:repeat_start + len(motif) // 3]
        purity = compute_amino_acid_purity(amino_acids, motif_amino_acids, repeat_start)
        value = format_amino_acids(motif_amino_acids) + (MINOR_ISOFORM_SUFFIX if rule == "(longest isoform)" else "")
        rows.append((locus["LocusId"], value, purity))
        values[value] += 1
        counters[f"transcript: {rule}"] += 1
        counters["amino acid purity is 1"] += purity == 1
        gene_name = proteins[protein_id]["geneName"]
        if gene_name in SPOT_CHECK_GENES + ["PRNP", "JPH3", "MUC1", "PLIN4", "CEL", "COMP"] and len(amino_acids) > 10:
            print(f"{gene_name:8s}{locus['LocusId'][:45]:47s}{value[:90]:92s}{purity:.2f}  {amino_acids[:40]}")

    output_path = Path(args.output_dir) / "TRExplorer_v2.1_MotifAminoAcids_columns.tsv.gz"
    with gzip.open(output_path, "wt") as f:
        f.write("LocusId\tMotifAminoAcids\tAminoAcidPurity\n")
        f.writelines(f"{locus_id}\t{value}\t{purity:.4g}\n" for locus_id, value, purity in rows)
    for name, count in sorted(counters.items()):
        print(f"{count:10,d}  {name}")
    print(f"Mean amino acid purity: {statistics.mean(purity for _, _, purity in rows):.3f}")
    print(f"{len(values):,} different values. Most common: {values.most_common(25)}")
    print(f"Longest value: {max(len(value) for value in values):,} characters")
    print(f"Wrote {len(rows):,} loci to {output_path.resolve()}")


if __name__ == "__main__":
    main()
