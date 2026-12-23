"""Builds the MotifAminoAcids column: the amino acids that one copy of a coding locus's motif codes for.

For every locus whose motif size is a multiple of 3 and that has a protein in PfamAndMobiDBLiteProteinId (see
build_pfam_and_mobidblite_annotations_for_catalog_loci.py):
  1. The motif is lined up with the reference sequence of the locus's coding part, since some loci don't start at the
     first base of their motif, and insertions or deletions within a repeat can shift it.
  2. The protein's coding exon that shares the most bases with the locus gives the strand and the reading frame, and the
     motif is rotated to start at the first codon that starts within the locus, in the protein's direction. So the
     amino acids are in the order in which the protein has them.
  3. The motif's codons are translated (N and other ambiguous bases are fine if every codon they stand for has the
     same amino acid, e.g. GCN = Ala), with the vertebrate mitochondrial code on chrM.
  4. Consecutive copies are collapsed: Gln-Gln-Gln -> Gln x 3, Gln-Ala-Gln-Ala -> (Gln-Ala) x 2. The parentheses tell
     the latter apart from Gln-Ala-Ala -> Gln-Ala x 2.

Interruptions of the repeat in the reference don't change the column, since it only describes the motif.

Loci whose repeat isn't coding in the gene's MANE Select, MANE Plus Clinical or Ensembl canonical transcript get the
amino acids of the longest isoform where it is, followed by " (minor isoform)".

Output, written to the output directory:
  TRExplorer_v2.1_MotifAminoAcids_column.tsv.gz: LocusId and MotifAminoAcids, e.g. "Pro-His-Gly x 3-Trp-Gly-Gln"

The script also translates the reference sequence of each locus's codons and compares it with GENCODE's protein
sequence, which checks the reading frames, and prints how often the motif's amino acids match the protein.

Usage:
    python3 build_motif_amino_acids_for_catalog_loci.py
"""

import argparse
import collections
import functools
import gzip
import itertools
import statistics
from pathlib import Path

import numpy as np
import pysam

from build_pfam_and_mobidblite_annotations_for_catalog_loci import (
    GENCODE_PROTEIN_FASTA, SPOT_CHECK_GENES, open_text, parse_gencode_protein_coding_transcripts, strip_version)
from build_protein_structure_details_for_catalog_loci import parse_fasta_sequences

MINOR_ISOFORM_SUFFIX = " (minor isoform)"

# The windows of a locus that vote on how its motif lines up with it (see find_motif_position_of_first_base)
MIN_WINDOW_SIZE = 30
MAX_NUM_WINDOWS = 200

BASES_BY_IUPAC_CODE = {
    "A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
BASE_BITS = {code: sum(1 << "ACGT".index(base) for base in bases) for code, bases in BASES_BY_IUPAC_CODE.items()}
COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")

# The amino acids of the codons in TCAG order (NCBI translation tables 1 and 2)
CODONS = ["".join(bases) for bases in itertools.product("TCAG", repeat=3)]
STANDARD_CODE = dict(zip(CODONS, "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
MITOCHONDRIAL_CODE = dict(zip(CODONS, "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"))

THREE_LETTER_CODES = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
    "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
    "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa",
}


def reverse_complement(sequence):
    """Returns the reverse complement of an upper case sequence, which can have IUPAC ambiguity codes."""
    return sequence.translate(COMPLEMENT)[::-1]


def translate(sequence, genetic_code):
    """Returns the one-letter amino acids of a sequence whose length is a multiple of 3. A codon with ambiguous bases
    that stands for more than one amino acid is an X, and a stop codon is a *."""
    amino_acids = []
    for i in range(0, len(sequence), 3):
        possible_amino_acids = {genetic_code["".join(codon)] for codon in itertools.product(
            *(BASES_BY_IUPAC_CODE[base] for base in sequence[i:i + 3]))}
        amino_acids.append(possible_amino_acids.pop() if len(possible_amino_acids) == 1 else "X")
    return "".join(amino_acids)


def find_motif_position_of_first_base(sequence, motif):
    """Returns which base (0-based) of the motif the first base of a repeat sequence is.

    Up to MAX_NUM_WINDOWS evenly spaced windows of the sequence each vote for the rotation of the motif that they match
    best, and the votes of windows with fewer mismatches count much more, since the purest part defines the repeat. Insertions and deletions within the repeat make windows vote for different rotations, but those whose size is a
    multiple of 3 keep the reading frame, so the frame with the most votes is chosen first, and then the rotation with the
    most votes among those in that frame.
    """
    window_size = min(len(sequence), max(len(motif), MIN_WINDOW_SIZE))
    motif_bits = np.array([BASE_BITS[base] for base in motif], dtype=np.uint8)
    rotations = np.lib.stride_tricks.sliding_window_view(np.resize(motif_bits, len(motif) + window_size - 1), window_size)
    sequence_bits = np.array([BASE_BITS[base] for base in sequence], dtype=np.uint8)
    num_windows = min(MAX_NUM_WINDOWS, 1 + len(sequence) - window_size)
    votes = collections.Counter()
    for window_start in np.linspace(0, len(sequence) - window_size, num_windows, dtype=int).tolist():
        num_matches = ((rotations & sequence_bits[window_start:window_start + window_size]) > 0).sum(axis=1)
        votes[(int(num_matches.argmax()) - window_start) % len(motif)] += (float(num_matches.max()) / window_size) ** 8
    votes_by_frame = collections.Counter()
    for position, num_votes in votes.items():
        votes_by_frame[position % 3] += num_votes
    return min(votes, key=lambda position: (-votes_by_frame[position % 3], position % 3, -votes[position], position))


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


def rotate_motif_to_reading_frame(motif, reference_sequence, locus_start, protein):
    """Returns the motif on the protein's strand, rotated to start at the first codon that starts within the locus.

    Args:
        motif (str): the locus's motif, whose length is a multiple of 3
        reference_sequence (str): the locus's sequence on the + strand
        locus_start (int): 0-based start of the locus
        protein (dict): from parse_gencode_protein_coding_transcripts, with a coding base in the locus

    Returns:
        tuple: (rotated motif, genomic position of the first base of that codon in the protein's direction, 0-based
            position of the codon's amino acid in the protein)
    """
    overlap_start, overlap_end, codon_offset = find_coding_overlap(
        protein, locus_start, locus_start + len(reference_sequence))
    num_bases_before_first_codon = -codon_offset % 3
    # Line up the motif with the coding part only, since its frame can be different elsewhere in the locus. A coding part
    # that is too short for this is extended on both sides.
    num_missing_bases = max(0, len(motif) - (overlap_end - overlap_start), MIN_WINDOW_SIZE - (overlap_end - overlap_start))
    aligned_start = max(locus_start, overlap_start - num_missing_bases)
    aligned_end = min(locus_start + len(reference_sequence), overlap_end + num_missing_bases)
    motif_position = find_motif_position_of_first_base(
        reference_sequence[aligned_start - locus_start:aligned_end - locus_start], motif)
    if protein["strand"] == "+":
        first_base = overlap_start + num_bases_before_first_codon
        motif_position += first_base - aligned_start
    else:
        first_base = overlap_end - 1 - num_bases_before_first_codon
        # Position i of the motif is position len(motif) - 1 - i of its reverse complement
        motif_position = len(motif) - 1 - (motif_position + first_base - aligned_start)
        motif = reverse_complement(motif)
    motif_position %= len(motif)
    return (motif[motif_position:] + motif[:motif_position], first_base,
            (codon_offset + num_bases_before_first_codon) // 3)


@functools.lru_cache(maxsize=None)
def format_amino_acids(amino_acids):
    """Returns one-letter amino acids as three-letter ones joined by "-", with consecutive copies collapsed so that the
    fewest amino acids are written out.

    Examples: Q -> Gln, QQQ -> Gln x 3, QAQA -> (Gln-Ala) x 2, PHGGGWGQ -> Pro-His-Gly x 3-Trp-Gly-Gln
    """
    # best[i] is (cost, terms) for the amino acids from i on, where a collapsed run costs half an amino acid extra
    best = [None] * len(amino_acids) + [(0, ())]
    for i in reversed(range(len(amino_acids))):
        cost, terms = best[i + 1]
        best[i] = (cost + 1, ((amino_acids[i], 1),) + terms)
        for unit_length in range(1, (len(amino_acids) - i) // 2 + 1):
            unit = amino_acids[i:i + unit_length]
            num_copies = 1
            while amino_acids.startswith(unit, i + num_copies * unit_length):
                num_copies += 1
                cost, terms = best[i + num_copies * unit_length]
                if cost + unit_length + 0.5 < best[i][0]:
                    best[i] = (cost + unit_length + 0.5, ((unit, num_copies),) + terms)
    return "-".join(
        THREE_LETTER_CODES[unit] if num_copies == 1
        else f"{THREE_LETTER_CODES[unit]} x {num_copies}" if len(unit) == 1
        else f"({format_amino_acids(unit)}) x {num_copies}"
        for unit, num_copies in best[0][1])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pfam-and-mobidblite-tsv", default="TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz",
                        help="The output of build_pfam_and_mobidblite_annotations_for_catalog_loci.py, which gives "
                             "each coding locus's protein")
    parser.add_argument("--gencode-gtf", default=str(Path.home() / "code/tandem-repeat-catalogs/downloaded_data/"
                        "gencode.v50.annotation.gtf.gz"),
                        help="GENCODE v50 comprehensive GTF")
    parser.add_argument("--reference-fasta", default=str(Path.home() / "hg38.fa"), help="hg38 FASTA, with its .fai")
    parser.add_argument("--download-dir", default="downloads", help="Where the GENCODE protein FASTA is")
    parser.add_argument("--output-dir", default=".", help="Where the output goes")
    args = parser.parse_args()

    print(f"Parsing {args.gencode_gtf}")
    with open_text(args.gencode_gtf) as f:
        proteins = parse_gencode_protein_coding_transcripts(f)
    with open_text(Path(args.download_dir) / GENCODE_PROTEIN_FASTA) as f:
        protein_sequences = {strip_version(header.split("|")[0]): sequence
                             for header, sequence in parse_fasta_sequences(f).items()}
    reference = pysam.FastaFile(args.reference_fasta)
    with open_text(args.pfam_and_mobidblite_tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        loci = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]

    counters = collections.Counter()
    values = collections.Counter()
    fractions_that_match_protein = []
    rows = []
    for locus in loci:
        _, start, end, motif = locus["LocusId"].split("-")
        if len(motif) % 3 != 0:
            counters["skipped: motif size isn't a multiple of 3"] += 1
            continue
        start, end = int(start), int(end)
        protein_id, rule = locus["PfamAndMobiDBLiteProteinId"].split(" ", 1)
        protein = proteins[protein_id]
        genetic_code = MITOCHONDRIAL_CODE if protein["chrom"] == "chrM" else STANDARD_CODE
        reference_sequence = reference.fetch(protein["chrom"], start, end).upper()
        frame_motif, first_base, aa_index = rotate_motif_to_reading_frame(motif, reference_sequence, start, protein)
        amino_acids = translate(frame_motif, genetic_code)
        value = format_amino_acids(amino_acids) + (MINOR_ISOFORM_SUFFIX if rule == "(longest isoform)" else "")
        rows.append((locus["LocusId"], value))
        values[value] += 1
        counters[f"transcript: {rule}"] += 1
        counters["motif has a stop codon in this frame"] += "*" in amino_acids
        counters["motif has a codon with more than one possible amino acid"] += "X" in amino_acids

        ## Compare the locus's codons with the protein sequence
        overlap_start, overlap_end, _ = find_coding_overlap(protein, start, end)
        num_codons = max(0, (overlap_end - first_base if protein["strand"] == "+" else first_base + 1 - overlap_start) // 3)
        if num_codons == 0:
            counters["no complete codon in the locus"] += 1
            continue
        codons = reference.fetch(protein["chrom"], first_base, first_base + 3 * num_codons).upper() \
            if protein["strand"] == "+" else reverse_complement(
                reference.fetch(protein["chrom"], first_base + 1 - 3 * num_codons, first_base + 1).upper())
        reference_amino_acids = translate(codons, genetic_code)
        # The protein sequence doesn't include the stop codon
        protein_amino_acids = protein_sequences[protein_id][aa_index:aa_index + num_codons]
        counters["reference codons match the protein sequence"
                 if reference_amino_acids.rstrip("*") == protein_amino_acids
                 else "reference codons DON'T match the protein sequence"] += 1
        fraction = sum(a == b for a, b in zip(protein_amino_acids, itertools.cycle(amino_acids))) / num_codons
        fractions_that_match_protein.append(fraction)
        counters["motif's amino acids match over 50% of the protein's in the locus"] += fraction > 0.5
        if protein["geneName"] in SPOT_CHECK_GENES + ["PRNP", "JPH3", "MUC1", "PLIN4", "CEL", "COMP"] and end - start > 30:
            print(f"{protein['geneName']:8s}{locus['LocusId'][:45]:47s}{value[:90]:92s}{protein_amino_acids[:40]}")

    output_path = Path(args.output_dir) / "TRExplorer_v2.1_MotifAminoAcids_column.tsv.gz"
    with gzip.open(output_path, "wt") as f:
        f.write("LocusId\tMotifAminoAcids\n")
        f.writelines(f"{locus_id}\t{value}\n" for locus_id, value in rows)
    for name, count in sorted(counters.items()):
        print(f"{count:10,d}  {name}")
    print(f"Mean fraction of the protein's amino acids that match the motif's: "
          f"{statistics.mean(fractions_that_match_protein):.3f}")
    print(f"{len(values):,} different values. Most common: {values.most_common(25)}")
    print(f"Longest value: {max(len(value) for value in values):,} characters")
    print(f"Wrote {len(rows):,} loci to {output_path.resolve()}")


if __name__ == "__main__":
    main()
