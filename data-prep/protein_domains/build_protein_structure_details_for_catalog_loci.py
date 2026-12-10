"""Builds the ProteinStructureDetails column: the experimental 3D structures whose resolved atoms include each coding
locus's repeat, for the Protein Structure section of the locus page.

For every locus that has a protein in PfamAndMobiDBLiteProteinId (see build_pfam_and_mobidblite_annotations_for_catalog_loci.py):
  1. The locus's coding bases are converted to an amino acid range of that Ensembl protein (the first and last amino
     acid whose codon has a coding base in the locus).
  2. The range is placed on the protein's UniProt Swiss-Prot sequence (accession from GENCODE's Swiss-Prot file for
     the protein's transcript, else for another transcript of its gene): identical sequences keep the same range;
     otherwise the 10 amino acids on each side of the repeat (up to 30 when 10 occur more than once) must each occur
     exactly once in the UniProt sequence, in order, and the residues between them are the repeat (so a different
     repeat count, or substitutions in a repeat of the same length, are allowed, but not, e.g., an alternative exon);
     otherwise, or when the repeat is within 10 amino acids of an end of the Ensembl protein, the repeat is not
     placed, and the reason is stored.
  3. The experimental PDB chains whose resolved residues include at least one repeat residue are found in SIFTS's
     resolved segments file (uniprot_segments_observed.tsv.gz, EBI's PDB-to-UniProt residue mapping), with method
     and resolution from wwPDB's resolu.idx and pdb_entry_type.txt. For each chain it records how much of the repeat
     is resolved, the PDB author residue ranges to highlight (one per run of resolved repeat residues whose author
     numbers follow the sequence, which also covers extra repeat copies in a construct), the share of the chain's
     resolved residues that are this protein (vs. a fused partner such as E. coli maltose-binding protein), and the
     construct's repeat length. Chains are skipped where the repeat lies in a segment whose author numbering isn't
     linear (insertion codes, or numbering that doesn't follow the sequence), or where other residues may share the
     repeat's author numbers.
  4. One chain per entry; entries are ranked, and up to 10 are stored. A chain can be the page's default structure
     only if at least 50% of its resolved residues are this protein, at least 80% of the repeat is resolved, at least
     30 residues of the protein are resolved, the construct's repeat has the same length as UniProt's, and it is X-ray
     or cryo-EM at 3.5 Å or better, or NMR. Eligible chains rank first; then most repeat residues resolved, then
     resolution bins (2.0, 2.5, 3.0, 3.5 Å; X-ray before cryo-EM within a bin; NMR last), then most residues of the
     protein resolved within 50 amino acids of the repeat, then PDB id.
  5. Each listed entry's atom count comes from RCSB's data API, so the page can download the whole entry when it's
     small, or only the chain with the repeat when the entry has over 30,000 atoms.

AlphaFold models are not looked up here: the page asks the AlphaFold API, and checks the model against
uniprotSequenceMd5, uniprotSequenceLength and repeatAminoAcidsInUniprot.

Outputs, written to the output directory:
  TRExplorer_v2.1_ProteinStructureDetails_column.tsv.gz: LocusId and ProteinStructureDetails, a JSON dict with
      uniprotAccession, uniprotSequenceLength, uniprotSequenceMd5, repeatAaStartInEnsemblProtein,
      repeatAaEndInEnsemblProtein, repeatAaStartInUniprot, repeatAaEndInUniprot, repeatAminoAcidsInUniprot,
      reasonRepeatNotPlaced, numExperimentalStructuresThatResolveRepeat and experimentalStructures (a list of dicts
      with pdbId, authorChainId, method, resolutionInAngstroms, numRepeatResiduesResolved,
      highlightedAuthorResidueRanges, fractionOfResolvedChainThatIsThisProtein, otherUniprotAccessionsInChain,
      authorResidueRangesOfOtherProteins (the author number spans of the chain's fused partners, which the page
      draws faded), repeatLengthInStructure, numAtomsInEntry, isEligibleAsDefault, reasonsNotEligibleAsDefault)
  Protein_structure_details_report.html: counts, spot checks and a check of 100 random stored chains against the
      chain files downloaded from RCSB.

Usage:
    python3 build_protein_structure_details_for_catalog_loci.py
"""

import argparse
import collections
import gzip
import hashlib
import json
import random
import re
import statistics
import subprocess
import time
import urllib.request
from pathlib import Path

from build_pfam_and_mobidblite_annotations_for_catalog_loci import (
    GENCODE_PROTEIN_FASTA, GENCODE_SWISSPROT_METADATA, GENCODE_URL, SPOT_CHECK_GENES, build_html_table, download_file,
    fetch_text, format_check, open_text, parse_gencode_protein_coding_transcripts, strip_version, write_report)

UNIPROT_HUMAN_SWISSPROT_FASTA_URL = ("https://rest.uniprot.org/uniprotkb/stream?format=fasta&compressed=true&query="
                                     "%28organism_id%3A9606%29+AND+%28reviewed%3Atrue%29")
UNIPROT_HUMAN_SWISSPROT_FASTA = "uniprot_human_swissprot.fasta.gz"
SIFTS_URL = "https://ftp.ebi.ac.uk/pub/databases/msd/sifts/flatfiles/tsv"
SIFTS_OBSERVED_SEGMENTS_TSV = "uniprot_segments_observed.tsv.gz"
SIFTS_ALL_MAPPED_SEGMENTS_TSV = "pdb_chain_uniprot.tsv.gz"
WWPDB_RESOLUTION_URL = "https://files.wwpdb.org/pub/pdb/derived_data/index/resolu.idx"
WWPDB_ENTRY_TYPE_URL = "https://files.wwpdb.org/pub/pdb/derived_data/pdb_entry_type.txt"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"
RCSB_ATOM_COUNTS_CACHE = "rcsb_deposited_atom_counts.json"

OUTPUT_COLUMNS = ["LocusId", "ProteinStructureDetails"]

NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT = 10
MAX_NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT = 30
MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS = 10
NUM_AMINO_ACIDS_NEAR_REPEAT = 50

# The default structure rules
MIN_FRACTION_OF_RESOLVED_CHAIN_THAT_IS_THIS_PROTEIN = 0.5
MIN_FRACTION_OF_REPEAT_RESOLVED = 0.8
MIN_RESOLVED_RESIDUES_OF_THIS_PROTEIN = 30
RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS = (2.0, 2.5, 3.0, 3.5)

METHOD_BY_PDB_ENTRY_TYPE = {"diffraction": "X-ray", "EM": "cryo-EM", "NMR": "NMR", "other": "other"}
METHOD_ORDER_WITHIN_RESOLUTION_BIN = {"X-ray": 0, "cryo-EM": 1, "other": 2}

ONE_LETTER_CODE_BY_RESIDUE_NAME = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "MSE": "M", "SEC": "U", "PYL": "O"}

SiftsSegment = collections.namedtuple(
    "SiftsSegment", ["accession", "resBeg", "resEnd", "pdbBeg", "pdbEnd", "spBeg", "spEnd"])
SiftsSegment.__doc__ = """One row of a SIFTS segments file: residues resBeg-resEnd of a chain (sequence order, 1-based),
with PDB author numbers pdbBeg-pdbEnd (strings, which may have an insertion code or be empty), map to UniProt residues
spBeg-spEnd of accession."""


def parse_fasta_sequences(fasta_lines):
    """Returns header (without ">" and the end of line) -> sequence, for each record of a FASTA file."""
    sequences = {}
    header = None
    for line in fasta_lines:
        line = line.rstrip("\n")
        if line.startswith(">"):
            header = line[1:]
            sequences[header] = []
        elif header is not None:
            sequences[header].append(line.strip())
    return {header: "".join(pieces) for header, pieces in sequences.items()}


def parse_gencode_swissprot_metadata(lines):
    """Returns transcript ID (without version) -> sorted list of UniProt Swiss-Prot accessions."""
    accessions = collections.defaultdict(set)
    for line in lines:
        fields = line.rstrip("\n").split("\t")
        accessions[strip_version(fields[0])].add(fields[1])
    return {transcript_id: sorted(values) for transcript_id, values in accessions.items()}


def parse_sifts_segments_tsv(lines):
    """Returns (PDB id, chain) -> list of SiftsSegment, from a SIFTS segments TSV (lines starting with # are skipped).

    The PDB id is lower case, as in SIFTS.
    """
    segments = collections.defaultdict(list)
    for line in lines:
        if line.startswith("#") or line.startswith("PDB\t"):
            continue
        fields = line.rstrip("\n").split("\t")
        segments[(fields[0], fields[1])].append(SiftsSegment(
            fields[2], int(fields[3]), int(fields[4]), fields[5], fields[6], int(fields[7]), int(fields[8])))
    return dict(segments)


def parse_wwpdb_resolutions(resolu_idx_lines):
    """Returns lower case PDB id -> resolution in Å, from wwPDB's resolu.idx (-1.00 for entries with none is left out)."""
    resolutions = {}
    for line in resolu_idx_lines:
        fields = [field.strip() for field in line.split(";")]
        if len(fields) != 2 or len(fields[0]) != 4:
            continue
        try:
            resolution = float(fields[1])
        except ValueError:
            continue
        if resolution > 0:
            resolutions[fields[0].lower()] = resolution
    return resolutions


def parse_wwpdb_methods(entry_type_lines):
    """Returns lower case PDB id -> "X-ray", "cryo-EM", "NMR" or "other", from wwPDB's pdb_entry_type.txt."""
    return {fields[0].lower(): METHOD_BY_PDB_ENTRY_TYPE.get(fields[2], "other")
            for fields in (line.rstrip("\n").split("\t") for line in entry_type_lines) if len(fields) == 3}


def convert_genomic_interval_to_amino_acid_range(cds_pieces, strand, first_frame, start, end):
    """Returns the first and last amino acid of a protein whose codon has a coding base in a genomic interval.

    This is the inverse of build_pfam_and_mobidblite_annotations_for_catalog_loci.convert_amino_acid_range_to_genomic_pieces,
    with the same rule for a coding sequence that starts with an incomplete codon (GTF frame 1 or 2).

    Args:
        cds_pieces (list): (0-based start, 1-based end) of the coding exon pieces, in transcript order
        strand (str): "+" or "-"
        first_frame (int): the GTF frame (0, 1 or 2) of the first piece
        start (int): 0-based start of the interval
        end (int): 1-based end of the interval

    Returns:
        tuple: (1-based first amino acid, 1-based last amino acid), or None if no coding base is in the interval
    """
    num_missing_bases_of_first_codon = (3 - first_frame) % 3
    first_offset = last_offset = None
    offset = 0
    for piece_start, piece_end in cds_pieces:
        overlap_start = max(start, piece_start)
        overlap_end = min(end, piece_end)
        if overlap_start < overlap_end:
            if strand == "+":
                piece_first_offset = offset + overlap_start - piece_start
                piece_last_offset = offset + overlap_end - 1 - piece_start
            else:
                piece_first_offset = offset + piece_end - overlap_end
                piece_last_offset = offset + piece_end - 1 - overlap_start
            first_offset = piece_first_offset if first_offset is None else min(first_offset, piece_first_offset)
            last_offset = piece_last_offset if last_offset is None else max(last_offset, piece_last_offset)
        offset += piece_end - piece_start
    if first_offset is None:
        return None
    return ((first_offset + num_missing_bases_of_first_codon) // 3 + 1,
            (last_offset + num_missing_bases_of_first_codon) // 3 + 1)


def find_the_only_occurrence(sequence, subsequence):
    """Returns the 0-based position of subsequence in sequence if it occurs exactly once (overlaps count), else None."""
    position = sequence.find(subsequence)
    if position == -1 or sequence.find(subsequence, position + 1) != -1:
        return None
    return position


def find_where_range_starts_after_its_left_flank(ensembl_sequence, aa_start, uniprot_sequence):
    """Returns the 0-based position in the UniProt sequence right after the left flank of an amino acid range of the
    Ensembl protein, or None.

    The flank is the shortest one, from NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT to
    MAX_NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT amino acids, that occurs exactly once in the UniProt sequence (a longer
    flank is needed when, e.g., the repeat is next to a run of prolines). There is none when the range is closer than
    that to the start of the Ensembl protein, since a short flank there (such as a lone M) can't tell a shorter
    isoform's start from UniProt's.
    """
    for flank_length in range(NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT, MAX_NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT + 1):
        if aa_start - 1 < flank_length:
            return None
        flank = ensembl_sequence[aa_start - 1 - flank_length:aa_start - 1]
        position = find_the_only_occurrence(uniprot_sequence, flank)
        if position is not None:
            return position + flank_length
    return None


def place_amino_acid_range_in_uniprot_sequence(ensembl_sequence, aa_start, aa_end, uniprot_sequence):
    """Returns the range of the UniProt sequence that holds an amino acid range of the Ensembl protein.

    Identical sequences keep the same range. Otherwise the range's flanks on each side (see
    find_where_range_starts_after_its_left_flank) must each occur exactly once in the UniProt sequence, the left one
    before the right one, and the residues between them are the range, so the UniProt sequence may have a different
    repeat count, or substitutions when the lengths are equal (see do_sequences_differ_only_by_repeat_copies). A range
    closer than NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT to an end of the Ensembl protein is not placed.

    Args:
        ensembl_sequence (str): the Ensembl protein
        aa_start (int): 1-based first amino acid of the range
        aa_end (int): 1-based last amino acid of the range
        uniprot_sequence (str): the UniProt protein

    Returns:
        tuple: (1-based start, 1-based end, None) or (None, None, reason the range was not placed)
    """
    if ensembl_sequence == uniprot_sequence:
        return aa_start, aa_end, None
    if min(aa_start - 1, len(ensembl_sequence) - aa_end) < NUM_FLANKING_AMINO_ACIDS_FOR_PLACEMENT:
        return None, None, "repeat_near_end_of_ensembl_protein"
    start_position = find_where_range_starts_after_its_left_flank(ensembl_sequence, aa_start, uniprot_sequence)
    # The right flank is the left flank of the reversed sequences
    reversed_end_position = find_where_range_starts_after_its_left_flank(
        ensembl_sequence[::-1], len(ensembl_sequence) - aa_end + 1, uniprot_sequence[::-1])
    if start_position is None or reversed_end_position is None:
        return None, None, "flank_not_found_once_in_uniprot"
    uniprot_start = start_position + 1
    uniprot_end = len(uniprot_sequence) - reversed_end_position
    if uniprot_end < uniprot_start:
        return None, None, "flanks_adjacent_overlapping_or_out_of_order_in_uniprot"
    if not do_sequences_differ_only_by_repeat_copies(
            ensembl_sequence[aa_start - 1:aa_end], uniprot_sequence[uniprot_start - 1:uniprot_end]):
        return None, None, "repeat_differs_in_uniprot"
    return uniprot_start, uniprot_end, None


def do_sequences_differ_only_by_repeat_copies(sequence_a, sequence_b):
    """Returns whether two sequences of a repeat have the same length, or differ only by one block of extra residues
    that continues the period of the residues next to it (e.g. 19 Q vs 23 Q, or QLQVQLQ vs QLQVQLQVQLQ), rather than,
    e.g., by an alternative exon.

    The block continues a period p when, together with up to p residues on each side of it, it repeats every p
    residues, and those sides hold at least p residues in all.
    """
    shorter, longer = sorted((sequence_a, sequence_b), key=len)
    num_extra = len(longer) - len(shorter)
    if num_extra == 0:
        return True
    for position in range(len(shorter) + 1):
        if longer[:position] != shorter[:position] or longer[position + num_extra:] != shorter[position:]:
            continue
        for period in range(1, num_extra + 1):
            start, end = max(0, position - period), min(len(longer), position + num_extra + period)
            if end - start >= num_extra + period and all(
                    longer[i] == longer[i + period] for i in range(start, end - period)):
                return True
    return False


def choose_uniprot_accession(accessions, ensembl_sequence, uniprot_sequences):
    """Returns the first accession whose sequence equals the Ensembl protein, else the first accession, else None.

    Args:
        accessions (list): sorted UniProt accessions of the protein's transcript
        ensembl_sequence (str): the Ensembl protein
        uniprot_sequences (dict): accession -> sequence
    """
    return next((a for a in accessions if uniprot_sequences.get(a) == ensembl_sequence),
                accessions[0] if accessions else None)


def is_segment_numbered_linearly(segment):
    """Returns whether a segment's author numbers are integers that advance one per residue, like its UniProt range."""
    try:
        pdb_begin, pdb_end = int(segment.pdbBeg), int(segment.pdbEnd)
    except ValueError:
        return False
    return pdb_end - pdb_begin == segment.resEnd - segment.resBeg == segment.spEnd - segment.spBeg


def find_resolved_residues_in_uniprot_range(segments, accession, uniprot_start, uniprot_end):
    """Returns (UniProt position, position in the chain's sequence, PDB author number) of each resolved residue of
    accession in a UniProt range, sorted by UniProt position.

    Args:
        segments (list): the chain's resolved SiftsSegments; those of accession that overlap the range must be
            numbered linearly (see is_segment_numbered_linearly)
        accession (str): UniProt accession
        uniprot_start (int): 1-based first UniProt residue of the range
        uniprot_end (int): 1-based last UniProt residue of the range
    """
    residues = []
    for segment in segments:
        if segment.accession != accession:
            continue
        for uniprot_position in range(max(segment.spBeg, uniprot_start), min(segment.spEnd, uniprot_end) + 1):
            offset = uniprot_position - segment.spBeg
            residues.append((uniprot_position, segment.resBeg + offset, int(segment.pdbBeg) + offset))
    return sorted(residues)


def count_resolved_residues_in_uniprot_range(segments, accession, uniprot_start, uniprot_end):
    """Returns how many residues of accession in a UniProt range are in the segments."""
    return sum(max(0, min(s.spEnd, uniprot_end) - max(s.spBeg, uniprot_start) + 1)
               for s in segments if s.accession == accession)


def group_resolved_residues_into_runs_of_author_numbers(resolved_residues):
    """Groups resolved residues into runs whose author numbers advance one per position in the chain's sequence.

    Residues between two resolved residues of a run, such as extra repeat copies of a construct that have no UniProt
    number, lie inside the run's author number range, so highlighting the range highlights them too.

    Args:
        resolved_residues (list): see find_resolved_residues_in_uniprot_range

    Returns:
        list: [first chain position, last chain position, first author number, last author number] of each run
    """
    runs = []
    for _, position, author_number in resolved_residues:
        if runs and position > runs[-1][1] and author_number - position == runs[-1][2] - runs[-1][0]:
            runs[-1][1], runs[-1][3] = position, author_number
        else:
            runs.append([position, position, author_number, author_number])
    return runs


def parse_author_number_span(segment):
    """Returns [lower, higher] of a segment's first and last author numbers without insertion codes, or None if
    either has no number."""
    numbers = [re.match(r"-?\d+", value) for value in (segment.pdbBeg, segment.pdbEnd)]
    return None if None in numbers else sorted(int(number.group()) for number in numbers)


def do_other_residues_share_author_numbers_of_runs(segments, accession, runs):
    """Returns whether a resolved residue outside the repeat may have an author number inside a run's range, which
    would make highlighting the range select more than the repeat.

    A linearly numbered segment of the repeat's protein conflicts only if its numbers overlap a run's with a different
    offset from the chain position. Any other segment, such as a fused partner inserted inside the repeat, conflicts
    if the span between its first and last author number overlaps a run's.

    Args:
        segments (list): all resolved SiftsSegments of the chain
        accession (str): UniProt accession of the repeat's protein
        runs (list): see group_resolved_residues_into_runs_of_author_numbers
    """
    for segment in segments:
        span = parse_author_number_span(segment)
        if span is None:
            return True
        low, high = span
        for first_position, _, first_author_number, last_author_number in runs:
            if low <= last_author_number and first_author_number <= high and not (
                    segment.accession == accession and is_segment_numbered_linearly(segment)
                    and int(segment.pdbBeg) - segment.resBeg == first_author_number - first_position):
                return True
    return False


def find_repeat_length_in_structure(resolved_repeat_residues, all_mapped_segments, accession, repeat_start,
                                    repeat_end):
    """Returns the number of residues the construct has in place of the UniProt repeat, or None if unknown.

    When both ends of the repeat are resolved, it's the number of residues between them in the chain's sequence.
    Otherwise, if one segment of all of the chain's mapped residues (resolved or not) holds the whole repeat and has
    no gaps on either side, the repeat has UniProt's length.

    Args:
        resolved_repeat_residues (list): see find_resolved_residues_in_uniprot_range
        all_mapped_segments (list): SiftsSegments of the chain from pdb_chain_uniprot.tsv.gz
        accession (str): UniProt accession
        repeat_start (int): 1-based first UniProt residue of the repeat
        repeat_end (int): 1-based last UniProt residue of the repeat
    """
    if resolved_repeat_residues[0][0] == repeat_start and resolved_repeat_residues[-1][0] == repeat_end:
        return resolved_repeat_residues[-1][1] - resolved_repeat_residues[0][1] + 1
    if any(s.accession == accession and s.spBeg <= repeat_start and repeat_end <= s.spEnd
           and s.resEnd - s.resBeg == s.spEnd - s.spBeg for s in all_mapped_segments):
        return repeat_end - repeat_start + 1
    return None


def describe_chains_that_resolve_repeat(accession, repeat_start, repeat_end, chain_keys, observed_segments_by_chain,
                                        all_mapped_segments_by_chain, methods, resolutions):
    """Describes each chain whose resolved residues include at least one residue of a repeat.

    Args:
        accession (str): UniProt accession of the protein
        repeat_start (int): 1-based first UniProt residue of the repeat
        repeat_end (int): 1-based last UniProt residue of the repeat
        chain_keys (iterable): (PDB id, chain) of the chains that have a resolved segment of accession
        observed_segments_by_chain (dict): (PDB id, chain) -> SiftsSegments from uniprot_segments_observed.tsv.gz
        all_mapped_segments_by_chain (dict): (PDB id, chain) -> SiftsSegments from pdb_chain_uniprot.tsv.gz
        methods (dict): PDB id -> method
        resolutions (dict): PDB id -> resolution in Å

    Returns:
        tuple: (list of dicts, one per chain, with pdbId, authorChainId, method, resolutionInAngstroms,
            numRepeatResiduesResolved, highlightedAuthorResidueRanges, fractionOfResolvedChainThatIsThisProtein,
            otherUniprotAccessionsInChain, authorResidueRangesOfOtherProteins, repeatLengthInStructure,
            numResolvedResiduesOfThisProtein and
            numResolvedResiduesOfThisProteinNearRepeat; collections.Counter of the reasons chains were skipped)
    """
    descriptions = []
    skipped_chain_counts = collections.Counter()
    for pdb_id, chain_id in sorted(chain_keys):
        segments = observed_segments_by_chain[(pdb_id, chain_id)]
        if any(not is_segment_numbered_linearly(s) and s.accession == accession and s.spBeg <= repeat_end
               and repeat_start <= s.spEnd for s in segments):
            skipped_chain_counts["the repeat is in a segment with insertion codes or non-linear author numbering"] += 1
            continue
        resolved_repeat_residues = find_resolved_residues_in_uniprot_range(
            segments, accession, repeat_start, repeat_end)
        if not resolved_repeat_residues:
            continue
        if len({uniprot_position for uniprot_position, _, _ in resolved_repeat_residues}) < len(resolved_repeat_residues):
            skipped_chain_counts["the chain holds more than one copy of the repeat"] += 1
            continue
        runs =group_resolved_residues_into_runs_of_author_numbers(resolved_repeat_residues)
        if do_other_residues_share_author_numbers_of_runs(segments, accession, runs):
            skipped_chain_counts["other residues of the chain may share the repeat's author numbers"] += 1
            continue
        num_resolved_residues_of_this_protein = sum(s.resEnd - s.resBeg + 1 for s in segments if s.accession == accession)
        descriptions.append({
            "pdbId": pdb_id,
            "authorChainId": chain_id,
            "method": methods.get(pdb_id, "other"),
            "resolutionInAngstroms": resolutions.get(pdb_id),
            "numRepeatResiduesResolved": len(resolved_repeat_residues),
            "highlightedAuthorResidueRanges": [[first_author, last_author] for _, _, first_author, last_author in runs],
            "fractionOfResolvedChainThatIsThisProtein": round(
                num_resolved_residues_of_this_protein / sum(s.resEnd - s.resBeg + 1 for s in segments), 3),
            "otherUniprotAccessionsInChain": sorted({s.accession for s in segments} - {accession}),
            # Every segment has an author number span here, since do_other_residues_share_author_numbers_of_runs
            # skips chains with a segment that has none
            "authorResidueRangesOfOtherProteins": sorted(
                parse_author_number_span(s) for s in segments if s.accession != accession),
            "repeatLengthInStructure": find_repeat_length_in_structure(
                resolved_repeat_residues, all_mapped_segments_by_chain.get((pdb_id, chain_id), []), accession,
                repeat_start, repeat_end),
            "numResolvedResiduesOfThisProtein": num_resolved_residues_of_this_protein,
            "numResolvedResiduesOfThisProteinNearRepeat": count_resolved_residues_in_uniprot_range(
                segments, accession, repeat_start - NUM_AMINO_ACIDS_NEAR_REPEAT,
                repeat_end + NUM_AMINO_ACIDS_NEAR_REPEAT),
        })
    return descriptions, skipped_chain_counts


def find_reasons_chain_is_not_eligible_as_default(description, repeat_length):
    """Returns the codes of the default structure rules a chain fails (empty if it can be the default).

    Args:
        description (dict): see describe_chains_that_resolve_repeat
        repeat_length (int): the number of residues of the repeat in UniProt
    """
    reasons = []
    if description["fractionOfResolvedChainThatIsThisProtein"] < MIN_FRACTION_OF_RESOLVED_CHAIN_THAT_IS_THIS_PROTEIN:
        reasons.append("mostly_other_protein")
    if description["numRepeatResiduesResolved"] < MIN_FRACTION_OF_REPEAT_RESOLVED * repeat_length:
        reasons.append("repeat_mostly_unresolved")
    if description["numResolvedResiduesOfThisProtein"] < MIN_RESOLVED_RESIDUES_OF_THIS_PROTEIN:
        reasons.append("too_few_resolved_residues")
    if description["repeatLengthInStructure"] != repeat_length:
        reasons.append("repeat_length_not_confirmed")
    if description["method"] == "other":
        reasons.append("other_method")
    elif description["method"] != "NMR" and (description["resolutionInAngstroms"] is None or description[
            "resolutionInAngstroms"] > RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS[-1]):
        reasons.append("low_resolution")
    return reasons


def compute_resolution_and_method_rank(description):
    """Returns (resolution bin, method order) for ranking: bins up to 2.0, 2.5, 3.0 and 3.5 Å, then worse, then no
    resolution, then NMR; X-ray before cryo-EM within a bin."""
    if description["method"] == "NMR":
        return len(RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS) + 2, 0
    resolution = description["resolutionInAngstroms"]
    if resolution is None:
        resolution_bin = len(RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS) + 1
    else:
        resolution_bin = next((i for i, limit in enumerate(RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS)
                               if resolution <= limit), len(RESOLUTION_BIN_UPPER_LIMITS_IN_ANGSTROMS))
    return resolution_bin, METHOD_ORDER_WITHIN_RESOLUTION_BIN[description["method"]]


def rank_experimental_chains_and_mark_default_candidates(descriptions, repeat_length):
    """Marks each chain's eligibility as the default, keeps the best chain of each entry, and ranks the entries.

    Args:
        descriptions (list): see describe_chains_that_resolve_repeat (each gets isEligibleAsDefault and
            reasonsNotEligibleAsDefault)
        repeat_length (int): the number of residues of the repeat in UniProt

    Returns:
        tuple: (the best MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS chains, best first; the number of entries)
    """
    for description in descriptions:
        description["reasonsNotEligibleAsDefault"] = find_reasons_chain_is_not_eligible_as_default(
            description, repeat_length)
        description["isEligibleAsDefault"] = not description["reasonsNotEligibleAsDefault"]

    def rank(description):
        return (not description["isEligibleAsDefault"], -description["numRepeatResiduesResolved"],
                compute_resolution_and_method_rank(description), -description["numResolvedResiduesOfThisProteinNearRepeat"],
                description["pdbId"], description["authorChainId"])

    best_chain_by_entry = {}
    for description in descriptions:
        best = best_chain_by_entry.get(description["pdbId"])
        if best is None or rank(description) < rank(best):
            best_chain_by_entry[description["pdbId"]] = description
    ranked = sorted(best_chain_by_entry.values(), key=rank)
    return ranked[:MAX_EXPERIMENTAL_STRUCTURES_LISTED_PER_LOCUS], len(ranked)


STRUCTURE_OUTPUT_FIELDS = [
    "pdbId", "authorChainId", "method", "resolutionInAngstroms", "numRepeatResiduesResolved",
    "highlightedAuthorResidueRanges", "fractionOfResolvedChainThatIsThisProtein", "otherUniprotAccessionsInChain",
    "authorResidueRangesOfOtherProteins", "repeatLengthInStructure", "numAtomsInEntry", "isEligibleAsDefault",
    "reasonsNotEligibleAsDefault"]


def build_protein_structure_details_json(details):
    """Returns the ProteinStructureDetails JSON value of a locus.

    Args:
        details (dict): the locus's fields, with experimentalStructures as from
            rank_experimental_chains_and_mark_default_candidates plus numAtomsInEntry
    """
    structures = [{key: structure[key] for key in STRUCTURE_OUTPUT_FIELDS}
                  for structure in details["experimentalStructures"]]
    return json.dumps({**details, "experimentalStructures": structures}, separators=(",", ":"))


def write_column_tsv(rows, output_path):
    """Writes (LocusId, JSON value) rows to a gzipped TSV with OUTPUT_COLUMNS as its header.

    Raises:
        ValueError: if a value contains a tab or a newline
    """
    with gzip.open(output_path, "wt") as f:
        f.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for row in rows:
            if any("\t" in value or "\n" in value for value in row):
                raise ValueError(f"A value of {row[0]} contains a tab or a newline")
            f.write("\t".join(row) + "\n")


def fetch_rcsb_deposited_atom_counts(pdb_ids, cache_path, batch_size=200):
    """Returns PDB id -> deposited atom count (atoms of one model) from RCSB's data API, reading and updating a cache.

    Entries RCSB doesn't know are left out.
    """
    cache_path = Path(cache_path)
    atom_counts = json.loads(cache_path.read_text()) if cache_path.exists() else {}
    missing = sorted(set(pdb_ids) - set(atom_counts))
    for i in range(0, len(missing), batch_size):
        batch = missing[i:i + batch_size]
        print(f"Fetching the atom counts of {len(batch)} entries from RCSB ({i:,} of {len(missing):,} done)")
        query = ("{entries(entry_ids: %s) {rcsb_id rcsb_entry_info {deposited_atom_count}}}"
                 % json.dumps([pdb_id.upper() for pdb_id in batch]))
        request = urllib.request.Request(RCSB_GRAPHQL_URL, data=json.dumps({"query": query}).encode(),
                                         headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(request, timeout=120) as response:
            for entry in filter(None, json.loads(response.read())["data"]["entries"] or []):
                atom_counts[entry["rcsb_id"].lower()] = entry["rcsb_entry_info"]["deposited_atom_count"]
        cache_path.write_text(json.dumps(atom_counts, sort_keys=True))
    return atom_counts


def parse_alpha_carbon_residue_names_from_mmcif(mmcif_text, author_chain_id):
    """Returns PDB author number -> residue name of each residue of a chain with an alpha carbon, in model 1, from an
    mmCIF file's atom_site table. Residues with an insertion code are left out."""
    columns = []
    residue_names = {}
    for line in mmcif_text.splitlines():
        if line.startswith("_atom_site."):
            columns.append(line.strip().split(".", 1)[1])
            continue
        if not columns or not line.startswith(("ATOM", "HETATM")):
            continue
        row = dict(zip(columns, line.split()))
        if (row.get("auth_asym_id") == author_chain_id and row.get("label_atom_id") == "CA"
                and row.get("pdbx_PDB_model_num", "1") == "1" and row.get("pdbx_PDB_ins_code") in ("?", ".")):
            residue_names[int(row["auth_seq_id"])] = row["label_comp_id"]
    return residue_names


def check_stored_chain_against_downloaded_file(mmcif_text, author_chain_id, expected_amino_acids_by_author_number):
    """Compares the resolved repeat residues of a stored chain with the chain file from RCSB.

    Args:
        mmcif_text (str): the chain's mmCIF file
        author_chain_id (str): the chain
        expected_amino_acids_by_author_number (dict): PDB author number -> UniProt amino acid, for the resolved repeat
            residues

    Returns:
        tuple: (number of expected residues missing from the file, number whose residue name differs from UniProt's)
    """
    residue_names = parse_alpha_carbon_residue_names_from_mmcif(mmcif_text, author_chain_id)
    num_missing = sum(number not in residue_names for number in expected_amino_acids_by_author_number)
    num_mismatched = sum(number in residue_names and ONE_LETTER_CODE_BY_RESIDUE_NAME.get(residue_names[number]) != aa
                         for number, aa in expected_amino_acids_by_author_number.items())
    return num_missing, num_mismatched


def download_input_files(download_dir):
    """Downloads the GENCODE, UniProt, SIFTS and wwPDB files that aren't in download_dir yet."""
    download_dir = Path(download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)
    for filename in [GENCODE_PROTEIN_FASTA, GENCODE_SWISSPROT_METADATA]:
        download_file(f"{GENCODE_URL}/{filename}", download_dir / filename)
    for filename in [SIFTS_OBSERVED_SEGMENTS_TSV, SIFTS_ALL_MAPPED_SEGMENTS_TSV]:
        download_file(f"{SIFTS_URL}/{filename}", download_dir / filename)
    # UniProt's stream endpoint can't resume a download, which download_file relies on
    for url, output_path in [(UNIPROT_HUMAN_SWISSPROT_FASTA_URL, download_dir / UNIPROT_HUMAN_SWISSPROT_FASTA),
                             (WWPDB_RESOLUTION_URL, download_dir / WWPDB_RESOLUTION_URL.split("/")[-1]),
                             (WWPDB_ENTRY_TYPE_URL, download_dir / WWPDB_ENTRY_TYPE_URL.split("/")[-1])]:
        if output_path.exists():
            continue
        print(f"Downloading {url}")
        # Renamed into place only once complete, so that an interrupted download isn't kept
        partial_path = output_path.with_name(output_path.name + ".partial")
        urllib.request.urlretrieve(url, partial_path)
        if output_path.name.endswith(".gz") and subprocess.run(["gzip", "-t", str(partial_path)]).returncode != 0:
            raise SystemExit(f"{url} was downloaded incompletely. Run again to retry.")
        partial_path.rename(output_path)


def format_structure_for_report(structure):
    """e.g. 3iot C X-ray 3.5 Å, 16 resolved, 12% this protein, repeat length 17, not eligible: mostly_other_protein"""
    resolution = f" {structure['resolutionInAngstroms']} Å" if structure["resolutionInAngstroms"] else ""
    eligibility = "eligible" if structure["isEligibleAsDefault"] else (
        "not eligible: " + ", ".join(structure["reasonsNotEligibleAsDefault"]))
    return (f"{structure['pdbId']} {structure['authorChainId']} {structure['method']}{resolution}, "
            f"{structure['numRepeatResiduesResolved']} resolved, "
            f"{structure['fractionOfResolvedChainThatIsThisProtein']:.0%} this protein, "
            f"repeat length {structure['repeatLengthInStructure']}, {eligibility}")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--pfam-and-mobidblite-tsv", default="TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz",
                        help="The output of build_pfam_and_mobidblite_annotations_for_catalog_loci.py, which gives "
                             "each coding locus's protein")
    parser.add_argument("--gencode-gtf", default="../splicing_prediction/gencode.v50.annotation.gtf.gz",
                        help="GENCODE v50 comprehensive GTF")
    parser.add_argument("--download-dir", default="downloads", help="Where the downloaded files go")
    parser.add_argument("--output-dir", default=".", help="Where the outputs go")
    parser.add_argument("--num-structures-to-check-against-downloaded-chains", type=int, default=100,
                        help="How many random stored chains to download from RCSB and check (0 to skip)")
    args = parser.parse_args()

    download_dir = Path(args.download_dir)
    output_dir = Path(args.output_dir)
    download_input_files(download_dir)

    print(f"Parsing {args.gencode_gtf}")
    with open_text(args.gencode_gtf) as f:
        proteins = parse_gencode_protein_coding_transcripts(f)
    with open_text(download_dir / GENCODE_PROTEIN_FASTA) as f:
        ensembl_sequences = {strip_version(header.split("|")[0]): sequence
                             for header, sequence in parse_fasta_sequences(f).items()}
    with open_text(download_dir / GENCODE_SWISSPROT_METADATA) as f:
        accessions_by_transcript = parse_gencode_swissprot_metadata(f)
    accessions_by_gene = collections.defaultdict(set)
    for protein in proteins.values():
        accessions_by_gene[protein["geneId"]].update(accessions_by_transcript.get(protein["transcriptId"], []))
    with open_text(download_dir / UNIPROT_HUMAN_SWISSPROT_FASTA) as f:
        uniprot_sequences = {header.split("|")[1]: sequence for header, sequence in parse_fasta_sequences(f).items()}
    print("Parsing the SIFTS files")
    with open_text(download_dir / SIFTS_OBSERVED_SEGMENTS_TSV) as f:
        sifts_release_line = f.readline().strip()
        observed_segments_by_chain = parse_sifts_segments_tsv(f)
    with open_text(download_dir / SIFTS_ALL_MAPPED_SEGMENTS_TSV) as f:
        all_mapped_segments_by_chain = parse_sifts_segments_tsv(f)
    chain_keys_by_accession = collections.defaultdict(set)
    for chain_key, segments in observed_segments_by_chain.items():
        for segment in segments:
            chain_keys_by_accession[segment.accession].add(chain_key)
    with open_text(download_dir / "resolu.idx") as f:
        resolutions = parse_wwpdb_resolutions(f)
    with open_text(download_dir / "pdb_entry_type.txt") as f:
        methods = parse_wwpdb_methods(f)
    num_observed_segments = sum(len(segments) for segments in observed_segments_by_chain.values())
    num_nonlinear_segments = sum(not is_segment_numbered_linearly(s)
                                 for segments in observed_segments_by_chain.values() for s in segments)

    ## Place each locus's repeat and find its structures
    counters = collections.Counter()
    output_details = []
    spot_check_rows = []
    with open_text(args.pfam_and_mobidblite_tsv) as f:
        header = f.readline().rstrip("\n").split("\t")
        loci = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
    print(f"Placing the repeats of {len(loci):,} loci")
    for locus in loci:
        _, start, end = locus["LocusId"].split("-")[:3]
        protein = proteins[locus["PfamAndMobiDBLiteProteinId"].split()[0]]
        ensembl_sequence = ensembl_sequences[protein["proteinId"]]
        ensembl_start, ensembl_end = convert_genomic_interval_to_amino_acid_range(
            protein["cdsPieces"], protein["strand"], protein["firstFrame"], int(start), int(end))
        # A locus in a trailing incomplete codon (no amino acid in the protein) gets the protein's last amino acid
        ensembl_start, ensembl_end = (min(aa, len(ensembl_sequence)) for aa in (ensembl_start, ensembl_end))
        accession = choose_uniprot_accession(
            accessions_by_transcript.get(protein["transcriptId"]) or sorted(accessions_by_gene[protein["geneId"]]),
            ensembl_sequence, uniprot_sequences)
        uniprot_sequence = uniprot_sequences.get(accession)
        if accession is None:
            uniprot_start, uniprot_end, reason = None, None, "no_swissprot_accession"
        elif uniprot_sequence is None:
            uniprot_start, uniprot_end, reason = None, None, "uniprot_sequence_not_found"
        else:
            uniprot_start, uniprot_end, reason = place_amino_acid_range_in_uniprot_sequence(
                ensembl_sequence, ensembl_start, ensembl_end, uniprot_sequence)
        counters["placement: " + (reason or ("identical sequences" if uniprot_sequence == ensembl_sequence
                                             else "placed by flanks"))] += 1

        structures, num_entries = [], 0
        if reason is None:
            descriptions, skipped_chain_counts = describe_chains_that_resolve_repeat(
                accession, uniprot_start, uniprot_end, chain_keys_by_accession.get(accession, ()),
                observed_segments_by_chain, all_mapped_segments_by_chain, methods, resolutions)
            counters.update({f"chains skipped: {what}": n for what, n in skipped_chain_counts.items()})
            structures, num_entries = rank_experimental_chains_and_mark_default_candidates(
                descriptions, uniprot_end - uniprot_start + 1)
            if not structures:
                counters["structures: none resolve the repeat"] += 1
            elif structures[0]["isEligibleAsDefault"]:
                counters["structures: at least one can be the default"] += 1
            else:
                counters["structures: some resolve the repeat, none can be the default"] += 1
            for structure in structures:
                for reason_not_eligible in structure["reasonsNotEligibleAsDefault"]:
                    counters[f"listed structures failing the rule: {reason_not_eligible}"] += 1
            counters["listed structures"] += len(structures)

        details = {
            "uniprotAccession": accession,
            "uniprotSequenceLength": len(uniprot_sequence) if uniprot_sequence else None,
            "uniprotSequenceMd5": hashlib.md5(uniprot_sequence.encode()).hexdigest() if uniprot_sequence else None,
            "repeatAaStartInEnsemblProtein": ensembl_start,
            "repeatAaEndInEnsemblProtein": ensembl_end,
            "repeatAaStartInUniprot": uniprot_start,
            "repeatAaEndInUniprot": uniprot_end,
            "repeatAminoAcidsInUniprot": uniprot_sequence[uniprot_start - 1:uniprot_end] if reason is None else None,
            "reasonRepeatNotPlaced": reason,
            "numExperimentalStructuresThatResolveRepeat": num_entries,
            "experimentalStructures": structures,
        }
        output_details.append((locus["LocusId"], protein, details))

    atom_counts = fetch_rcsb_deposited_atom_counts(
        {s["pdbId"] for _, _, details in output_details for s in details["experimentalStructures"]},
        download_dir / RCSB_ATOM_COUNTS_CACHE)
    rows = []
    for locus_id, protein, details in output_details:
        for structure in details["experimentalStructures"]:
            structure["numAtomsInEntry"] = atom_counts.get(structure["pdbId"])
        rows.append((locus_id, build_protein_structure_details_json(details)))
        if protein["geneName"] in SPOT_CHECK_GENES:
            spot_check_rows.append((
                protein["geneName"], locus_id, details["uniprotAccession"],
                f"{details['repeatAaStartInUniprot']}-{details['repeatAaEndInUniprot']}",
                details["repeatAminoAcidsInUniprot"] or details["reasonRepeatNotPlaced"],
                details["numExperimentalStructuresThatResolveRepeat"],
                "; ".join(format_structure_for_report(s) for s in details["experimentalStructures"][:3])))
    output_path = output_dir / "TRExplorer_v2.1_ProteinStructureDetails_column.tsv.gz"
    write_column_tsv(rows, output_path)
    print(f"Wrote {len(rows):,} rows to {output_path}")

    num_placed = sum(details["reasonRepeatNotPlaced"] is None for _, _, details in output_details)
    num_with_structures = sum(bool(details["experimentalStructures"]) for _, _, details in output_details)
    report_sections = [("Inputs", build_html_table(["What", "Value"], [
        ("SIFTS resolved segments file", sifts_release_line),
        ("UniProt human Swiss-Prot FASTA downloaded", time.strftime("%Y-%m-%d", time.localtime(
            (download_dir / UNIPROT_HUMAN_SWISSPROT_FASTA).stat().st_mtime))),
        ("UniProt human Swiss-Prot sequences", f"{len(uniprot_sequences):,}"),
        ("SIFTS resolved segments", f"{num_observed_segments:,}"),
        ("of which have insertion codes or non-linear author numbering", f"{num_nonlinear_segments:,}"),
    ]))]
    report_sections.append(("Counts",
        f"<p>{len(rows):,} loci; {num_placed:,} repeats placed on UniProt; {num_with_structures:,} with at least one "
        f"experimental structure</p>" + build_html_table(
        ["Count", "What"], [(f"{n:,}", what) for what, n in sorted(counters.items())])))

    default_atom_counts = sorted(
        details["experimentalStructures"][0]["numAtomsInEntry"] for _, _, details in output_details
        if details["experimentalStructures"] and details["experimentalStructures"][0]["isEligibleAsDefault"]
        and details["experimentalStructures"][0]["numAtomsInEntry"] is not None)
    if default_atom_counts:
        report_sections.append(("Atom counts of the default entries", "<p>The page downloads the whole entry up to "
            "30,000 atoms, and only the chain with the repeat above that.</p>" + build_html_table(
            ["What", "Value"], [
                ("default entries with an atom count", f"{len(default_atom_counts):,}"),
                ("median", f"{statistics.median(default_atom_counts):,.0f}"),
                ("90th percentile", f"{default_atom_counts[int(0.9 * (len(default_atom_counts) - 1))]:,}"),
                ("largest", f"{default_atom_counts[-1]:,}"),
                ("over 30,000 atoms", f"{sum(n > 30_000 for n in default_atom_counts):,}"),
            ])))
    report_sections.append(("Spot checks of known disease genes", build_html_table(
        ["Gene", "LocusId", "UniProt", "UniProt range", "Repeat", "Structures", "First 3 listed"],
        sorted(spot_check_rows))))

    ## Check stored chains against the chain files from RCSB
    if args.num_structures_to_check_against_downloaded_chains:
        stored_chains = sorted({(s["pdbId"], s["authorChainId"], details["uniprotAccession"],
                                 details["repeatAaStartInUniprot"], details["repeatAaEndInUniprot"])
                                for _, _, details in output_details for s in details["experimentalStructures"]})
        sampled_chains = random.Random(1).sample(
            stored_chains, min(args.num_structures_to_check_against_downloaded_chains, len(stored_chains)))
        print(f"Checking {len(sampled_chains)} stored chains against the chain files from RCSB")
        check_rows = []
        for pdb_id, chain_id, accession, repeat_start, repeat_end in sampled_chains:
            residues = find_resolved_residues_in_uniprot_range(
                observed_segments_by_chain[(pdb_id, chain_id)],
                accession, repeat_start, repeat_end)
            mmcif_text = fetch_text(f"https://models.rcsb.org/v1/{pdb_id}/atoms?auth_asym_id={chain_id}"
                                    f"&model_nums=1&encoding=cif", {"User-Agent": "Mozilla/5.0"})
            if mmcif_text is None:
                check_rows.append((pdb_id, chain_id, accession, len(residues), "download failed", ""))
                continue
            num_missing, num_mismatched = check_stored_chain_against_downloaded_file(
                mmcif_text, chain_id, {author: uniprot_sequences[accession][position - 1]
                                       for position, _, author in residues})
            check_rows.append((pdb_id, chain_id, accession, len(residues), num_missing, num_mismatched))
            time.sleep(0.1)
        # A few residue names that differ from UniProt's are point mutations in the construct; most of them differing,
        # or a residue missing from the file, would mean the highlighted numbers are wrong
        num_bad = sum(row[4] != 0 or 2 * row[5] > row[3] for row in check_rows)
        report_sections.append(("Stored chains checked against the chain files from RCSB", format_check(
            num_bad == 0, f"{num_bad} of {len(check_rows)} random stored chains have resolved repeat residues that "
                          f"are missing from the file, or mostly residue names that differ from UniProt's (a few "
                          f"differences are point mutations in the construct)") + build_html_table(
            ["PDB", "Chain", "UniProt", "Resolved repeat residues", "Missing from file", "Residue name differs"],
            [row for row in check_rows if row[4] != 0 or row[5] != 0])))

    report_path = output_dir / "Protein_structure_details_report.html"
    write_report(report_path, report_sections, title="Protein structure details for TRExplorer catalog loci")
    print(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
