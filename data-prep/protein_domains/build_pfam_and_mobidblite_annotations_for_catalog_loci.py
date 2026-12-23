"""Builds the Pfam and MobiDB-lite columns and IGV tracks for TRExplorer catalog loci in protein coding exons.

For every catalog locus in a protein's coding exons, one protein is chosen, and the Pfam matches and MobiDB-lite
disordered regions of that protein whose coding bases overlap the locus are recorded. All annotations are hg38 only.

Which protein:
  1. The gene: if ManeGeneRegion is CDS, the gene in ManeGeneId (ManeGeneName); else if GencodeGeneRegion is CDS, the
     gene in GencodeGeneId (GencodeGeneName); otherwise the locus gets no protein and all five columns stay empty.
  2. The candidates: that gene's GENCODE v50 protein_coding transcripts with at least one coding base inside the locus.
  3. The first of: the MANE Select one, a MANE Plus Clinical one, the Ensembl canonical one, then the one with the
     longest protein. Ties go to the lowest ENSP ID, so the result is the same on every run.

The Pfam and MobiDB-lite amino acid ranges are those Ensembl 116 (GENCODE v50's release) computed with Pfam 37.4 and
MobiDB-lite 4.0 (its analysis table) for each protein, in its
protein_feature table. A Pfam match or disordered region counts for a locus when at least one coding base of the locus
lies in the match's coding bases. MobiDB-lite regions that overlap each other (e.g. HTT's 18-37 and 38-78 inside 14-85)
are merged into one.

Outputs, written to the output directory:
  TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz: LocusId plus the five columns, one row per locus that gets a
      protein (an empty value is NULL in BigQuery):
        PfamDomains: e.g. "PF20926 Htt_N-HEAT_1 [Repeat] (aa 132-282)", several joined with "; "
        MobiDBLiteDisorderedRegions: e.g. "aa 14-85", several joined with "; "
        PfamAndMobiDBLiteProteinId: e.g. "ENSP00000347184 (MANE Select)"
        PfamDomainDetails: JSON list, one dict per Pfam match (accession, shortName, description, type, aaStart, aaEnd,
            chrom, genomicStart, genomicEnd)
        MobiDBLiteDisorderedRegionDetails: JSON list, one dict per disordered region (aaStart, aaEnd, chrom,
            genomicStart, genomicEnd)
      genomicStart and genomicEnd span the match's coding bases, 0-based start and 1-based end like ReferenceRegion.
  Pfam_domains.Ensembl116.hg38.gtf.gz and MobiDBLite_disordered_regions.Ensembl116.hg38.gtf.gz (with .tbi): IGV
      tracks with one feature per match, drawn over its exon pieces, for every MANE Select protein plus the proteins
      chosen for loci outside MANE Select coding exons.
  Pfam_and_MobiDBLite_annotations_report.html: counts and the results of the checks below.

Checks:
  - each complete coding sequence's length is 3 times its protein length (from the GENCODE protein FASTA)
  - every Pfam and MobiDB-lite range fits inside its protein
  - every Pfam accession is in Pfam 39.0
  - the amino acid to genome conversion matches Ensembl's own (REST map/translation endpoint) on a random sample
  - Ensembl's Pfam ranges match InterPro's on a random sample of MANE Select proteins with a UniProt Swiss-Prot ID
  - spot checks of known disease loci (HTT, ATXN1, ATXN3, PABPN1, ARX, FOXL2)

Usage:
    python3 build_pfam_and_mobidblite_annotations_for_catalog_loci.py
"""

import argparse
import collections
import gzip
import html
import json
import random
import re
import subprocess
import time
import urllib.request
from pathlib import Path

import pandas as pd

ENSEMBL_MYSQL_URL = "https://ftp.ensembl.org/pub/release-116/mysql/homo_sapiens_core_116_38"
ENSEMBL_FILES = ["protein_feature.txt.gz", "analysis.txt.gz", "translation.txt.gz"]
PFAM_DAT_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam39.0/Pfam-A.hmm.dat.gz"
GENCODE_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50"
GENCODE_PROTEIN_FASTA = "gencode.v50.pc_translations.fa.gz"
GENCODE_SWISSPROT_METADATA = "gencode.v50.metadata.SwissProt.gz"

ENSEMBL_REST_URL = "https://rest.ensembl.org"
INTERPRO_API_URL = "https://www.ebi.ac.uk/interpro/api"

OUTPUT_COLUMNS = [
    "LocusId", "PfamDomains", "MobiDBLiteDisorderedRegions", "PfamAndMobiDBLiteProteinId", "PfamDomainDetails",
    "MobiDBLiteDisorderedRegionDetails",
]

# The protein selection rules, in order of preference
PROTEIN_SELECTION_RULES = ["MANE Select", "MANE Plus Clinical", "Ensembl canonical", "longest isoform"]
GTF_TAG_BY_PROTEIN_SELECTION_RULE = {
    "MANE Select": "MANE_Select", "MANE Plus Clinical": "MANE_Plus_Clinical", "Ensembl canonical": "Ensembl_canonical"}

SPOT_CHECK_GENES = ["HTT", "ATXN1", "ATXN3", "PABPN1", "ARX", "FOXL2"]


def strip_version(stable_id):
    """Returns an Ensembl stable ID without its version, e.g. ENSP00000347184.5 -> ENSP00000347184"""
    return re.sub(r"\.\d+", "", stable_id)


def download_file(url, output_path):
    """Downloads a URL to output_path unless it's already there, resuming and retrying after stalls (Ensembl's server
    often stalls), then checks that the gzip file is complete.

    Raises:
        SystemExit: if the file is still incomplete after 20 attempts
    """
    output_path = Path(output_path)
    if output_path.exists() and subprocess.run(["gzip", "-t", str(output_path)], capture_output=True).returncode == 0:
        return
    for attempt in range(20):
        print(f"Downloading {url} (attempt {attempt + 1})")
        # --fail keeps an HTTP error page out of the file, which the next attempt would otherwise resume after
        subprocess.run(["curl", "-sS", "--fail", "--location", "--speed-limit", "10000", "--speed-time", "30", "-C",
                        "-", "-o", str(output_path), url])
        if subprocess.run(["gzip", "-t", str(output_path)], capture_output=True).returncode == 0:
            return
        # A file that doesn't start like a gzip file can't be resumed, so the next attempt starts over
        if output_path.exists() and output_path.read_bytes()[:2] != b"\x1f\x8b":
            output_path.unlink()
    raise SystemExit(f"{output_path} is still incomplete after 20 download attempts")


def check_ensembl_file_checksums(download_dir):
    """Checks the downloaded Ensembl files against Ensembl's CHECKSUMS file, which lists the checksum and size in 1 KB
    blocks that the `sum` command prints.

    Raises:
        SystemExit: if a file's checksum doesn't match
    """
    expected = {}
    with open(Path(download_dir) / "CHECKSUMS") as f:
        for line in f:
            checksum, blocks, filename = line.split()
            expected[filename] = (int(checksum), int(blocks))
    for filename in ENSEMBL_FILES:
        sum_output = subprocess.run(["sum", str(Path(download_dir) / filename)], capture_output=True, text=True,
                                    check=True).stdout
        if tuple(int(value) for value in sum_output.split()[:2]) != expected[filename]:
            raise SystemExit(f"{filename} doesn't match its checksum in CHECKSUMS. Delete it and run again.")


def download_input_files(download_dir):
    """Downloads the Ensembl, Pfam and GENCODE files that aren't in download_dir yet, and checks them."""
    download_dir = Path(download_dir)
    download_dir.mkdir(parents=True, exist_ok=True)
    if not (download_dir / "CHECKSUMS").exists():
        urllib.request.urlretrieve(f"{ENSEMBL_MYSQL_URL}/CHECKSUMS", download_dir / "CHECKSUMS")
    for filename in ENSEMBL_FILES:
        download_file(f"{ENSEMBL_MYSQL_URL}/{filename}", download_dir / filename)
    check_ensembl_file_checksums(download_dir)
    download_file(PFAM_DAT_URL, download_dir / "Pfam-A.hmm.dat.gz")
    for filename in [GENCODE_PROTEIN_FASTA, GENCODE_SWISSPROT_METADATA]:
        download_file(f"{GENCODE_URL}/{filename}", download_dir / filename)


def parse_gtf_attributes(attributes_text):
    """Returns the key "value" attributes of a GTF line as a dict, and its tags as a set."""
    attributes = {}
    tags = set()
    for key, value in re.findall(r'(\S+) "([^"]*)"', attributes_text):
        if key == "tag":
            tags.add(value)
        else:
            attributes[key] = value
    return attributes, tags


def parse_gencode_protein_coding_transcripts(gtf_lines):
    """Returns the coding exons of each protein_coding transcript in a GENCODE GTF.

    Args:
        gtf_lines (iterable): the lines of the GTF

    Returns:
        dict: protein ID without version -> dict with proteinId, transcriptId, geneId (all without version), geneName,
            chrom, strand, tags (set), cdsPieces (list of (0-based start, 1-based end), in transcript order, i.e. from
            the protein's N-terminus) and firstFrame (the GTF frame of the first piece)
    """
    frames_and_pieces_by_protein = collections.defaultdict(list)
    proteins = {}
    for line in gtf_lines:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if fields[2] != "CDS":
            continue
        attributes, tags = parse_gtf_attributes(fields[8])
        if attributes.get("transcript_type") != "protein_coding":
            continue
        protein_id = strip_version(attributes["protein_id"])
        frames_and_pieces_by_protein[protein_id].append((int(fields[3]) - 1, int(fields[4]), int(fields[7])))
        proteins.setdefault(protein_id, {
            "proteinId": protein_id,
            "proteinIdWithVersion": attributes["protein_id"],
            "transcriptId": strip_version(attributes["transcript_id"]),
            "geneId": strip_version(attributes["gene_id"]),
            "geneName": attributes["gene_name"],
            "chrom": fields[0],
            "strand": fields[6],
            "tags": tags,
        })

    for protein_id, frames_and_pieces in frames_and_pieces_by_protein.items():
        frames_and_pieces.sort(reverse=proteins[protein_id]["strand"] == "-")
        proteins[protein_id]["cdsPieces"] = [(start, end) for start, end, _ in frames_and_pieces]
        proteins[protein_id]["firstFrame"] = frames_and_pieces[0][2]
    return proteins


def convert_amino_acid_range_to_genomic_pieces(cds_pieces, strand, first_frame, aa_start, aa_end):
    """Returns the genomic intervals of the coding bases of an amino acid range of a protein.

    When the coding sequence starts with an incomplete codon (GTF frame 1 or 2), Ensembl's protein starts with an X for
    that partial codon, so the first (3 - frame) % 3 positions of the first codon are missing from the genome.

    Args:
        cds_pieces (list): (0-based start, 1-based end) of the coding exon pieces, in transcript order
        strand (str): "+" or "-"
        first_frame (int): the GTF frame (0, 1 or 2) of the first piece
        aa_start (int): 1-based first amino acid of the range
        aa_end (int): 1-based last amino acid of the range

    Returns:
        list: (0-based start, 1-based end) genomic intervals, sorted by start; empty if no coding base is in the range
    """
    num_missing_bases_of_first_codon = (3 - first_frame) % 3
    range_start = max(0, 3 * (aa_start - 1) - num_missing_bases_of_first_codon)
    range_end = 3 * aa_end - num_missing_bases_of_first_codon
    genomic_pieces = []
    offset = 0
    for piece_start, piece_end in cds_pieces:
        overlap_start = max(range_start, offset)
        overlap_end = min(range_end, offset + piece_end - piece_start)
        if overlap_start < overlap_end:
            if strand == "+":
                genomic_pieces.append((piece_start + overlap_start - offset, piece_start + overlap_end - offset))
            else:
                genomic_pieces.append((piece_end - (overlap_end - offset), piece_end - (overlap_start - offset)))
        offset += piece_end - piece_start
    return sorted(genomic_pieces)


def do_intervals_overlap(intervals, start, end):
    """Returns whether any (0-based start, 1-based end) interval shares at least 1 base with [start, end)."""
    return any(interval_start < end and start < interval_end for interval_start, interval_end in intervals)


def merge_overlapping_amino_acid_ranges(ranges):
    """Returns the (start, end) amino acid ranges with overlapping ones merged, sorted by start.

    Example: [(14, 85), (18, 37), (38, 78)] -> [(14, 85)]
    """
    merged = []
    for start, end in sorted(ranges):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


def choose_protein(candidate_proteins, protein_lengths):
    """Returns the protein chosen for a locus among the candidates, and the rule that chose it.

    Args:
        candidate_proteins (list): protein dicts from parse_gencode_protein_coding_transcripts
        protein_lengths (dict): protein ID -> length in amino acids

    Returns:
        tuple: (protein dict, rule in PROTEIN_SELECTION_RULES), or (None, None) if there are no candidates
    """
    def get_rule(protein):
        return next((rule for rule, tag in GTF_TAG_BY_PROTEIN_SELECTION_RULE.items() if tag in protein["tags"]),
                    "longest isoform")

    if not candidate_proteins:
        return None, None
    chosen = min(candidate_proteins, key=lambda protein: (
        PROTEIN_SELECTION_RULES.index(get_rule(protein)), -protein_lengths[protein["proteinId"]], protein["proteinId"]))
    return chosen, get_rule(chosen)


def parse_ensembl_protein_features(protein_feature_lines, analysis_lines, translation_lines):
    """Returns the Pfam and MobiDB-lite ranges of each Ensembl protein.

    Args:
        protein_feature_lines (iterable): lines of Ensembl's protein_feature.txt
        analysis_lines (iterable): lines of Ensembl's analysis.txt
        translation_lines (iterable): lines of Ensembl's translation.txt

    Returns:
        tuple: (dict: protein ID -> {"pfam": set of (aa start, aa end, Pfam accession, Pfam short name in Ensembl),
            "mobidblite": set of (aa start, aa end)}, dict: protein ID -> its version in Ensembl)
    """
    analysis_names = {fields[0]: fields[2] for fields in (line.rstrip("\n").split("\t") for line in analysis_lines)}
    protein_ids_by_translation_id = {}
    protein_versions = {}
    for line in translation_lines:
        fields = line.rstrip("\n").split("\t")
        protein_ids_by_translation_id[fields[0]] = fields[6]
        protein_versions[fields[6]] = fields[7]

    features = collections.defaultdict(lambda: {"pfam": set(), "mobidblite": set()})
    for line in protein_feature_lines:
        fields = line.rstrip("\n").split("\t")
        analysis_name = analysis_names[fields[7]]
        if analysis_name not in ("pfam", "mobidblite"):
            continue
        protein_id = protein_ids_by_translation_id[fields[1]]
        aa_range = (int(fields[2]), int(fields[3]))
        if analysis_name == "pfam":
            features[protein_id]["pfam"].add(aa_range + (fields[6].split(".")[0], fields[12]))
        else:
            features[protein_id]["mobidblite"].add(aa_range)
    return dict(features), protein_versions


def parse_pfam_entries(pfam_dat_lines):
    """Returns accession (without version) -> {"shortName", "description", "type"} from Pfam-A.hmm.dat."""
    entries = {}
    entry = {}
    for line in pfam_dat_lines:
        if line.startswith("#=GF "):
            key, value = line[5:7], line[7:].strip()
            entry[key] = value
        elif line.startswith("//"):
            entries[entry["AC"].split(".")[0]] = {
                "shortName": entry["ID"], "description": entry["DE"], "type": entry["TP"]}
            entry = {}
    return entries


def parse_protein_lengths_from_gencode_fasta(fasta_lines):
    """Returns protein ID (without version) -> length, read from the headers of GENCODE's pc_translations FASTA."""
    return {strip_version(line[1:].split("|")[0]): int(line.rstrip("\n").split("|")[-1])
            for line in fasta_lines if line.startswith(">")}


def build_pfam_match_records(protein, ensembl_features, pfam_entries):
    """Returns one dict per Pfam match of a protein, sorted by its start on the protein.

    Each has accession, shortName, description, type, aaStart, aaEnd, chrom, genomicStart, genomicEnd and
    genomicPieces. For an accession that isn't in Pfam 39.0, the short name is Ensembl's, and the description and type
    are empty.
    """
    records = []
    for aa_start, aa_end, accession, ensembl_short_name in sorted(ensembl_features.get("pfam", ())):
        entry = pfam_entries.get(accession, {"shortName": ensembl_short_name, "description": "", "type": ""})
        records.append({"accession": accession, **entry,
                        **build_genomic_fields(protein, aa_start, aa_end)})
    return records


def build_disordered_region_records(protein, ensembl_features):
    """Returns one dict per merged MobiDB-lite disordered region of a protein, sorted by its start on the protein.

    Each has aaStart, aaEnd, chrom, genomicStart, genomicEnd and genomicPieces.
    """
    return [build_genomic_fields(protein, aa_start, aa_end)
            for aa_start, aa_end in merge_overlapping_amino_acid_ranges(ensembl_features.get("mobidblite", ()))]


def build_genomic_fields(protein, aa_start, aa_end):
    """Returns aaStart, aaEnd, chrom, genomicStart, genomicEnd and genomicPieces of an amino acid range of a protein."""
    pieces = convert_amino_acid_range_to_genomic_pieces(
        protein["cdsPieces"], protein["strand"], protein["firstFrame"], aa_start, aa_end)
    return {"aaStart": aa_start, "aaEnd": aa_end, "chrom": protein["chrom"],
            "genomicStart": pieces[0][0] if pieces else None, "genomicEnd": pieces[-1][1] if pieces else None,
            "genomicPieces": pieces}


def format_pfam_match(record):
    """e.g. PF20926 Htt_N-HEAT_1 [Repeat] (aa 132-282), or PF04048 Sec8_N (aa 1-10) for an accession not in Pfam 39.0"""
    pfam_type = f" [{record['type']}]" if record["type"] else ""
    return f"{record['accession']} {record['shortName']}{pfam_type} (aa {record['aaStart']}-{record['aaEnd']})"


def build_locus_column_values(locus_id, protein, rule, pfam_records, disordered_region_records, locus_start, locus_end):
    """Returns the output row of a locus: its LocusId and the five columns, with the matches that overlap the locus."""
    overlapping_pfam = [r for r in pfam_records if do_intervals_overlap(r["genomicPieces"], locus_start, locus_end)]
    overlapping_disordered = [
        r for r in disordered_region_records if do_intervals_overlap(r["genomicPieces"], locus_start, locus_end)]
    return {
        "LocusId": locus_id,
        "PfamDomains": "; ".join(format_pfam_match(r) for r in overlapping_pfam),
        "MobiDBLiteDisorderedRegions": "; ".join(f"aa {r['aaStart']}-{r['aaEnd']}" for r in overlapping_disordered),
        "PfamAndMobiDBLiteProteinId": f"{protein['proteinId']} ({rule})",
        "PfamDomainDetails": json.dumps([
            {k: r[k] for k in ("accession", "shortName", "description", "type", "aaStart", "aaEnd", "chrom",
                               "genomicStart", "genomicEnd")}
            for r in overlapping_pfam]) if overlapping_pfam else "",
        "MobiDBLiteDisorderedRegionDetails": json.dumps([
            {k: r[k] for k in ("aaStart", "aaEnd", "chrom", "genomicStart", "genomicEnd")}
            for r in overlapping_disordered]) if overlapping_disordered else "",
    }


def write_locus_columns_tsv(rows, output_path):
    """Writes the rows of build_locus_column_values to a gzipped TSV with OUTPUT_COLUMNS as its header.

    Values are written as they are, without CSV quoting, so that the JSON columns stay valid JSON for the plain
    tab-splitting reader (bigquery-proxy/bigquery_loader_utils.read_locus_id_to_column_values_lookup_from_tsv).

    Raises:
        ValueError: if a value contains a tab or a newline
    """
    with gzip.open(output_path, "wt") as f:
        f.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for row in rows:
            values = [row[column] for column in OUTPUT_COLUMNS]
            if any("\t" in value or "\n" in value for value in values):
                raise ValueError(f"A value of {row['LocusId']} contains a tab or a newline: {values}")
            f.write("\t".join(values) + "\n")


def parse_reference_region(reference_region):
    """chr4:3074876-3074933 -> ("chr4", 3074876, 3074933); the start is 0-based, as in ReferenceRegion"""
    chrom, start_and_end = reference_region.rsplit(":", 1)
    start, end = start_and_end.split("-")
    return chrom if chrom.startswith("chr") else f"chr{chrom}", int(start), int(end)


def find_locus_gene(locus):
    """Returns (gene ID, gene name) of the gene whose protein a locus gets, or (None, None).

    The gene is the MANE gene if ManeGeneRegion is CDS, else the GENCODE gene if GencodeGeneRegion is CDS.
    """
    for prefix in ("Mane", "Gencode"):
        if locus[f"{prefix}GeneRegion"] == "CDS":
            return strip_version(str(locus[f"{prefix}GeneId"])), str(locus[f"{prefix}GeneName"])
    return None, None


def escape_gtf_attribute_value(value):
    """Replaces the characters that would end a GTF attribute value early: double quotes and semicolons."""
    return str(value).replace('"', "'").replace(";", ",")


def build_gtf_lines_for_match(protein, record, feature_id, name, extra_attributes):
    """Returns the transcript line and one exon line per genomic piece that draw a match as one IGV feature.

    Args:
        protein (dict): see parse_gencode_protein_coding_transcripts
        record (dict): a Pfam match or disordered region record, with genomicPieces
        feature_id (str): a transcript_id unique to this match
        name (str): the label IGV shows (the Name attribute)
        extra_attributes (dict): more attributes, which the website's IGV popup reads

    Returns:
        list: (chrom, 0-based start, GTF line) tuples
    """
    attributes = {"gene_id": protein["proteinId"], "transcript_id": feature_id, "Name": name,
                  "protein_id": protein["proteinId"], "gene_name": protein["geneName"],
                  "aa_start": record["aaStart"], "aa_end": record["aaEnd"], **extra_attributes}
    attributes_text = " ".join(f'{key} "{escape_gtf_attribute_value(value)}";' for key, value in attributes.items())
    lines = [(protein["chrom"], record["genomicStart"],
              f"{protein['chrom']}\tEnsembl116\ttranscript\t{record['genomicStart'] + 1}\t{record['genomicEnd']}\t.\t"
              f"{protein['strand']}\t.\t{attributes_text}")]
    for start, end in record["genomicPieces"]:
        lines.append((protein["chrom"], start,
                      f"{protein['chrom']}\tEnsembl116\texon\t{start + 1}\t{end}\t.\t{protein['strand']}\t.\t"
                      f"{attributes_text}"))
    return lines


def write_tabix_indexed_gtf(gtf_lines, output_path):
    """Sorts (chrom, start, line) tuples, writes them as a bgzipped GTF, and indexes it with tabix."""
    uncompressed_path = str(output_path).removesuffix(".gz")
    with open(uncompressed_path, "w") as f:
        for _, _, line in sorted(gtf_lines, key=lambda t: (t[0], t[1], t[2])):
            f.write(line + "\n")
    for command in (["bgzip", "-f", uncompressed_path], ["tabix", "-f", "-p", "gff", str(output_path)]):
        subprocess.run(command, check=True)


def fetch_text(url, headers, parse=str, num_attempts=5):
    """Returns parse(the text at a URL), requested with the given headers, retrying after errors, rate limits and
    answers that parse fails on; None if every attempt fails."""
    for attempt in range(num_attempts):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=60) as response:
                return parse(response.read().decode())
        except Exception as e:
            print(f"  {url}: {e}")
            time.sleep(2 ** attempt)
    return None


def fetch_json(url):
    """Returns the JSON at a URL, retrying after errors and rate limits; None if every attempt fails."""
    return fetch_text(url, {"Accept": "application/json"}, parse=lambda text: json.loads(text or "null"))


def compare_with_ensembl_rest_mapping(sampled_matches):
    """Compares each sampled match's genomic pieces with Ensembl's own mapping of its amino acid range.

    Args:
        sampled_matches (list): (protein dict, record) pairs

    Returns:
        list: dicts with proteinId, aaStart, aaEnd, ours, ensembl (both lists of 1-based "start-end" strings) and
            agree; ensembl is None when the request failed
    """
    results = []
    for protein, record in sampled_matches:
        response = fetch_json(f"{ENSEMBL_REST_URL}/map/translation/{protein['proteinId']}/"
                              f"{record['aaStart']}..{record['aaEnd']}?content-type=application/json")
        ours = [f"{start + 1}-{end}" for start, end in record["genomicPieces"]]
        ensembl = None if response is None else sorted(
            (f"{m['start']}-{m['end']}" for m in response["mappings"] if m.get("seq_region_name")),
            key=lambda s: int(s.split("-")[0]))
        results.append({"proteinId": protein["proteinId"], "aaStart": record["aaStart"], "aaEnd": record["aaEnd"],
                        "ours": ours, "ensembl": ensembl, "agree": ensembl == ours})
        time.sleep(0.1)
    return results


def compare_with_interpro_pfam_ranges(sampled_proteins, uniprot_ids, ensembl_features, protein_lengths):
    """Compares Ensembl's Pfam ranges with InterPro's for proteins whose UniProt Swiss-Prot entry has the same length.

    Args:
        sampled_proteins (list): protein dicts
        uniprot_ids (dict): transcript ID -> UniProt Swiss-Prot accession
        ensembl_features (dict): see parse_ensembl_protein_features
        protein_lengths (dict): protein ID -> length

    Returns:
        list: dicts with proteinId, uniprotId, accession, ensemblRange, interproRanges, startDiff, endDiff
            (InterPro minus Ensembl, for the InterPro range closest to Ensembl's)
    """
    results = []
    for protein in sampled_proteins:
        uniprot_id = uniprot_ids[protein["transcriptId"]]
        response = fetch_json(f"{INTERPRO_API_URL}/entry/pfam/protein/uniprot/{uniprot_id}/?page_size=200")
        if not response:
            continue
        interpro_ranges = collections.defaultdict(list)
        for entry in response["results"]:
            for entry_protein in entry["proteins"]:
                if entry_protein["protein_length"] != protein_lengths[protein["proteinId"]]:
                    continue
                for location in entry_protein["entry_protein_locations"]:
                    for fragment in location["fragments"]:
                        interpro_ranges[entry["metadata"]["accession"]].append((fragment["start"], fragment["end"]))
        if not interpro_ranges:
            continue
        for aa_start, aa_end, accession, _ in sorted(ensembl_features[protein["proteinId"]]["pfam"]):
            closest = min(interpro_ranges.get(accession, []),
                          key=lambda r: abs(r[0] - aa_start) + abs(r[1] - aa_end), default=None)
            results.append({
                "proteinId": protein["proteinId"], "uniprotId": uniprot_id, "accession": accession,
                "ensemblRange": f"{aa_start}-{aa_end}",
                "interproRanges": ", ".join(f"{s}-{e}" for s, e in sorted(interpro_ranges.get(accession, []))),
                "startDiff": None if closest is None else closest[0] - aa_start,
                "endDiff": None if closest is None else closest[1] - aa_end})
        time.sleep(0.2)
    return results


def build_html_table(header, rows):
    """Returns an HTML table with the header cells and rows of cells, escaping every cell."""
    return ("<table><tr>" + "".join(f"<th>{html.escape(str(h))}</th>" for h in header) + "</tr>"
            + "".join("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in row) + "</tr>" for row in rows)
            + "</table>")


def write_report(output_path, sections, title="Pfam and MobiDB-lite annotations for TRExplorer catalog loci"):
    """Writes a standalone HTML report from (section title, html) sections, with title as its title and heading."""
    body = "".join(f"<h2>{html.escape(section_title)}</h2>{content}" for section_title, content in sections)
    Path(output_path).write_text(f"""<!doctype html><html><head><meta charset="utf-8">
<title>{html.escape(title)}</title><style>
body {{ font-family: -apple-system, Helvetica, Arial, sans-serif; margin: 2em auto; max-width: 1100px; padding: 0 16px;
       color: #222; }}
table {{ border-collapse: collapse; margin: 0.5em 0 1.5em; font-size: 0.9em; }}
td, th {{ border: 1px solid #ccc; padding: 3px 8px; text-align: left; vertical-align: top; }}
th {{ background: #f0f0f0; }}
.ok {{ color: #1a7f37; }} .bad {{ color: #c62828; }}
</style></head><body><h1>{html.escape(title)}</h1>{body}</body></html>""")


def open_text(path):
    """Opens a plain or gzipped text file for reading."""
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def format_check(is_ok, text):
    """Returns the text in green if is_ok, else in red."""
    return f'<p class="{"ok" if is_ok else "bad"}">{html.escape(text)}</p>'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--catalog-tsv", default=str(Path.home() / "code/tandem-repeat-catalogs/results__2026-10-29/"
                        "1_to_1000bp_motifs/TRExplorer.repeat_catalog_v2.1.hg38.1_to_1000bp_motifs.EH.with_annotations"
                        ".tsv.gz"), help="TRExplorer v2.1 annotated catalog TSV")
    parser.add_argument("--gencode-gtf", default="../splicing_prediction/gencode.v50.annotation.gtf.gz",
                        help="GENCODE v50 comprehensive GTF")
    parser.add_argument("--download-dir", default="downloads", help="Where the Ensembl, Pfam and GENCODE files go")
    parser.add_argument("--output-dir", default=".", help="Where the outputs go")
    parser.add_argument("--num-matches-to-check-with-ensembl-rest", type=int, default=200,
                        help="How many random matches to compare with Ensembl's REST mapping (0 to skip)")
    parser.add_argument("--num-proteins-to-check-with-interpro", type=int, default=40,
                        help="How many random MANE Select proteins to compare with InterPro's Pfam ranges (0 to skip)")
    args = parser.parse_args()

    download_dir = Path(args.download_dir)
    output_dir = Path(args.output_dir)
    download_input_files(download_dir)

    print(f"Parsing {args.gencode_gtf}")
    with open_text(args.gencode_gtf) as f:
        proteins = parse_gencode_protein_coding_transcripts(f)
    proteins_by_gene_id = collections.defaultdict(list)
    proteins_by_gene_name = collections.defaultdict(list)
    for protein in proteins.values():
        proteins_by_gene_id[protein["geneId"]].append(protein)
        proteins_by_gene_name[protein["geneName"]].append(protein)
    print(f"Parsed {len(proteins):,} protein_coding transcripts with coding exons")

    with open_text(download_dir / GENCODE_PROTEIN_FASTA) as f:
        protein_lengths = parse_protein_lengths_from_gencode_fasta(f)
    with open_text(download_dir / "Pfam-A.hmm.dat.gz") as f:
        pfam_entries = parse_pfam_entries(f)
    print("Parsing Ensembl protein features")
    with open_text(download_dir / "protein_feature.txt.gz") as f1, open_text(download_dir / "analysis.txt.gz") as f2, \
            open_text(download_dir / "translation.txt.gz") as f3:
        ensembl_features, ensembl_protein_versions = parse_ensembl_protein_features(f1, f2, f3)
    print(f"Parsed Pfam or MobiDB-lite ranges of {len(ensembl_features):,} Ensembl proteins")

    ## Checks of the inputs
    report_sections = []
    missing_lengths = [p for p in proteins if p not in protein_lengths]
    complete_cds_length_mismatches = []
    num_complete = 0
    for protein in proteins.values():
        if protein["proteinId"] not in protein_lengths or {"cds_start_NF", "cds_end_NF"} & protein["tags"]:
            continue
        num_complete += 1
        cds_length = sum(end - start for start, end in protein["cdsPieces"])
        if cds_length != 3 * protein_lengths[protein["proteinId"]]:
            complete_cds_length_mismatches.append(
                (protein["proteinId"], cds_length, protein_lengths[protein["proteinId"]]))
    version_mismatches = [
        (p["proteinIdWithVersion"], ensembl_protein_versions.get(p["proteinId"]))
        for p in proteins.values()
        if ensembl_protein_versions.get(p["proteinId"]) != p["proteinIdWithVersion"].split(".")[1]]
    ranges_outside_protein = []
    for protein_id, features in ensembl_features.items():
        length = protein_lengths.get(protein_id)
        for aa_range in list(features["pfam"]) + list(features["mobidblite"]):
            if length is not None and not 1 <= aa_range[0] <= aa_range[1] <= length:
                ranges_outside_protein.append((protein_id, length) + aa_range)
    missing_pfam_accessions = sorted({accession for features in ensembl_features.values()
                                      for _, _, accession, _ in features["pfam"] if accession not in pfam_entries})
    report_sections.append(("Input checks", "".join([
        format_check(not missing_lengths, f"{len(missing_lengths):,} of {len(proteins):,} GENCODE v50 protein_coding "
                                          f"proteins are missing from the GENCODE protein FASTA"),
        format_check(not complete_cds_length_mismatches,
                     f"{len(complete_cds_length_mismatches):,} of {num_complete:,} complete coding sequences "
                     f"(no cds_start_NF or cds_end_NF tag) have a length other than 3 times their protein's length"),
        build_html_table(["Protein", "Coding sequence length", "Protein length"], complete_cds_length_mismatches[:20]),
        format_check(not version_mismatches, f"{len(version_mismatches):,} GENCODE v50 proteins have a different "
                                             f"version, or none, in Ensembl 116"),
        build_html_table(["GENCODE protein", "Ensembl version"], version_mismatches[:20]),
        format_check(not ranges_outside_protein, f"{len(ranges_outside_protein):,} Pfam or MobiDB-lite ranges don't "
                                                 f"fit inside their protein"),
        build_html_table(["Protein", "Length", "Start", "End", "Pfam accession", "Pfam short name"],
                         ranges_outside_protein[:20]),
        format_check(not missing_pfam_accessions, f"{len(missing_pfam_accessions):,} Pfam accessions in Ensembl 116 "
                                                  f"are not in Pfam 39.0: {', '.join(missing_pfam_accessions)}"),
    ])))

    ## Choose a protein for each locus in coding exons, and compute its columns
    print(f"Reading {args.catalog_tsv}")
    catalog = pd.read_table(args.catalog_tsv, dtype=str, keep_default_na=False, usecols=[
        "LocusId", "ReferenceRegion", "ManeGeneRegion", "ManeGeneId", "ManeGeneName", "GencodeGeneRegion",
        "GencodeGeneId", "GencodeGeneName"])
    num_catalog_loci = len(catalog)
    catalog = catalog[(catalog.ManeGeneRegion == "CDS") | (catalog.GencodeGeneRegion == "CDS")]
    print(f"{len(catalog):,} of {num_catalog_loci:,} catalog loci are in coding exons")

    counters = collections.Counter()
    output_rows = []
    chosen_proteins = {}
    match_records_by_protein = {}

    def get_match_records(protein):
        if protein["proteinId"] not in match_records_by_protein:
            features = ensembl_features.get(protein["proteinId"], {})
            match_records_by_protein[protein["proteinId"]] = (
                build_pfam_match_records(protein, features, pfam_entries),
                build_disordered_region_records(protein, features))
        return match_records_by_protein[protein["proteinId"]]

    spot_check_rows = []
    proteins_with_a_length_mismatch = {protein_id for protein_id, _, _ in complete_cds_length_mismatches}
    loci_whose_protein_has_a_length_mismatch = []
    for locus in catalog.to_dict("records"):
        chrom, locus_start, locus_end = parse_reference_region(locus["ReferenceRegion"])
        gene_id, gene_name = find_locus_gene(locus)
        gene_proteins = proteins_by_gene_id.get(gene_id)
        if not gene_proteins:
            gene_proteins = proteins_by_gene_name.get(gene_name, [])
            if gene_proteins:
                counters["gene ID has no protein_coding transcript in GENCODE v50, so matched by name"] += 1
        candidates = [p for p in gene_proteins if p["chrom"] == chrom and p["proteinId"] in protein_lengths
                      and do_intervals_overlap(p["cdsPieces"], locus_start, locus_end)]
        protein, rule = choose_protein(candidates, protein_lengths)
        if protein is None:
            counters["no protein_coding transcript of the gene has a coding base in the locus"] += 1
            continue
        counters[f"protein chosen by rule: {rule}"] += 1
        chosen_proteins[protein["proteinId"]] = protein
        pfam_records, disordered_region_records = get_match_records(protein)
        row = build_locus_column_values(
            locus["LocusId"], protein, rule, pfam_records, disordered_region_records, locus_start, locus_end)
        output_rows.append(row)
        if protein["proteinId"] in proteins_with_a_length_mismatch:
            loci_whose_protein_has_a_length_mismatch.append((locus["LocusId"], protein["geneName"], protein["proteinId"],
                                                             row["PfamDomains"], row["MobiDBLiteDisorderedRegions"]))
        for column in OUTPUT_COLUMNS[1:]:
            counters[f"loci with a {column} value"] += bool(row[column])
        for record in json.loads(row["PfamDomainDetails"] or "[]"):
            counters[f"loci-and-Pfam-match pairs of type: {record['type'] or 'not in Pfam 39.0'}"] += 1
        if protein["geneName"] in SPOT_CHECK_GENES:
            spot_check_rows.append((protein["geneName"], locus["LocusId"], row["PfamAndMobiDBLiteProteinId"],
                                    row["PfamDomains"], row["MobiDBLiteDisorderedRegions"]))

    output_path = output_dir / "TRExplorer_v2.1_Pfam_and_MobiDBLite_columns.tsv.gz"
    write_locus_columns_tsv(output_rows, output_path)
    print(f"Wrote {len(output_rows):,} rows to {output_path}")

    report_sections.append(("Counts", build_html_table(
        ["Count", "What"], [(f"{num_catalog_loci:,}", "catalog loci"), (f"{len(catalog):,}", "loci in coding exons")]
        + [(f"{n:,}", what) for what, n in sorted(counters.items())])))
    report_sections.append(("Loci whose protein's coding sequence length isn't 3 times its protein length", "<p>Their "
        "amino acid ranges may be placed 1 or 2 bases off on the genome after the point where the coding sequence and "
        "the protein disagree (e.g. an indel in the reference genome).</p>" + build_html_table(
        ["LocusId", "Gene", "Protein", "Pfam", "Disordered regions"], loci_whose_protein_has_a_length_mismatch)))
    report_sections.append(("Spot checks of known disease genes", build_html_table(
        ["Gene", "LocusId", "Protein", "Pfam", "Disordered regions"], sorted(spot_check_rows))))

    ## IGV tracks: every MANE Select protein, plus the proteins chosen for loci
    track_proteins = sorted(
        {**{p["proteinId"]: p for p in proteins.values() if "MANE_Select" in p["tags"]}, **chosen_proteins}.values(),
        key=lambda p: p["proteinId"])
    pfam_gtf_lines = []
    disordered_gtf_lines = []
    for protein in track_proteins:
        pfam_records, disordered_region_records = get_match_records(protein)
        for record in pfam_records:
            if not record["genomicPieces"]:
                continue
            pfam_gtf_lines += build_gtf_lines_for_match(
                protein, record, f"{protein['proteinId']}_{record['accession']}_{record['aaStart']}_{record['aaEnd']}",
                f"{record['shortName']} [{record['type']}]" if record["type"] else record["shortName"],
                {"pfam_accession": record["accession"], "pfam_short_name": record["shortName"],
                 "pfam_description": record["description"], "pfam_type": record["type"]})
        for record in disordered_region_records:
            if not record["genomicPieces"]:
                continue
            disordered_gtf_lines += build_gtf_lines_for_match(
                protein, record, f"{protein['proteinId']}_disordered_{record['aaStart']}_{record['aaEnd']}",
                "Disordered", {})
    write_tabix_indexed_gtf(pfam_gtf_lines, output_dir / "Pfam_domains.Ensembl116.hg38.gtf.gz")
    write_tabix_indexed_gtf(disordered_gtf_lines, output_dir / "MobiDBLite_disordered_regions.Ensembl116.hg38.gtf.gz")
    report_sections.append(("IGV tracks", build_html_table(["Count", "What"], [
        (f"{len(track_proteins):,}", "proteins (every MANE Select protein, plus those chosen for loci)"),
        (f"{sum(t[2].split(chr(9))[2] == 'transcript' for t in pfam_gtf_lines):,}", "Pfam features"),
        (f"{sum(t[2].split(chr(9))[2] == 'transcript' for t in disordered_gtf_lines):,}", "disordered region features"),
    ])))

    ## Compare with Ensembl's and InterPro's own data
    rng = random.Random(1)
    if args.num_matches_to_check_with_ensembl_rest:
        all_matches = [(protein, record) for protein in sorted(chosen_proteins.values(), key=lambda p: p["proteinId"])
                       for records in get_match_records(protein) for record in records if record["genomicPieces"]]
        print(f"Comparing {args.num_matches_to_check_with_ensembl_rest} matches with Ensembl's REST mapping")
        results = compare_with_ensembl_rest_mapping(
            rng.sample(all_matches, min(args.num_matches_to_check_with_ensembl_rest, len(all_matches))))
        rest_info = fetch_json(f"{ENSEMBL_REST_URL}/info/data/?content-type=application/json") or {}
        num_answered = sum(r["ensembl"] is not None for r in results)
        num_agreed = sum(r["agree"] for r in results)
        report_sections.append(("Amino acid to genome conversion compared with Ensembl's REST API", format_check(
            num_agreed == num_answered,
            f"{num_agreed} of {num_answered} sampled matches agree (REST API releases: {rest_info.get('releases')}; "
            f"{len(results) - num_answered} requests failed)") + build_html_table(
            ["Protein", "aa start", "aa end", "Ours", "Ensembl REST"],
            [(r["proteinId"], r["aaStart"], r["aaEnd"], ", ".join(r["ours"]), ", ".join(r["ensembl"] or []))
             for r in results if not r["agree"]])))

    if args.num_proteins_to_check_with_interpro:
        with open_text(download_dir / GENCODE_SWISSPROT_METADATA) as f:
            uniprot_ids = {strip_version(fields[0]): fields[1] for fields in (line.split("\t") for line in f)}
        eligible = sorted((p for p in proteins.values() if "MANE_Select" in p["tags"] and p["transcriptId"] in
                           uniprot_ids and ensembl_features.get(p["proteinId"], {}).get("pfam")),
                          key=lambda p: p["proteinId"])
        print(f"Comparing the Pfam ranges of {args.num_proteins_to_check_with_interpro} proteins with InterPro's")
        results = compare_with_interpro_pfam_ranges(
            rng.sample(eligible, min(args.num_proteins_to_check_with_interpro, len(eligible))), uniprot_ids,
            ensembl_features, protein_lengths)
        differences = collections.Counter(
            "not in InterPro" if r["startDiff"] is None else f"start {r['startDiff']:+d}, end {r['endDiff']:+d}"
            for r in results)
        report_sections.append(("Ensembl's Pfam ranges compared with InterPro's", "<p>Random MANE Select proteins "
            "whose UniProt Swiss-Prot entry has the same length. Differences are InterPro minus Ensembl, for the "
            "InterPro range of the same accession closest to Ensembl's.</p>" + build_html_table(
                ["Matches", "Difference"], [(n, what) for what, n in differences.most_common()]) + build_html_table(
                ["Protein", "UniProt", "Accession", "Ensembl", "InterPro"],
                [(r["proteinId"], r["uniprotId"], r["accession"], r["ensemblRange"], r["interproRanges"])
                 for r in results if r["startDiff"] != 0 or r["endDiff"] != 0])))

    report_path = output_dir / "Pfam_and_MobiDBLite_annotations_report.html"
    write_report(report_path, report_sections)
    print(f"Wrote {report_path}")


if __name__ == "__main__":
    main()
