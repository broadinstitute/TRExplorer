import json
import unittest

from build_pfam_and_mobidblite_annotations_for_catalog_loci import (
    OUTPUT_COLUMNS, write_locus_columns_tsv, build_locus_column_values, build_disordered_region_records, build_pfam_match_records, choose_protein,
    convert_amino_acid_range_to_genomic_pieces, find_locus_gene,
    merge_overlapping_amino_acid_ranges, parse_ensembl_protein_features, parse_gencode_protein_coding_transcripts,
    parse_pfam_entries, parse_protein_lengths_from_gencode_fasta, strip_version)


def make_gtf_cds_line(chrom, start_1based, end_1based, strand, frame, protein_id, tags=(), transcript_type="protein_coding"):
    tags_text = "".join(f' tag "{tag}";' for tag in tags)
    return (f"{chrom}\tHAVANA\tCDS\t{start_1based}\t{end_1based}\t.\t{strand}\t{frame}\tgene_id \"ENSG1.1\"; "
            f"transcript_id \"{protein_id.replace('ENSP', 'ENST')}\"; gene_name \"G1\"; "
            f"transcript_type \"{transcript_type}\"; exon_number 1; protein_id \"{protein_id}\";{tags_text}\n")


def make_protein(cds_pieces, strand="+", protein_id="ENSP1", tags=()):
    return {"proteinId": protein_id, "transcriptId": protein_id.replace("ENSP", "ENST"), "geneId": "ENSG1",
            "geneName": "G1", "chrom": "chr1", "strand": strand, "tags": set(tags), "cdsPieces": cds_pieces,
            "firstFrame": 0}


class ConvertAminoAcidRangeTests(unittest.TestCase):

    def test_plus_strand_single_exon(self):
        # aa 1 = bases 100-103, aa 2-3 = bases 103-109
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 130)], "+", 0, 1, 1), [(100, 103)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 130)], "+", 0, 2, 3), [(103, 109)])

    def test_minus_strand_single_exon(self):
        # on the minus strand, aa 1 is the last 3 bases of the interval
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 130)], "-", 0, 1, 1), [(127, 130)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 130)], "-", 0, 2, 3), [(121, 127)])

    def test_codon_split_across_exons_plus_strand(self):
        # exon 1 has 4 coding bases, so codon 2 is 1 base in exon 1 and 2 bases in exon 2
        pieces = [(100, 104), (200, 208)]
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "+", 0, 2, 2), [(103, 104), (200, 202)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "+", 0, 1, 4), [(100, 104), (200, 208)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "+", 0, 3, 3), [(202, 205)])

    def test_codon_split_across_exons_minus_strand(self):
        # transcript order on the minus strand: the higher exon first
        pieces = [(200, 204), (100, 108)]
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "-", 0, 1, 1), [(201, 204)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "-", 0, 2, 2), [(106, 108), (200, 201)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces(pieces, "-", 0, 3, 3), [(103, 106)])

    def test_incomplete_first_codon(self):
        # GTF frame 1: the first coding base finishes a codon whose first 2 bases are missing, so aa 1 (an X in
        # Ensembl's protein) is only base 100, and aa 2 starts at base 101
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 131)], "+", 1, 1, 1), [(100, 101)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 131)], "+", 1, 2, 2), [(101, 104)])
        # GTF frame 2: the first 2 bases finish a codon whose first base is missing
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 131)], "+", 2, 1, 1), [(100, 102)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 131)], "-", 2, 2, 2), [(126, 129)])

    def test_range_past_the_end_of_an_incomplete_coding_sequence(self):
        # 10 coding bases: aa 4 has only 1 base
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 110)], "+", 0, 3, 5), [(106, 110)])
        self.assertEqual(convert_amino_acid_range_to_genomic_pieces([(100, 110)], "+", 0, 5, 6), [])


class ParseInputsTests(unittest.TestCase):

    def test_strip_version(self):
        self.assertEqual(strip_version("ENSP00000347184.5"), "ENSP00000347184")

    def test_parse_gencode_protein_coding_transcripts(self):
        lines = [
            "##description: test\n",
            make_gtf_cds_line("chr1", 201, 204, "-", 0, "ENSP1.2", tags=["MANE_Select"]),
            make_gtf_cds_line("chr1", 101, 108, "-", 2, "ENSP1.2", tags=["MANE_Select"]),
            make_gtf_cds_line("chr1", 101, 108, "+", 0, "ENSP2.1", transcript_type="nonsense_mediated_decay"),
        ]
        proteins = parse_gencode_protein_coding_transcripts(lines)
        self.assertEqual(list(proteins), ["ENSP1"])
        self.assertEqual(proteins["ENSP1"]["cdsPieces"], [(200, 204), (100, 108)])
        self.assertEqual(proteins["ENSP1"]["firstFrame"], 0)
        self.assertEqual(proteins["ENSP1"]["tags"], {"MANE_Select"})
        self.assertEqual(proteins["ENSP1"]["geneId"], "ENSG1")

    def test_parse_ensembl_protein_features(self):
        analysis = ["10282\t2025-10-10\tpfam\n", "10289\t2025-10-10\tmobidblite\n", "1\t2025\tother\n"]
        translation = ["7\t70\t1\t1\t1\t1\tENSP1\t3\n"]
        features = [
            "1\t7\t10\t20\t1\t11\tPF00001\t10282\t1\t1\t\\N\t\\N\tx\t\\N\t\\N\n",
            "2\t7\t10\t20\t1\t11\tPF00001\t10282\t1\t1\t\\N\t\\N\tx\t\\N\t\\N\n",
            "3\t7\t5\t8\t0\t0\tmobidb-lite\t10289\t\\N\t\\N\t\\N\t\\N\tdisorder_prediction\t\\N\t\\N\n",
            "4\t7\t1\t9\t0\t0\tsomething\t1\t\\N\t\\N\t\\N\t\\N\tx\t\\N\t\\N\n",
        ]
        parsed, versions = parse_ensembl_protein_features(features, analysis, translation)
        self.assertEqual(parsed, {"ENSP1": {"pfam": {(10, 20, "PF00001", "x")}, "mobidblite": {(5, 8)}}})
        self.assertEqual(versions, {"ENSP1": "3"})

    def test_parse_pfam_entries(self):
        lines = ["# STOCKHOLM 1.0\n", "#=GF ID   Htt_N-HEAT_1\n", "#=GF AC   PF20926.2\n",
                 "#=GF DE   Huntingtin, N-terminal HEAT 1\n", "#=GF TP   Repeat\n", "//\n"]
        self.assertEqual(parse_pfam_entries(lines), {"PF20926": {
            "shortName": "Htt_N-HEAT_1", "description": "Huntingtin, N-terminal HEAT 1", "type": "Repeat"}})

    def test_parse_protein_lengths(self):
        lines = [">ENSP00000493376.2|ENST00000641515.2|ENSG00000186092.7|OTTHUMG|OTTHUMT|OR4F5-201|OR4F5|326\n",
                 "MKKV\n"]
        self.assertEqual(parse_protein_lengths_from_gencode_fasta(lines), {"ENSP00000493376": 326})


class ChooseProteinTests(unittest.TestCase):

    def test_order_of_rules(self):
        lengths = {"ENSP1": 100, "ENSP2": 50, "ENSP3": 60, "ENSP4": 70}
        longest = make_protein([], protein_id="ENSP1")
        canonical = make_protein([], protein_id="ENSP2", tags=["Ensembl_canonical"])
        plus_clinical = make_protein([], protein_id="ENSP3", tags=["MANE_Plus_Clinical"])
        select = make_protein([], protein_id="ENSP4", tags=["MANE_Select", "Ensembl_canonical"])
        self.assertEqual(choose_protein([longest, canonical, plus_clinical, select], lengths), (select, "MANE Select"))
        self.assertEqual(choose_protein([longest, canonical, plus_clinical], lengths),
                         (plus_clinical, "MANE Plus Clinical"))
        self.assertEqual(choose_protein([longest, canonical], lengths), (canonical, "Ensembl canonical"))
        self.assertEqual(choose_protein([longest], lengths), (longest, "longest isoform"))
        self.assertEqual(choose_protein([], lengths), (None, None))

    def test_ties_go_to_the_lowest_protein_id(self):
        lengths = {"ENSP9": 100, "ENSP5": 100, "ENSP7": 99}
        proteins = [make_protein([], protein_id=p) for p in ("ENSP9", "ENSP5", "ENSP7")]
        self.assertEqual(choose_protein(proteins, lengths)[0]["proteinId"], "ENSP5")

    def test_find_locus_gene(self):
        locus = {"ManeGeneRegion": "intron", "ManeGeneId": "ENSG1", "ManeGeneName": "A",
                 "GencodeGeneRegion": "CDS", "GencodeGeneId": "ENSG2", "GencodeGeneName": "B"}
        self.assertEqual(find_locus_gene(locus), ("ENSG2", "B"))
        self.assertEqual(find_locus_gene({**locus, "ManeGeneRegion": "CDS"}), ("ENSG1", "A"))
        self.assertEqual(find_locus_gene({**locus, "GencodeGeneRegion": "5' UTR"}), (None, None))


class LocusColumnValuesTests(unittest.TestCase):

    def test_merge_overlapping_amino_acid_ranges(self):
        self.assertEqual(merge_overlapping_amino_acid_ranges([(18, 37), (14, 85), (38, 78)]), [(14, 85)])
        self.assertEqual(merge_overlapping_amino_acid_ranges([(1, 10), (11, 20), (15, 30)]), [(1, 10), (11, 30)])

    def test_build_locus_column_values(self):
        # 2 exons on the minus strand: aa 1-4 in exon 1 (bases 200-212), aa 5-10 in exon 2 (bases 100-118)
        protein = make_protein([(200, 212), (100, 118)], strand="-", protein_id="ENSP1")
        pfam_entries = {"PF1": {"shortName": "Dom", "description": "A domain", "type": "Domain"}}
        features = {"pfam": {(5, 6, "PF1", "Dom"), (1, 2, "PF2", "Old_name")}, "mobidblite": {(2, 6), (3, 4)}}
        pfam_records = build_pfam_match_records(protein, features, pfam_entries)
        disordered_records = build_disordered_region_records(protein, features)

        # locus in exon 2, inside aa 5 (bases 115-118)
        row = build_locus_column_values("1-110-118-CAG", protein, "MANE Select", pfam_records, disordered_records, 110, 118)
        self.assertEqual(row["PfamDomains"], "PF1 Dom [Domain] (aa 5-6)")
        self.assertEqual(row["MobiDBLiteDisorderedRegions"], "aa 2-6")
        self.assertEqual(row["PfamAndMobiDBLiteProteinId"], "ENSP1 (MANE Select)")
        self.assertEqual(json.loads(row["PfamDomainDetails"]), [{
            "accession": "PF1", "shortName": "Dom", "description": "A domain", "type": "Domain", "aaStart": 5,
            "aaEnd": 6, "chrom": "chr1", "genomicStart": 112, "genomicEnd": 118}])
        # aa 2-6: aa 2-4 are bases 200-209 in exon 1, aa 5-6 are bases 112-118 in exon 2
        self.assertEqual(json.loads(row["MobiDBLiteDisorderedRegionDetails"]), [{
            "aaStart": 2, "aaEnd": 6, "chrom": "chr1", "genomicStart": 112, "genomicEnd": 209}])

        # locus in exon 1 at aa 1 (bases 209-212): the PF2 match, which isn't in Pfam 39.0, so it has Ensembl's short
        # name and no type
        row = build_locus_column_values("1-209-212-CAG", protein, "MANE Select", pfam_records, disordered_records, 209, 212)
        self.assertEqual(row["PfamDomains"], "PF2 Old_name (aa 1-2)")
        self.assertEqual(row["MobiDBLiteDisorderedRegions"], "")
        self.assertEqual(row["MobiDBLiteDisorderedRegionDetails"], "")

        # locus in the intron between the 2 exons, inside the disordered region's span but not in its coding bases
        row = build_locus_column_values("1-150-160-CAG", protein, "MANE Select", pfam_records, disordered_records, 150, 160)
        self.assertEqual((row["PfamDomains"], row["MobiDBLiteDisorderedRegions"]), ("", ""))
        self.assertEqual(row["PfamAndMobiDBLiteProteinId"], "ENSP1 (MANE Select)")


class WriteLocusColumnsTsvTests(unittest.TestCase):

    def test_json_values_are_written_without_csv_quoting(self):
        import gzip
        import tempfile
        protein = make_protein([(100, 130)], protein_id="ENSP1")
        features = {"pfam": set(), "mobidblite": {(1, 3)}}
        row = build_locus_column_values("1-100-103-CAG", protein, "MANE Select", [],
                                        build_disordered_region_records(protein, features), 100, 103)
        with tempfile.TemporaryDirectory() as temp_dir:
            path = f"{temp_dir}/columns.tsv.gz"
            write_locus_columns_tsv([row], path)
            with gzip.open(path, "rt") as f:
                lines = f.read().splitlines()
        self.assertEqual(lines[0].split("\t"), OUTPUT_COLUMNS)
        values = dict(zip(OUTPUT_COLUMNS, lines[1].split("\t")))
        self.assertEqual(json.loads(values["MobiDBLiteDisorderedRegionDetails"]), [
            {"aaStart": 1, "aaEnd": 3, "chrom": "chr1", "genomicStart": 100, "genomicEnd": 109}])
        self.assertEqual(values["PfamDomainDetails"], "")

    def test_a_value_with_a_tab_is_rejected(self):
        import tempfile
        row = {column: "" for column in OUTPUT_COLUMNS}
        row.update({"LocusId": "1-100-103-CAG", "PfamDomains": "a\tb"})
        with tempfile.TemporaryDirectory() as temp_dir, self.assertRaises(ValueError):
            write_locus_columns_tsv([row], f"{temp_dir}/columns.tsv.gz")


if __name__ == "__main__":
    unittest.main()
