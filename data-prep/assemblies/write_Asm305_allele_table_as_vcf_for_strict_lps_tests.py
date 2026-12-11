import gzip
import tempfile
import unittest
from pathlib import Path

import pysam

from write_Asm305_allele_table_as_vcf_for_strict_lps import convert_allele_table_row_to_vcf_record, \
    write_allele_table_as_vcf

# Entries: 2 called haplotypes (row ids 1,0), a no-call, 1 called haplotype (HEMI, row id 2)
EXAMPLE_ROW_FIELDS = [
    "1", "10", "16", "1-10-16-CA", "1:10-16", "", "1-10-16-CA",
    "000|EUR|XX|2,3|2,3|1,0||;001|AFR|XY|.|.|.||;002|EAS|XY|0|0|2||",
    "CACACA|CA,CA,CA|1|0;CACA|CA,CA|1|1;||1|0",
]


class ConvertAlleleTableRowToVcfRecordTests(unittest.TestCase):
    def test_reference_alt_alleles_genotypes_and_info(self):
        fields = convert_allele_table_row_to_vcf_record(EXAMPLE_ROW_FIELDS, "G").rstrip("\n").split("\t")
        self.assertEqual(fields[:9], ["chr1", "10", "1-10-16-CA", "GCACA", "GCACACA,G", ".", ".",
                                      "TRID=1-10-16-CA;END=16;MOTIFS=CA", "GT"])
        # Row id 0 (CACACA) is ALT 1, row id 1 is the reference, row id 2 (no bases) is ALT 2
        self.assertEqual(fields[9:], ["0/1", ".", "2"])

    def test_reference_allele_that_no_haplotype_carries_is_still_ref_and_uncarried_alleles_are_not_alts(self):
        fields = list(EXAMPLE_ROW_FIELDS)
        fields[7] = "000|EUR|XX|3,3|3,3|0,0||;001|AFR|XY|.|.|.||;002|EAS|XY|.|.|.||"
        fields[8] = "CACACA|CA,CA,CA|2|0;CACA|CA,CA|0|1"
        record = convert_allele_table_row_to_vcf_record(fields, "G").rstrip("\n").split("\t")
        self.assertEqual(record[3:5], ["GCACA", "GCACACA"])
        self.assertEqual(record[9:], ["1/1", ".", "."])

    def test_only_the_reference_allele_gives_alt_dot(self):
        fields = list(EXAMPLE_ROW_FIELDS)
        fields[7] = "000|EUR|XX|2,2|2,2|0,0||;001|AFR|XY|.|.|.||;002|EAS|XY|2|2|0||"
        fields[8] = "CACA|CA,CA|3|1"
        record = convert_allele_table_row_to_vcf_record(fields, "G").rstrip("\n").split("\t")
        self.assertEqual(record[4], ".")
        self.assertEqual(record[9:], ["0/0", ".", "0"])

    def test_missing_reference_allele_record_is_an_error(self):
        fields = list(EXAMPLE_ROW_FIELDS)
        fields[8] = "CACACA|CA,CA,CA|1|0;CACA|CA,CA|1|0;||1|0"
        with self.assertRaises(ValueError):
            convert_allele_table_row_to_vcf_record(fields, "G")


class WriteAlleleTableAsVcfTests(unittest.TestCase):
    def test_writes_a_vcf_that_pysam_reads(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_dir = Path(temp_dir)
            fasta_path = temp_dir / "ref.fa"
            fasta_path.write_text(">chr1\nAAAAAAAAAGCACAAAAAAAAA\n")
            pysam.faidx(str(fasta_path))
            allele_table_path = temp_dir / "table.tsv.gz"
            with gzip.open(allele_table_path, "wt") as f:
                f.write("##Asm305_sample_ids_in_code_order=S1,S2,S3\n")
                f.write("##allele_record_fields=sequence|composition|count|is_ref|skip_reason\n")
                f.write("#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\t"
                        "unique_alleles\n")
                f.write("\t".join(EXAMPLE_ROW_FIELDS) + "\n")
            output_vcf_path = temp_dir / "out.vcf.gz"
            write_allele_table_as_vcf(allele_table_path, fasta_path, output_vcf_path)
            with pysam.VariantFile(str(output_vcf_path)) as vcf:
                self.assertEqual(list(vcf.header.samples), ["S1", "S2", "S3"])
                records = list(vcf)
            self.assertEqual(len(records), 1)
            # The padding base is the reference base at 0-based position 9
            self.assertEqual(records[0].ref, "GCACA")
            self.assertEqual(records[0].samples["S1"]["GT"], (0, 1))
            self.assertEqual(records[0].info["MOTIFS"], ("CA",))

    def test_wrong_number_of_entries_is_an_error(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_dir = Path(temp_dir)
            fasta_path = temp_dir / "ref.fa"
            fasta_path.write_text(">chr1\nAAAAAAAAAGCACAAAAAAAAA\n")
            pysam.faidx(str(fasta_path))
            allele_table_path = temp_dir / "table.tsv.gz"
            with gzip.open(allele_table_path, "wt") as f:
                f.write("##Asm305_sample_ids_in_code_order=S1,S2\n")
                f.write("#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\t"
                        "unique_alleles\n")
                f.write("\t".join(EXAMPLE_ROW_FIELDS) + "\n")
            with self.assertRaises(ValueError):
                write_allele_table_as_vcf(allele_table_path, fasta_path, temp_dir / "out.vcf.gz")


if __name__ == "__main__":
    unittest.main()
