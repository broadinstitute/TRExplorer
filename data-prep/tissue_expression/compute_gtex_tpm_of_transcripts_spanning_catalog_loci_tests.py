import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pysam

from compute_gtex_tpm_of_transcripts_spanning_catalog_loci import choose_gene_for_pext, \
    compute_tissue_medians_in_tpm, format_hundredths

SCRIPT_DIR = Path(__file__).parent

# Liver has 3 samples, Whole Blood 2 and Bladder (which feeds no column) 2
SAMPLE_TISSUES = [("L1", "Liver"), ("L2", "Liver"), ("L3", "Liver"), ("B1", "Whole Blood"), ("B2", "Whole Blood"),
                  ("X1", "Bladder"), ("X2", "Bladder")]

# transcript id, gene id, gene name, strand, exons as 1-based GTF (start, end), per-sample TPM in SAMPLE_TISSUES order
TRANSCRIPTS = [
    # T1a and T1b: on their own, each has a liver median of 0, but their per-sample sum has a liver median of 0.5
    ("T1a.1", "G1.1", "GENE1", "+", [(1001, 1100), (2001, 2100)], [0.5, 0, 0, 0.2, 0.2, 100, 100]),
    ("T1b.1", "G1.1", "GENE1", "+", [(1001, 1100)], [0, 0.5, 0, 0, 0, 0, 0]),
    ("T2.1", "G2.1", "GENE2", "-", [(5001, 5100)], [10, 10, 10, 1, 1, 0, 0]),
    # A large gene, and a small gene inside its intron
    ("T3.1", "G3.1", "GENE3", "+", [(10001, 10100), (29901, 30000)], [0, 0, 0, 0, 0, 0, 0]),
    ("T4.1", "G4.1", "GENE4", "+", [(15001, 15100)], [2, 2, 2, 0, 0, 0, 0]),
]

LOCI = {
    "exon": (1050, 1060),                              # in both GENE1 transcripts
    "intron": (1500, 1510),                            # in T1a's intron, after T1b's end
    "upstream_of_plus_strand_start": (500, 510),       # within 1,000 bp before GENE1's start
    "upstream_of_minus_strand_start": (6050, 6060),    # within 1,000 bp after GENE2's end (its start)
    "just_outside_the_window": (6100, 6110),
    "exon_of_gene_in_a_larger_genes_intron": (15050, 15060),
    "in_no_transcript": (50000, 50010),
}


def write_test_inputs(d):
    """Writes the made-up GTF, TPM file, sample attributes, step 1 medians and catalog BED into directory d."""
    gtf_lines = []
    for transcript_id, gene_id, gene_name, strand, exons, _ in TRANSCRIPTS:
        attributes = (f'gene_id "{gene_id}"; transcript_id "{transcript_id}"; gene_name "{gene_name}"; '
                      f'transcript_type "protein_coding";')
        gtf_lines.append(f"chr1\tHAVANA\ttranscript\t{exons[0][0]}\t{exons[-1][1]}\t.\t{strand}\t.\t{attributes}")
        gtf_lines += [f"chr1\tHAVANA\texon\t{s}\t{e}\t.\t{strand}\t.\t{attributes}" for s, e in exons]
    with gzip.open(d / "test.gtf.gz", "wt") as f:
        f.write("\n".join(gtf_lines) + "\n")

    with gzip.open(d / "tpm.txt.gz", "wt") as f:
        f.write("\t".join(["transcript_id", "gene_id"] + [s for s, _ in SAMPLE_TISSUES]) + "\n")
        for transcript_id, gene_id, _, _, _, values in TRANSCRIPTS:
            f.write("\t".join([transcript_id, gene_id] + [str(v) for v in values]) + "\n")
    (d / "attributes.txt").write_text("SAMPID\tSMTSD\n" + "".join(f"{s}\t{t}\n" for s, t in SAMPLE_TISSUES))

    # Step 1's lower medians, in its column order (Bladder, Liver, WholeBlood)
    with gzip.open(d / "medians.tsv.gz", "wt") as f:
        f.write("transcript_id\tgene_id\tBladder\tLiver\tWholeBlood\n")
        for transcript_id, gene_id, _, _, _, v in TRANSCRIPTS:
            f.write(f"{transcript_id}\t{gene_id}\t{min(v[5:7])}\t{sorted(v[0:3])[1]}\t{min(v[3:5])}\n")

    with gzip.open(d / "catalog.bed.gz", "wt") as f:
        for start, end in sorted(LOCI.values()):
            f.write(f"chr1\t{start}\t{end}\tCAG\t.\n")


def locus_id(name):
    start, end = LOCI[name]
    return f"1-{start}-{end}-CAG"


class HelperTests(unittest.TestCase):

    def test_format_hundredths(self):
        self.assertEqual([format_hundredths(v) for v in [0, 5, 30, 1230, 1234, 100]], ["0", "0.05", "0.3", "12.3", "12.34", "1"])

    def test_compute_tissue_medians_in_tpm(self):
        medians = compute_tissue_medians_in_tpm(np.array([[50, 50, 0, 10, 30]]), [slice(0, 3), slice(3, 5)])
        np.testing.assert_array_equal(medians, [[0.5, 0.2]])

    def test_choose_gene_for_pext(self):
        self.assertEqual(choose_gene_for_pext({"G2": np.array([1.0]), "G1": np.array([1.0])}), "G1")
        self.assertEqual(choose_gene_for_pext({"G1": np.array([1.0]), "G2": np.array([3.0])}), "G2")


class EndToEndTests(unittest.TestCase):

    def test_small_made_up_genome(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            write_test_inputs(d)

            def run_script():
                return subprocess.run(
                    [sys.executable, str(SCRIPT_DIR / "compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py"),
                     "--transcript-tpm-tsv", str(d / "tpm.txt.gz"), "--sample-attributes-tsv", str(d / "attributes.txt"),
                     "--median-transcript-tpm-tsv", str(d / "medians.tsv.gz"), "--gencode-gtf", str(d / "test.gtf.gz"),
                     "--catalog-bed", str(d / "catalog.bed.gz"), "--min-samples-per-tissue", "2",
                     "--work-dir", str(d / "work"), "--output-dir", str(d)],
                    capture_output=True, text=True, cwd=SCRIPT_DIR)

            result = run_script()
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

            with gzip.open(d / "GTExV10_tissue_expression_columns_for_each_catalog_locus.tsv.gz", "rt") as f:
                header = f.readline().rstrip("\n").split("\t")
                columns = {line.split("\t")[0]: dict(zip(header, line.rstrip("\n").split("\t"))) for line in f}
            self.assertEqual(len(header), 1 + 2 + 19)
            self.assertEqual(set(columns), {locus_id(n) for n in LOCI} - {
                locus_id("just_outside_the_window"), locus_id("in_no_transcript")})

            exon = columns[locus_id("exon")]
            # The liver median of the per-sample sums is 0.5, though each transcript's own liver median is 0
            self.assertEqual(exon["GTExV10_Liver_TranscriptsSpanningLocusTPM"], "0.5")
            self.assertEqual(exon["GTExV10_Blood_TranscriptsSpanningLocusTPM"], "0.2")
            self.assertEqual(exon["GTExV10_Brain_TranscriptsSpanningLocusTPM"], "")
            self.assertEqual(exon["GTExV10_ExpressedTissueCategoryCodes"], "LI:")
            self.assertEqual(exon["GTExV10_NumExpressedTissueCategories"], "1")
            self.assertEqual(columns[locus_id("upstream_of_plus_strand_start")], {**exon, "LocusId": locus_id("upstream_of_plus_strand_start")})

            intron = columns[locus_id("intron")]
            self.assertEqual(intron["GTExV10_Liver_TranscriptsSpanningLocusTPM"], "0")
            self.assertEqual((intron["GTExV10_ExpressedTissueCategoryCodes"], intron["GTExV10_NumExpressedTissueCategories"]), ("", "0"))

            minus = columns[locus_id("upstream_of_minus_strand_start")]
            self.assertEqual((minus["GTExV10_ExpressedTissueCategoryCodes"], minus["GTExV10_NumExpressedTissueCategories"]), ("LI:BL:", "2"))

            data_path = d / "GTExV10_TPM_in_each_sample_of_transcripts_spanning_each_catalog_locus.tsv.gz"
            with pysam.TabixFile(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz")) as row_index:
                self.assertIn("##tissues=Bladder,Liver,WholeBlood", row_index.header)
                self.assertIn("##tissue_sample_counts=2,3,2", row_index.header)
                index_lines = {line.split("\t")[3]: line.split("\t") for line in row_index.fetch("1")}
            self.assertEqual(set(index_lines), set(columns))
            # Loci with the same transcript set share one data row
            self.assertEqual(index_lines[locus_id("exon")][4:7], index_lines[locus_id("upstream_of_plus_strand_start")][4:7])

            with open(data_path, "rb") as f:
                offset, length = int(index_lines[locus_id("exon")][5]), int(index_lines[locus_id("exon")][6])
                f.seek(offset)
                row = gzip.decompress(f.read(length)).decode().rstrip("\n").split("\t")
            self.assertEqual(row, [index_lines[locus_id("exon")][4], "GENE1", "100,100", "0.5,0.5,0", "0.2,0.2"])

            # Exonic values: GENE4 is chosen over GENE3, which overlaps the locus only by an intron
            self.assertEqual(index_lines[locus_id("exon_of_gene_in_a_larger_genes_intron")][7:],
                             ["GENE4", "0,2,0", ",1,"])
            # GENE1's transcripts each have a liver median of 0, so its liver pext is empty
            self.assertEqual(index_lines[locus_id("exon")][7:], ["GENE1", "100,0.5,0.2", "1,,1"])
            self.assertEqual(index_lines[locus_id("intron")][7:], ["", "", ""])

            # A second run reuses the arrays
            self.assertIn("Reusing the per-chromosome arrays", run_script().stdout)


if __name__ == "__main__":
    unittest.main()
