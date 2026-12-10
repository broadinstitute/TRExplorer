import gzip
import hashlib
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pysam
import scipy.sparse

from compute_encode_tpm_of_transcripts_spanning_catalog_loci import compute_tissue_group_values, \
    compute_transcript_set_sums_of_one_table, count_category_calls_resting_on_one_experiment

SCRIPT_DIR = Path(__file__).parent

# The manifest columns (of step 2's manifest) that the script reads
MANIFEST_COLUMNS_READ_BY_THE_SCRIPT = [
    "experiment", "tissue_group", "replicate", "donor", "tpm_table_accession", "tpm_table_url", "tpm_table_md5"]


class HelperTests(unittest.TestCase):

    def test_compute_transcript_set_sums_of_one_table(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "table.tsv"
            path.write_text("transcript_id\tgene_id\tTPM\n10904\t10904\t5\nT1.1\tG1\t2.5\nT2.1\tG1\t1\n")
            membership = scipy.sparse.csr_matrix(np.array([[1, 1, 0], [0, 1, 1]]))
            sums, n_missing = compute_transcript_set_sums_of_one_table(path, {"T1.1": 0, "T2.1": 1, "T3.1": 2}, membership)
        np.testing.assert_array_equal(sums, [3.5, 1.0])
        self.assertEqual(n_missing, 1)

    def test_compute_tissue_group_values(self):
        values = np.array([[1.0, 3.0, 10.0, 7.0]])
        groups = compute_tissue_group_values(values, ["e1", "e2", "e3", "e4"],
                                             {"e1": "a", "e2": "a", "e3": "b", "e4": "a"}, ["a", "b"])
        np.testing.assert_array_equal(groups, [[3.0, 10.0]])

    def test_count_category_calls_resting_on_one_experiment(self):
        # Brain is expressed in a 1-experiment group only (set 0) or also in a 3-experiment group (set 1)
        group_values = np.array([[0.0, 5.0], [1.0, 5.0]])
        self.assertEqual(count_category_calls_resting_on_one_experiment(
            group_values, ["cortex", "cerebellum"], {"cortex": "Brain", "cerebellum": "Brain"},
            {"cortex": 3, "cerebellum": 1}, 0.3), (2, 1))


def write_tpm_table(path, tpm_by_transcript):
    path.write_text("transcript_id\tgene_id\tlength\tTPM\n" + "".join(
        f"{t}\tG\t100\t{v}\n" for t, v in tpm_by_transcript.items()))
    return hashlib.md5(path.read_bytes()).hexdigest()


class EndToEndTests(unittest.TestCase):

    def test_replicate_mean_group_median_and_resume(self):
        with tempfile.TemporaryDirectory() as d:
            d = Path(d)
            attributes = 'gene_id "G1.1"; transcript_id "T1.1"; gene_name "GENE1"; transcript_type "protein_coding";'
            with gzip.open(d / "test.gtf.gz", "wt") as f:
                f.write(f"chr1\tHAVANA\ttranscript\t1001\t2000\t.\t+\t.\t{attributes}\n"
                        f"chr1\tHAVANA\texon\t1001\t2000\t.\t+\t.\t{attributes}\n")
            with gzip.open(d / "catalog.bed.gz", "wt") as f:
                f.write("chr1\t1500\t1510\tCAG\t.\nchr1\t5000\t5010\tCAG\t.\n")
            # Liver: experiment E1 with two replicates (mean 1.0) and E2 (0.2): median of 1.0 and 0.2 is 0.6.
            # Placenta: one embryonic experiment at 0.1. Uterus feeds no column.
            tables = [("E1", "liver (postnatal)", "1_1", 0.5), ("E1", "liver (postnatal)", "2_1", 1.5),
                      ("E2", "liver (postnatal)", "1_1", 0.2), ("E3", "placenta (embryonic)", "1_1", 0.1),
                      ("E4", "uterus (postnatal)", "1_1", 50)]
            with open(d / "manifest.tsv", "w") as f:
                f.write("\t".join(MANIFEST_COLUMNS_READ_BY_THE_SCRIPT) + "\n")
                for i, (experiment, group, replicate, tpm) in enumerate(tables):
                    table = d / f"ENCFF{i}.tsv"
                    md5 = write_tpm_table(table, {"T1.1": tpm, "ERCC-1": 3})
                    f.write("\t".join([experiment, group, replicate, f"D{i}", f"ENCFF{i}", table.as_uri(), md5]) + "\n")

            def run_script():
                return subprocess.run(
                    [sys.executable, str(SCRIPT_DIR / "compute_encode_tpm_of_transcripts_spanning_catalog_loci.py"),
                     "--manifest-tsv", str(d / "manifest.tsv"), "--gencode-gtf", str(d / "test.gtf.gz"),
                     "--catalog-bed", str(d / "catalog.bed.gz"), "--work-dir", str(d / "work"), "--output-dir", str(d)],
                    capture_output=True, text=True, cwd=SCRIPT_DIR)

            result = run_script()
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            with gzip.open(d / "ENCODE_total_RNA_tissue_expression_columns_for_each_catalog_locus.tsv.gz", "rt") as f:
                header = f.readline().rstrip("\n").split("\t")
                rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in f]
            self.assertEqual(len(header), 1 + 2 + 17)
            self.assertEqual([r["LocusId"] for r in rows], ["1-1500-1510-CAG"])
            self.assertEqual(rows[0]["ENCODETotalRNA_Liver_TranscriptsSpanningLocusTPM"], "0.6")
            self.assertEqual(rows[0]["ENCODETotalRNA_Placenta_TranscriptsSpanningLocusTPM"], "0.1")
            self.assertEqual(rows[0]["ENCODETotalRNA_Brain_TranscriptsSpanningLocusTPM"], "")
            self.assertEqual((rows[0]["ENCODETotalRNA_ExpressedTissueCategoryCodes"],
                              rows[0]["ENCODETotalRNA_NumExpressedTissueCategories"]), ("LI:", "1"))

            data_path = d / "ENCODE_total_RNA_TPM_in_each_experiment_of_transcripts_spanning_each_catalog_locus.tsv.gz"
            with pysam.TabixFile(str(data_path).replace(".tsv.gz", ".row_offsets.tsv.gz")) as row_index:
                self.assertIn("##experiments=E1,E2,E3,E4", row_index.header)
                self.assertIn("##experiment_tissue_groups=liver (postnatal)|liver (postnatal)|placenta (embryonic)|"
                              "uterus (postnatal)", row_index.header)
                self.assertIn("##experiment_donors=D0,D1|D2|D3|D4", row_index.header)
                line = list(row_index.fetch("1", 1500, 1501))[0].split("\t")
            with open(data_path, "rb") as f:
                f.seek(int(line[5]))
                self.assertEqual(gzip.decompress(f.read(int(line[6]))).decode(), "1\tGENE1\t1\t0.2\t0.1\t50\n")

            # A second run, with the tables gone, resumes from the saved sums
            for i in range(len(tables)):
                (d / f"ENCFF{i}.tsv").unlink()
            result = run_script()
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
