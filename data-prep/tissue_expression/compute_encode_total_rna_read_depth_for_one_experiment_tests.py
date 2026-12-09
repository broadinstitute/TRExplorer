import gzip
import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pyBigWig

from compute_encode_total_rna_read_depth_for_one_experiment import CHROMOSOMES, average_ignoring_missing, \
    compute_bin_means, compute_exon_mask, compute_mean_depth_of_larger_side, \
    compute_read_depth_tpm_of_one_chromosome, compute_read_depth_to_tpm_multiplier, check_multiplier_against_tpm_table, \
    get_read_depth_tsv_path, get_replicate_multipliers_json_path, get_saved_depth_bigwig_paths, \
    read_depth_of_each_signal_file, read_merged_exon_intervals_by_chromosome, read_rsem_transcript_table, \
    select_genes_for_multiplier_check

SCRIPT_PATH = Path(__file__).parent / "compute_encode_total_rna_read_depth_for_one_experiment.py"


def write_bigwig(path, chrom_lengths, entries):
    """Writes a bigWig with the given (chrom, length) header and (chrom, start, end, value) entries, in header order."""
    bigwig = pyBigWig.open(str(path), "w")
    bigwig.addHeader(chrom_lengths)
    for chrom, start, end, value in entries:
        bigwig.addEntries([chrom], [start], ends=[end], values=[float(value)])
    bigwig.close()


def write_gtf(path, records):
    """Writes a gzipped GTF from (chrom, feature, 1-based start, end, strand, gene_id, transcript_id, transcript_type)."""
    with gzip.open(path, "wt") as f:
        for chrom, feature, start, end, strand, gene_id, transcript_id, transcript_type in records:
            f.write("\t".join([chrom, "HAVANA", feature, str(start), str(end), ".", strand, ".",
                               f'gene_id "{gene_id}"; transcript_id "{transcript_id}"; gene_name "{gene_id}"; '
                               f'transcript_type "{transcript_type}";']) + "\n")


def compute_md5(path):
    return hashlib.md5(Path(path).read_bytes()).hexdigest()


class TestReadDepth(unittest.TestCase):

    def test_minus_strand_values_become_positive_and_uncovered_bases_count_zero(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "minus.bigWig"
            write_bigwig(path, [("chr1", 20)], [("chr1", 2, 5, -3), ("chr1", 8, 10, -1.5)])
            bigwig = pyBigWig.open(str(path))
            [depth] = read_depth_of_each_signal_file([bigwig], "chr1", 0, 12)
            bigwig.close()
        np.testing.assert_array_equal(depth, [0, 0, 3, 3, 3, 0, 0, 0, 1.5, 1.5, 0, 0])


class TestComputeMeanDepthOfLargerSide(unittest.TestCase):

    def setUp(self):
        self.depth = np.arange(100, dtype=float)
        self.no_exons = np.zeros(100, dtype=bool)

    def compute(self, locus_starts, locus_ends, exon_mask=None, depth=None, depth_start=0, chrom_length=100,
                flank_size=10):
        return compute_mean_depth_of_larger_side(
            self.depth if depth is None else depth, depth_start, self.no_exons if exon_mask is None else exon_mask,
            np.array(locus_starts), np.array(locus_ends), chrom_length, flank_size)

    def exon_mask(self, *intervals):
        mask = np.zeros(100, dtype=bool)
        for start, end in intervals:
            mask[start:end] = True
        return mask

    def test_larger_of_the_two_side_means_ignoring_the_inside(self):
        # Left 30..39 has mean 34.5, right 50..59 has mean 54.5; a huge value inside the locus is not used
        for depth, expected in [(self.depth.copy(), 54.5), (self.depth[::-1].copy(), 99 - 34.5)]:
            depth[40:50] = 1e6
            np.testing.assert_allclose(self.compute([40], [50], depth=depth), [expected])

    def test_sides_are_clipped_at_the_chromosome_ends(self):
        # Left side of [3, 8) is 0..2 (mean 1), right is 8..17 (12.5); right side of [95, 98) is 98..99 (98.5)
        np.testing.assert_allclose(self.compute([3, 95], [8, 98]), [12.5, 98.5])

    def test_a_side_with_no_bases_is_ignored(self):
        # The locus starts at 0, so its left side is empty; with a decreasing depth, the right side still wins
        np.testing.assert_allclose(self.compute([0], [5], depth=100 - self.depth), [100 - 9.5])
        # The locus ends at the chromosome end, so only its left side counts
        np.testing.assert_allclose(self.compute([95], [100], depth=100 - self.depth), [100 - 89.5])

    def test_exon_bases_are_removed_from_the_sides_of_a_locus_outside_exons(self):
        # Right side 50..59 loses the exon bases 50..54, leaving 55..59 (mean 57)
        np.testing.assert_allclose(self.compute([40], [50], exon_mask=self.exon_mask((50, 55))), [57])

    def test_a_locus_partly_in_an_exon_keeps_its_sides_whole(self):
        np.testing.assert_allclose(self.compute([40], [50], exon_mask=self.exon_mask((45, 52))), [54.5])

    def test_a_side_left_without_bases_is_ignored(self):
        # The whole right side is exonic, so the left side (34.5) is used even though it is lower
        np.testing.assert_allclose(self.compute([40], [50], exon_mask=self.exon_mask((50, 60))), [34.5])

    def test_no_value_when_both_sides_are_empty(self):
        self.assertTrue(np.isnan(self.compute([40], [50], exon_mask=self.exon_mask((30, 40), (50, 60))))[0])
        self.assertTrue(np.isnan(self.compute([0], [100]))[0])

    def test_depth_that_starts_inside_the_chromosome(self):
        np.testing.assert_allclose(self.compute([40], [50], depth=self.depth[20:80].copy(), depth_start=20,
                                                exon_mask=self.no_exons[20:80]), [54.5])


class TestHelpers(unittest.TestCase):

    def test_compute_exon_mask(self):
        mask = compute_exon_mask(np.array([2, 8, 30]), np.array([5, 12, 40]), 4, 10)
        np.testing.assert_array_equal(mask, [True, False, False, False, True, True])
        self.assertFalse(compute_exon_mask(np.array([], dtype=np.int64), np.array([], dtype=np.int64), 0, 3).any())

    def test_read_merged_exon_intervals_by_chromosome(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "genes.gtf.gz"
            write_gtf(path, [
                ("chr1", "transcript", 1, 100, "+", "G1", "T1", "protein_coding"),
                ("chr1", "exon", 51, 60, "+", "G1", "T1", "protein_coding"),
                ("chr1", "exon", 1, 10, "+", "G1", "T1", "protein_coding"),
                ("chr1", "exon", 8, 20, "+", "G2", "T2", "lncRNA"),
                ("chr1", "exon", 21, 25, "+", "G2", "T2", "lncRNA"),
                ("chr2", "exon", 5, 5, "-", "G3", "T3", "lncRNA"),
            ])
            exons = read_merged_exon_intervals_by_chromosome(path)
        self.assertEqual([list(a) for a in exons["chr1"]], [[0, 50], [25, 60]])
        self.assertEqual([list(a) for a in exons["chr2"]], [[4], [5]])

    def test_compute_bin_means_with_a_shorter_last_bin(self):
        np.testing.assert_allclose(compute_bin_means(np.arange(7, dtype=float), 3), [1, 4, 6])

    def test_average_ignoring_missing(self):
        np.testing.assert_allclose(
            average_ignoring_missing([np.array([1, np.nan, np.nan, 2]), np.array([3, 5, np.nan, 4])]),
            [2, 5, np.nan, 3])


class TestMultiplier(unittest.TestCase):

    def test_select_genes_for_multiplier_check(self):
        def transcript(gene_id, transcript_type="protein_coding", exons=((0, 1000),)):
            return {"gene_id": gene_id, "transcript_id": f"{gene_id}.t", "transcript_type": transcript_type,
                    "exons": list(exons)}
        transcripts = [transcript("kept", exons=((0, 600), (700, 1100))), transcript("two_transcripts"),
                       transcript("two_transcripts"), transcript("noncoding", "lncRNA"),
                       transcript("short", exons=((0, 999),))]
        self.assertEqual([t["gene_id"] for t in select_genes_for_multiplier_check(transcripts)], ["kept"])

    def test_compute_read_depth_to_tpm_multiplier(self):
        # ENCSR892LBU replicate 1_1: 47,312,568 uniquely mapped reads of length 100, S 41,137 -> 11.50
        self.assertAlmostEqual(compute_read_depth_to_tpm_multiplier(47312568, 100, 41137), 11.50, places=2)

    def test_read_rsem_transcript_table(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            path = Path(temp_dir) / "rsem.tsv"
            path.write_text("transcript_id\tgene_id\tlength\teffective_length\texpected_count\tTPM\n"
                            "T1\tG1\t500\t400\t80\t12.5\nT2\tG2\t300\t100\t30\t3\nT3\tG3\t50\t0\t9\t0\n")
            tpm_of_each_transcript, sum_of_expected_count_per_effective_length = read_rsem_transcript_table(path)
        self.assertEqual(tpm_of_each_transcript, {"T1": 12.5, "T2": 3, "T3": 0})
        # 80 / 400 + 30 / 100; the row with an effective length of 0 is left out
        self.assertAlmostEqual(sum_of_expected_count_per_effective_length, 0.5)

    def test_check_multiplier_against_tpm_table(self):
        # Genes 4 and 5 are excluded (TPM below 1; no exon depth). Ratios TPM / depth: 2, 2, 8 -> fitted median 2
        result = check_multiplier_against_tpm_table(
            1.6, tpm_values=[10, 4, 40, 0.5, 5], exon_mean_depths=[5, 2, 5, 1, 0],
            intron_mean_depths=[0.5, np.nan, 1, 1, 1])
        self.assertEqual(result["fitted_multiplier"], 2)
        self.assertAlmostEqual(result["fitted_to_formula_multiplier_ratio"], 1.25)
        self.assertFalse(result["flagged_for_fitted_to_formula_ratio"])
        self.assertEqual(result["genes_used"], 3)
        # Depths converted with the formula multiplier, 8, 3.2 and 8, against TPMs 10, 4 and 40: the third is 5-fold off
        self.assertAlmostEqual(result["fraction_of_genes_within_2_fold"], 2 / 3)
        # Intron-to-exon ratios 0.1 and 0.2 (gene 2 has no introns)
        self.assertAlmostEqual(result["median_intron_to_exon_depth_ratio"], 0.15)
        self.assertEqual(result["genes_with_introns"], 2)
        self.assertTrue(result["flagged_for_too_few_genes"])

    def test_fitted_to_formula_ratio_outside_the_range_is_flagged(self):
        for formula_multiplier, flagged in [(2 / 0.69, True), (2 / 0.71, False), (2 / 1.39, False), (2 / 1.41, True)]:
            result = check_multiplier_against_tpm_table(formula_multiplier, [10], [5], [np.nan])
            self.assertEqual(result["flagged_for_fitted_to_formula_ratio"], flagged)

    def test_check_with_no_usable_genes(self):
        result = check_multiplier_against_tpm_table(2, [0.5], [1], [np.nan])
        self.assertIsNone(result["fitted_multiplier"])
        self.assertIsNone(result["fitted_to_formula_multiplier_ratio"])
        self.assertEqual(result["genes_used"], 0)
        self.assertTrue(result["flagged_for_too_few_genes"])
        self.assertTrue(result["flagged_for_fitted_to_formula_ratio"])


class TestWindowsGiveTheSameResult(unittest.TestCase):

    def test_small_windows_match_one_window(self):
        rng = np.random.default_rng(0)
        chrom_length = 997
        with tempfile.TemporaryDirectory() as temp_dir:
            plus_path, minus_path = Path(temp_dir) / "plus.bigWig", Path(temp_dir) / "minus.bigWig"
            write_bigwig(plus_path, [("chr1", chrom_length)],
                         [("chr1", i, i + 1, rng.uniform(0, 10)) for i in range(0, chrom_length, 3)])
            write_bigwig(minus_path, [("chr1", chrom_length)],
                         [("chr1", i, i + 1, -rng.uniform(0, 10)) for i in range(1, chrom_length, 2)])
            locus_starts = np.array([0, 48, 95, 120, 380, 990])
            locus_ends = np.array([10, 260, 101, 130, 390, 997])  # the second spans several 50 bp windows
            exon_starts, exon_ends = np.array([100, 370, 400]), np.array([115, 385, 500])
            results = []
            for window_size in (50, 10_000):
                signal_files = [pyBigWig.open(str(plus_path)), pyBigWig.open(str(minus_path))]
                bigwig_paths = get_saved_depth_bigwig_paths(temp_dir, f"w{window_size}", True, 25)
                bigwigs = {strand: pyBigWig.open(str(path), "w") for strand, path in bigwig_paths.items()}
                for bigwig in bigwigs.values():
                    bigwig.addHeader([("chr1", chrom_length)])
                depths = compute_read_depth_tpm_of_one_chromosome(
                    [{"signal_files": signal_files, "multiplier": 2.0}], "chr1", chrom_length, locus_starts,
                    locus_ends, exon_starts, exon_ends, 20, window_size, 25, bigwigs)
                for bigwig in bigwigs.values():
                    bigwig.close()
                binned = []
                for path in bigwig_paths.values():
                    bigwig = pyBigWig.open(str(path))
                    binned.append(np.nan_to_num(bigwig.values("chr1", 0, chrom_length, numpy=True)))
                    bigwig.close()
                results.append((depths, binned))
        (depths_small, binned_small), (depths_large, binned_large) = results
        for small, large in zip(depths_small + tuple(binned_small), depths_large + tuple(binned_large)):
            np.testing.assert_allclose(small, large)
        self.assertTrue(np.all(np.isfinite(depths_small[2])))


class TestWholeScript(unittest.TestCase):

    def setUp(self):
        self.temp_dir = tempfile.TemporaryDirectory()
        self.dir = Path(self.temp_dir.name)
        self.chrom_length = 1990
        self.files = {}

    def tearDown(self):
        self.temp_dir.cleanup()

    def add_signal_file(self, accession, value, uncovered_from=None):
        """Writes a bigWig with value on chr1 from its start up to uncovered_from (or its end)."""
        path = self.dir / f"source_{accession}.bigWig"
        write_bigwig(path, [("chr1", self.chrom_length)], [("chr1", 0, uncovered_from or self.chrom_length, value)])
        self.files[accession] = path

    def add_tpm_table(self, accession, tpm):
        """Writes an RSEM table in which the gene T1 has the given TPM, and whose sum of expected_count /
        effective_length is 50 / 10 + 50 / 10 = 10 (the row with an effective length of 0 is left out)."""
        path = self.dir / f"source_{accession}.tsv"
        path.write_text(f"transcript_id\tgene_id\teffective_length\texpected_count\tTPM\nT1\tG1\t10\t50\t{tpm}\n"
                        f"T_other\tG_other\t10\t50\t3\nT_zero\tG_zero\t0\t7\t0\n")
        self.files[accession] = path

    def write_manifest(self, rows):
        """Writes a manifest of (experiment, tissue group, replicate, uniquely mapped reads, mate read length,
        {file kind: accession}) rows."""
        kinds = ["tpm_table", "plus_strand_signal", "minus_strand_signal", "unstranded_signal"]
        header = ["experiment", "tissue_group", "replicate", "has_only_unstranded_signal", "uniquely_mapped_reads",
                  "mate_read_length"] + [f"{kind}_{field}" for kind in kinds for field in ("accession", "url", "md5")]
        lines = ["\t".join(header)]
        for experiment, tissue_group, replicate, uniquely_mapped_reads, mate_read_length, accessions in rows:
            fields = [experiment, tissue_group, replicate, "" if "plus_strand_signal" in accessions else "yes",
                      str(uniquely_mapped_reads), str(mate_read_length)]
            for kind in kinds:
                accession = accessions.get(kind, "")
                fields += [accession, self.files[accession].as_uri() if accession else "",
                           compute_md5(self.files[accession]) if accession else ""]
            lines.append("\t".join(fields))
        path = self.dir / "manifest.tsv"
        path.write_text("\n".join(lines) + "\n")
        return path

    def run_script(self, experiment, manifest_path):
        # One protein-coding gene with 1,100 exonic bases and an intron, for the check of the multiplier
        write_gtf(self.dir / "v29.gtf.gz", [
            ("chr1", "transcript", 101, 1300, "+", "G1", "T1", "protein_coding"),
            ("chr1", "exon", 101, 700, "+", "G1", "T1", "protein_coding"),
            ("chr1", "exon", 801, 1300, "+", "G1", "T1", "protein_coding"),
        ])
        write_gtf(self.dir / "v50.gtf.gz", [("chr1", "exon", 1501, 1600, "+", "G9", "T9", "protein_coding")])
        with gzip.open(self.dir / "catalog.bed.gz", "wt") as f:
            f.write("chr1\t1000\t1010\tCAG\t.\nchr1\t1600\t1610\tA\t.\nchr1\t1980\t1990\tAC\t.\nchr2\t10\t20\tCA\t.\n")
        output_dir = self.dir / "output"
        subprocess.run([sys.executable, str(SCRIPT_PATH), "--experiment", experiment, "--manifest-tsv", str(manifest_path),
                        "--gencode-v29-gtf", str(self.dir / "v29.gtf.gz"), "--gencode-v50-gtf", str(self.dir / "v50.gtf.gz"),
                        "--catalog-bed", str(self.dir / "catalog.bed.gz"), "--window-size", "100",
                        "--download-dir", str(self.dir / "downloads"), "--output-dir", str(output_dir)],
                       check=True, capture_output=True, text=True)
        return output_dir

    def read_locus_table(self, output_dir, experiment, chrom):
        with gzip.open(get_read_depth_tsv_path(output_dir, experiment, chrom), "rt") as f:
            return [line.rstrip("\n").split("\t") for line in f]

    def test_stranded_experiment_with_two_replicates(self):
        # Replicate 1: 2,000 uniquely mapped reads of length 100 and S = 10 -> multiplier 2. Its depth is 2 + 3 = 5 on the
        # gene's exons and the gene's TPM is 10, so the fitted multiplier is also 2. Its last 20 bases are uncovered.
        # Replicate 2: 4,000 reads of mate length 200 -> multiplier 2; depth 4 + 6 = 10, TPM 20.
        self.add_signal_file("P1", 2, uncovered_from=1970)
        self.add_signal_file("M1", -3, uncovered_from=1970)
        self.add_tpm_table("T1", 10)
        self.add_signal_file("P2", 4)
        self.add_signal_file("M2", -6)
        self.add_tpm_table("T2", 20)
        manifest_path = self.write_manifest([
            ("E1", "liver (postnatal)", "1_1", 2000, 100,
             {"tpm_table": "T1", "plus_strand_signal": "P1", "minus_strand_signal": "M1"}),
            ("E1", "liver (postnatal)", "2_1", 4000, 200,
             {"tpm_table": "T2", "plus_strand_signal": "P2", "minus_strand_signal": "M2"}),
        ])
        output_dir = self.run_script("E1", manifest_path)

        fits = json.loads(get_replicate_multipliers_json_path(output_dir, "E1").read_text())
        self.assertEqual([r["multiplier"] for r in fits["replicates"]], [2, 2])
        self.assertEqual([r["sum_of_expected_count_per_effective_length"] for r in fits["replicates"]], [10, 10])
        self.assertEqual([r["fitted_to_formula_multiplier_ratio"] for r in fits["replicates"]], [1, 1])
        self.assertEqual([r["fraction_of_genes_within_2_fold"] for r in fits["replicates"]], [1, 1])
        self.assertEqual([r["median_intron_to_exon_depth_ratio"] for r in fits["replicates"]], [1, 1])
        self.assertTrue(all(r["flagged_for_too_few_genes"] for r in fits["replicates"]))
        self.assertFalse(any(r["flagged_for_fitted_to_formula_ratio"] for r in fits["replicates"]))
        self.assertEqual(fits["flank_size"], 200)

        # Replicate TPM values: plus 4 and 8, minus 6 and 12, summed 10 and 20, so the means are 6, 9 and 15. The
        # locus at the chromosome end only has its left side, 190 of whose 200 bases are covered in replicate 1, so its
        # means are (4 * 0.95 + 8) / 2, (6 * 0.95 + 12) / 2 and (10 * 0.95 + 20) / 2.
        rows = self.read_locus_table(output_dir, "E1", "chr1")
        self.assertEqual(rows[1:], [
            ["1-1000-1010-CAG", "6", "9", "15"], ["1-1600-1610-A", "6", "9", "15"],
            ["1-1980-1990-AC", "5.9", "8.85", "14.75"]])
        self.assertEqual(self.read_locus_table(output_dir, "E1", "chr2"), [rows[0], ["2-10-20-CA", "", "", ""]])
        self.assertEqual(len(self.read_locus_table(output_dir, "E1", "chrX")), 1)
        self.assertEqual({p.name for p in output_dir.iterdir()}, {
            p.name for p in [get_replicate_multipliers_json_path(output_dir, "E1")]
            + [get_read_depth_tsv_path(output_dir, "E1", c) for c in CHROMOSOMES]
            + list(get_saved_depth_bigwig_paths(output_dir, "E1", True, 25).values())})

        # The binned depth: 6 (plus) and 9 (minus), but only replicate 2 in the uncovered last 20 bases, which fall in
        # the bins 1950-1975 (5 of 25 bases uncovered in replicate 1) and 1975-1990 (all uncovered; a 15 bp bin)
        bigwig_paths = get_saved_depth_bigwig_paths(output_dir, "E1", True, 25)
        for strand, replicate_values in [("plus_strand", (4, 8)), ("minus_strand", (6, 12))]:
            bigwig = pyBigWig.open(str(bigwig_paths[strand]))
            self.assertEqual(bigwig.chroms(), {"chr1": self.chrom_length})
            intervals = bigwig.intervals("chr1")
            bigwig.close()
            self.assertEqual(intervals[0], (0, 25, np.mean(replicate_values)))
            self.assertEqual(intervals[-2][:2], (1950, 1975))
            self.assertAlmostEqual(intervals[-2][2], (replicate_values[0] * 0.8 + replicate_values[1]) / 2, places=5)
            self.assertEqual(intervals[-1], (1975, 1990, replicate_values[1] / 2))

    def test_strands_are_added_before_the_larger_side_is_taken(self):
        # Plus is 10 left of the locus at 1000-1010 and 0 right of it; minus is -6 left and -12 right. Summed depth is
        # 16 on the left and 12 on the right, so the summed value is 16, not 10 + 12. 1,000 reads of length 100 and
        # S = 10 give a multiplier of 1, so the values are the depths.
        write_bigwig(self.dir / "plus.bigWig", [("chr1", self.chrom_length)], [("chr1", 0, 1000, 10)])
        write_bigwig(self.dir / "minus.bigWig", [("chr1", self.chrom_length)],
                     [("chr1", 0, 1000, -6), ("chr1", 1000, self.chrom_length, -12)])
        self.files.update({"P": self.dir / "plus.bigWig", "M": self.dir / "minus.bigWig"})
        self.add_tpm_table("T", 16)
        manifest_path = self.write_manifest([
            ("E1", "liver (postnatal)", "1_1", 1000, 100,
             {"tpm_table": "T", "plus_strand_signal": "P", "minus_strand_signal": "M"})])
        output_dir = self.run_script("E1", manifest_path)
        self.assertEqual(self.read_locus_table(output_dir, "E1", "chr1")[1], ["1-1000-1010-CAG", "10", "12", "16"])
        # The gene's exons have summed depth 16 on 800 bases and 12 on 300, so the fitted multiplier is TPM 16 divided
        # by their mean, (800 * 16 + 300 * 12) / 1100
        [fit] = json.loads(get_replicate_multipliers_json_path(output_dir, "E1").read_text())["replicates"]
        self.assertEqual(fit["multiplier"], 1)
        self.assertAlmostEqual(fit["fitted_to_formula_multiplier_ratio"], 16 * 1100 / (800 * 16 + 300 * 12))

    def test_unstranded_replicate_has_no_strand_values(self):
        # 2,000 reads of length 100 and S = 10 -> multiplier 2; depth 7, so every value is 14
        self.add_signal_file("U1", 7)
        self.add_tpm_table("T1", 14)
        manifest_path = self.write_manifest([
            ("E2", "muscle of trunk (embryonic)", "1_2", 2000, 100, {"tpm_table": "T1", "unstranded_signal": "U1"})])
        output_dir = self.run_script("E2", manifest_path)
        fits = json.loads(get_replicate_multipliers_json_path(output_dir, "E2").read_text())
        self.assertTrue(fits["replicates"][0]["has_only_unstranded_signal"])
        self.assertEqual(fits["replicates"][0]["multiplier"], 2)
        self.assertEqual(self.read_locus_table(output_dir, "E2", "chr1")[1], ["1-1000-1010-CAG", "", "", "14"])
        [bigwig_path] = get_saved_depth_bigwig_paths(output_dir, "E2", False, 25).values()
        bigwig = pyBigWig.open(str(bigwig_path))
        self.assertEqual(bigwig.intervals("chr1")[0], (0, 25, 14))
        bigwig.close()


if __name__ == "__main__":
    unittest.main()
