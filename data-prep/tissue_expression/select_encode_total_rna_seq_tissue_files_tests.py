import unittest

from select_encode_total_rna_seq_tissue_files import get_tissue_group, select_files_of_each_replicate


def experiment(replicates, errors=()):
    """An experiment as the portal's search returns it: replicates are (biological, technical, life stage, donor)."""
    return {
        "accession": "ENCSR000AAA",
        "biosample_ontology": {"term_name": "liver"},
        "replicates": [{"biological_replicate_number": b, "technical_replicate_number": t,
                        "library": {"biosample": {"life_stage": stage, "donor": {"accession": donor}}}}
                       for b, t, stage, donor in replicates],
        "audit": {"ERROR": [{"category": e} for e in errors]},
    }


def file(accession, output_type, technical_replicates, step="bulk-rna-seq-rsem-quantification-step-v-1"):
    return {"accession": accession, "output_type": output_type, "technical_replicates": technical_replicates,
            "file_size": 10, "md5sum": "abc", "cloud_metadata": {"url": f"https://bucket/{accession}"},
            "analysis_step_version": {"analysis_step": {"name": step}}}


def alignments(accession, technical_replicate, run_type="single-ended", input_read_length=101, unique_reads=1000):
    """A genome alignments file with its two quality metrics, as the portal's search returns it."""
    return {"accession": accession, "output_type": "alignments", "technical_replicates": [technical_replicate],
            "mapped_run_type": run_type,
            "quality_metrics": [{"@type": ["SamtoolsFlagstatsQualityMetric", "QualityMetric", "Item"]},
                                {"@type": ["StarQualityMetric", "QualityMetric", "Item"],
                                 "Uniquely mapped reads number": unique_reads,
                                 "Average input read length": input_read_length}]}


class SelectFilesTests(unittest.TestCase):

    def test_technical_replicates_kallisto_and_pooled_files(self):
        files = [
            file("RSEM11", "transcript quantifications", ["1_1"]),
            file("KALLISTO11", "transcript quantifications", ["1_1"], step="bulk-rna-seq-kallisto-quantification-step-v-1"),
            file("RSEM12", "transcript quantifications", ["1_2"]),
            file("PLUS11", "plus strand signal of unique reads", ["1_1"]),
            file("MINUS11", "minus strand signal of unique reads", ["1_1"]),
            file("PLUS12", "plus strand signal of unique reads", ["1_2"]),
            file("MINUS12", "minus strand signal of unique reads", ["1_2"]),
            file("POOLED", "plus strand signal of unique reads", ["1_1", "1_2"]),
            alignments("BAM11", "1_1", unique_reads=47312568, input_read_length=100),
            alignments("BAM12", "1_2", run_type="paired-ended", unique_reads=84359407, input_read_length=203),
        ]
        rows = select_files_of_each_replicate(
            experiment([(1, 1, "adult", "D1"), (1, 2, "adult", "D1")], errors=["inconsistent"]), files)
        self.assertEqual([(r["replicate"], r["tpm_table_accession"], r["plus_strand_signal_accession"]) for r in rows],
                         [("1_1", "RSEM11", "PLUS11"), ("1_2", "RSEM12", "PLUS12")])
        self.assertEqual(rows[0]["tissue_group"], "liver (postnatal)")
        self.assertEqual(rows[0]["experiment_quality_errors"], "inconsistent")
        self.assertEqual(rows[0]["has_only_unstranded_signal"], "")
        self.assertEqual(rows[0]["tpm_table_url"], "https://bucket/RSEM11")
        # A paired-end run's mate read length is half of STAR's average input read length
        self.assertEqual([(r["alignments_accession"], r["run_type"], r["uniquely_mapped_reads"], r["mate_read_length"])
                          for r in rows],
                         [("BAM11", "single-ended", "47312568", "100"), ("BAM12", "paired-ended", "84359407", "101.5")])

    def test_unstranded_signal(self):
        rows = select_files_of_each_replicate(
            experiment([(1, 1, "embryonic", "D1")]),
            [file("RSEM", "transcript quantifications", ["1_1"]), file("SIG", "signal of unique reads", ["1_1"]),
             alignments("BAM", "1_1")])
        self.assertEqual((rows[0]["has_only_unstranded_signal"], rows[0]["unstranded_signal_accession"]), ("yes", "SIG"))
        self.assertEqual(rows[0]["tissue_group"], "liver (embryonic)")
        self.assertEqual((rows[0]["uniquely_mapped_reads"], rows[0]["mate_read_length"]), ("1000", "101"))

    def test_replicate_without_alignments_file(self):
        with self.assertRaises(ValueError):
            select_files_of_each_replicate(
                experiment([(1, 1, "adult", "D1")]),
                [file("RSEM", "transcript quantifications", ["1_1"]), file("SIG", "signal of unique reads", ["1_1"])])

    def test_experiment_without_files(self):
        with self.assertRaises(ValueError):
            select_files_of_each_replicate(experiment([(1, 1, "adult", "D1")]), [])

    def test_get_tissue_group(self):
        self.assertEqual(get_tissue_group("liver", {"adult", "child"}), "liver (postnatal)")
        self.assertEqual(get_tissue_group("liver", {"embryonic"}), "liver (embryonic)")
        with self.assertRaises(ValueError):
            get_tissue_group("liver", {"embryonic", "adult"})


if __name__ == "__main__":
    unittest.main()
