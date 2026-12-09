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
        ]
        rows = select_files_of_each_replicate(
            experiment([(1, 1, "adult", "D1"), (1, 2, "adult", "D1")], errors=["inconsistent"]), files)
        self.assertEqual([(r["replicate"], r["tpm_table_accession"], r["plus_strand_signal_accession"]) for r in rows],
                         [("1_1", "RSEM11", "PLUS11"), ("1_2", "RSEM12", "PLUS12")])
        self.assertEqual(rows[0]["tissue_group"], "liver (postnatal)")
        self.assertEqual(rows[0]["experiment_quality_errors"], "inconsistent")
        self.assertEqual(rows[0]["has_only_unstranded_signal"], "")
        self.assertEqual(rows[0]["tpm_table_url"], "https://bucket/RSEM11")

    def test_unstranded_signal(self):
        rows = select_files_of_each_replicate(
            experiment([(1, 1, "embryonic", "D1")]),
            [file("RSEM", "transcript quantifications", ["1_1"]), file("SIG", "signal of unique reads", ["1_1"])])
        self.assertEqual((rows[0]["has_only_unstranded_signal"], rows[0]["unstranded_signal_accession"]), ("yes", "SIG"))
        self.assertEqual(rows[0]["tissue_group"], "liver (embryonic)")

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
