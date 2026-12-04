import tempfile
import unittest
from pathlib import Path

from write_Asm305_genome_population_and_sex_table import choose_population_and_sex, read_tsv_rows_by_column_value


def make_assembly_metadata_row(population, sex):
    return {"sample_id": "S1", "population": population, "sex": sex}


class ChoosePopulationAndSexTests(unittest.TestCase):

    def test_population_comes_from_the_hprc256_sample_metadata_when_it_lists_the_genome(self):
        self.assertEqual(
            choose_population_and_sex("HG002", {"Population": "EUR", "Sex": "male"},
                                      make_assembly_metadata_row("Caucasian", "male")),
            ("EUR", "male", "HPRC256 sample metadata"))

    def test_assembly_metadata_populations_are_mapped_when_the_hprc256_metadata_lacks_the_genome(self):
        for assembly_metadata_population, expected_population in [
                ("MiddleEast", "MID"), ("EastAsia", "EAS"), ("SouthAsia", "SAS")]:
            population, sex, population_source = choose_population_and_sex(
                "APR001", None, make_assembly_metadata_row(assembly_metadata_population, "female"))
            self.assertEqual((population, sex), (expected_population, "female"))
            self.assertIn(assembly_metadata_population, population_source)

    def test_a_genome_with_no_known_population_stops_the_script(self):
        for assembly_metadata_population in ["", "Caucasian", "Asian"]:
            with self.assertRaises(ValueError):
                choose_population_and_sex("X1", None, make_assembly_metadata_row(assembly_metadata_population, "male"))

    def test_an_unexpected_population_in_the_hprc256_metadata_stops_the_script(self):
        with self.assertRaises(ValueError):
            choose_population_and_sex("X1", {"Population": "", "Sex": "male"}, make_assembly_metadata_row("", "male"))

    def test_different_sexes_in_the_two_files_stop_the_script(self):
        with self.assertRaises(ValueError):
            choose_population_and_sex("X1", {"Population": "EUR", "Sex": "female"},
                                      make_assembly_metadata_row("", "male"))

    def test_a_missing_sex_stops_the_script(self):
        with self.assertRaises(ValueError):
            choose_population_and_sex("X1", None, make_assembly_metadata_row("EastAsia", ""))


class ReadTsvRowsByColumnValueTests(unittest.TestCase):

    def write_tsv(self, text):
        temp_dir = tempfile.TemporaryDirectory()
        self.addCleanup(temp_dir.cleanup)
        tsv_path = Path(temp_dir.name) / "table.tsv"
        tsv_path.write_text(text)
        return tsv_path

    def test_rows_are_keyed_by_the_column(self):
        rows = read_tsv_rows_by_column_value(self.write_tsv("SampleId\tSex\nA\tmale\nB\tfemale\n"), "SampleId")
        self.assertEqual(rows["B"]["Sex"], "female")
        self.assertEqual(sorted(rows), ["A", "B"])

    def test_a_repeated_key_or_missing_column_raises(self):
        with self.assertRaises(ValueError):
            read_tsv_rows_by_column_value(self.write_tsv("SampleId\tSex\nA\tmale\nA\tfemale\n"), "SampleId")
        with self.assertRaises(ValueError):
            read_tsv_rows_by_column_value(self.write_tsv("Id\tSex\nA\tmale\n"), "SampleId")


if __name__ == "__main__":
    unittest.main()
