import collections
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from check_HPRC256_per_sample_values_against_bigquery_tables import (
    BIGQUERY_MAXIMUM_BYTES_BILLED,
    DIFFERENT,
    DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS,
    EQUAL,
    LIVE_TABLE_IDS,
    ONLY_IN_PER_SAMPLE_TSV,
    ONLY_IN_REFERENCE_TSV,
    REFERENCE_TABLES,
    build_bq_query_command,
    build_live_table_query,
    build_strata,
    compare_live_rows_with_reference_rows,
    compute_row_digest,
    get_compared_columns,
    get_status,
    live_value_matches_reference_value,
    load_reference_digests_of_chromosome,
    parse_bq_json_rows,
    rebuild_allele_size_table_row,
    rebuild_distribution_row,
    recount_unique_alleles_records,
    run_bq_query,
    spot_check_against_live_tables,
)
from compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf import (
    extract_purity_and_methylation_cells_from_sample_field)
from convert_TRGT_vcf_to_multisample_total_allele_length_table import convert_sample_field_to_total_lengths_in_repeats
from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import (
    build_data_file_header_text, build_row_index_header_text, get_row_index_path)

SCRIPT_DIR = Path(__file__).resolve().parent
CHECK_SCRIPT = SCRIPT_DIR / "check_HPRC256_per_sample_values_against_bigquery_tables.py"
CONVERTER_MODULE = "str_analysis.convert_multisample_LPS_table_to_allele_frequency_histograms"
PURITY_SCRIPT = SCRIPT_DIR / "compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf.py"

# Sorted, the codes are HG001 = 00, HG002 = 01, NA001 = 02, NA002 = 03
SAMPLES = [("HG001", "AFR", "female"), ("HG002", "EUR", "male"), ("NA001", "EAS", "female"), ("NA002", "SAS", "male")]
SAMPLE_IDS = [sample_id for sample_id, _, _ in SAMPLES]
POPULATIONS = [population for _, population, _ in SAMPLES]
SEX_CHROMOSOMES = ["XX" if sex == "female" else "XY" for _, _, sex in SAMPLES]

# The trgt-lps style tables and the VCF list the samples in other orders than the codes
TABLE_SAMPLE_IDS = ["NA001", "HG001", "NA002", "HG002"]
VCF_SAMPLE_IDS = ["NA002", "HG002", "NA001", "HG001"]

VCF_FORMAT = "GT:AL:AP:AM"

# Synthetic TRGT records, in VCF order. samples: sample id -> "GT:AL:AP:AM". lps: sample id -> trgt-lps cell.
RECORDS = [
    # An isolated repeat with a diploid, a homozygous, a no-call and a partial genotype
    dict(chrom="1", pos=100, end=112, trid="1-100-112-AT", motif="AT", struc="<TR:1-100-112-AT>",
         locus_ids=["1-100-112-AT"],
         samples={"HG001": "0/1:12,14:0.95,0.88:0.1,0.2", "HG002": "1/1:14,14:0.9,0.9:0.5,0.5",
                  "NA001": "./.:.,.:.,.:.,.", "NA002": "./1:.,16:.,0.7:.,0.3"},
         lps={"HG001": "5,6", "HG002": "6,6", "NA001": ".", "NA002": "7,."}),
    # A variation cluster with two repeats of the same motif
    dict(chrom="1", pos=200, end=260, trid="VC:1:200-260", motif="CAG", struc="<VC:1-200-220-CAG,1-230-260-CAG>",
         locus_ids=["1-200-220-CAG", "1-230-260-CAG"],
         samples={"HG001": "0/1:60,63:0.98,0.96:0.0,0.04", "HG002": "0/0:60,60:0.98,0.98:0.02,0.02",
                  "NA001": "1/1:63,63:0.96,0.96:.,.", "NA002": "0/0:60,60:0.98,0.98:0.1,0.1"},
         lps={"HG001": "20,21", "HG002": "20,20", "NA001": "21,21", "NA002": "20,20"}),
    # A chrX repeat where a male sample has two alleles (as in a pseudoautosomal region, or for a male sample genotyped
    # with two chrX alleles), and another has one
    dict(chrom="X", pos=1000, end=1012, trid="X-1000-1012-AC", motif="AC", struc="<TR:X-1000-1012-AC>",
         locus_ids=["X-1000-1012-AC"],
         samples={"HG001": "0/1:12,14:0.9,0.8:0.6,0.7", "HG002": "0/0:12,12:0.9,0.9:0.1,0.1",
                  "NA001": "0/0:12,12:0.9,0.9:0.2,0.2", "NA002": "1:14:0.8:0.3"},
         lps={"HG001": "6,7", "HG002": "6,6", "NA001": "6,6", "NA002": "7"}),
]


def build_unique_alleles_and_row_ids(genotypes, motif):
    """Returns a TRViz-style unique_alleles string for these genotypes and each sample's allele_sequence_row_ids."""
    allele_counts = collections.Counter(allele for genotype in genotypes for allele in genotype.split("/")
                                        if allele != ".")
    alleles_in_row_order = sorted(allele_counts, key=lambda allele: (-allele_counts[allele], int(allele)))
    unique_alleles = ";".join(f"SEQUENCE{allele}|{motif}|{allele_counts[allele]}|{int(allele == '0')}"
                              for allele in alleles_in_row_order)
    row_ids = []
    for genotype in genotypes:
        alleles = genotype.split("/")
        row_ids.append("." if all(allele == "." for allele in alleles) else ",".join(
            "." if allele == "." else str(alleles_in_row_order.index(allele)) for allele in alleles))
    return unique_alleles, row_ids


def build_per_sample_rows():
    """Returns {(LocusId, interval): {"columns": the row's columns before per_sample_entries, "entries": [list of the 8
    entry fields of each sample], "unique_alleles": str}} for RECORDS."""
    rows = {}
    for record in RECORDS:
        sample_fields = [record["samples"][sample_id] for sample_id in SAMPLE_IDS]
        genotypes = [sample_field.split(":")[0] for sample_field in sample_fields]
        unique_alleles, row_ids = build_unique_alleles_and_row_ids(genotypes, record["motif"])
        interval = f"{record['chrom']}:{record['pos']}-{record['end']}"
        vc = interval if record["trid"].startswith("VC:") else ""
        for locus_id in record["locus_ids"]:
            entries = []
            for i, (sample_id, sample_field) in enumerate(zip(SAMPLE_IDS, sample_fields)):
                purity_cells, methylation_cells = extract_purity_and_methylation_cells_from_sample_field(
                    sample_field, 1, 2, 3, len(record["motif"]))
                gt, al = sample_field.split(":")[:2]
                entries.append([
                    f"{i:02x}", POPULATIONS[i], SEX_CHROMOSOMES[i], record["lps"][sample_id],
                    convert_sample_field_to_total_lengths_in_repeats(f"{gt}:{al}", len(record["motif"])),
                    row_ids[i],
                    ",".join(f"{repeat_count}/{value}" for repeat_count, value in purity_cells),
                    ",".join(f"{repeat_count}/{value}" for repeat_count, value in methylation_cells)])
            rows[(locus_id, interval)] = {
                "columns": [record["chrom"], str(record["pos"]), str(record["end"]), locus_id, interval, vc,
                            record["trid"]],
                "entries": entries,
                "unique_alleles": unique_alleles,
            }
    return rows


def write_per_sample_tsv(data_file_path, rows):
    """Writes a data file (a gzip member per row) and its tabix-indexed row index, as the writer does."""
    samples = [(f"{i:02x}", sample_id, population, sex_chromosomes) for i, (sample_id, population, sex_chromosomes)
               in enumerate(zip(SAMPLE_IDS, POPULATIONS, SEX_CHROMOSOMES))]
    row_index_lines = []
    with open(data_file_path, "wb") as data_file:
        data_file.write(gzip.compress(build_data_file_header_text(samples, "records.vcf.gz", "lps.txt.gz").encode(),
                                      mtime=0))
        for row in sorted(rows.values(), key=lambda row: (["1", "X"].index(row["columns"][0]), int(row["columns"][1]))):
            line = "\t".join(row["columns"] + [";".join("|".join(entry) for entry in row["entries"]),
                                               row["unique_alleles"]]) + "\n"
            row_gzip_member = gzip.compress(line.encode(), mtime=0)
            chrom, _, _, locus_id, interval = row["columns"][:5]
            _, locus_start, locus_end, _ = locus_id.split("-")
            row_index_lines.append((chrom, int(locus_start), int(locus_end), locus_id, interval, data_file.tell(),
                                    len(row_gzip_member)))
            data_file.write(row_gzip_member)

    row_index_path = get_row_index_path(data_file_path)
    row_index_text = build_row_index_header_text(samples, data_file_path.name) + "".join(
        "\t".join(str(value) for value in line) + "\n"
        for line in sorted(row_index_lines, key=lambda line: (["1", "X"].index(line[0]), line[1:])))
    with open(row_index_path, "wb") as row_index_file:
        subprocess.run(["bgzip", "-c"], input=row_index_text.encode(), stdout=row_index_file, check=True)
    subprocess.run(["tabix", "-f", "-p", "bed", str(row_index_path)], check=True)


def write_gzipped_lines(path, lines):
    with gzip.open(path, "wt") as f:
        f.writelines(line + "\n" for line in lines)


def run_script(arguments, cwd):
    return subprocess.run([sys.executable] + [str(argument) for argument in arguments], cwd=cwd, capture_output=True,
                          text=True)


class CheckAgainstReferenceTsvsWrittenByTheRealScriptsTests(unittest.TestCase):
    """Writes the reference TSVs with the LPS converter and the purity script, then runs the check script."""

    @classmethod
    def setUpClass(cls):
        cls.temp_dir_object = tempfile.TemporaryDirectory()
        cls.temp_dir = Path(cls.temp_dir_object.name)
        temp_dir = cls.temp_dir

        sample_metadata_path = temp_dir / "sample_metadata.tsv"
        # NA999 is in the metadata but not in the data, as most 1kGP samples are
        sample_metadata_path.write_text("SampleId\tSex\tPopulation\n" + "".join(
            f"{sample_id}\t{sex}\t{population}\n"
            for sample_id, population, sex in SAMPLES + [("NA999", "AMR", "male")]))

        interval_metadata_lines = ["trid\tlocus_id\tmotif\tinterval\tvc"]
        lps_table_lines = ["\t".join(["trid", "motif"] + TABLE_SAMPLE_IDS)]
        total_length_table_lines = ["\t".join(["trid", "motif"] + TABLE_SAMPLE_IDS)]
        vcf_lines = ["##fileformat=VCFv4.2",
                     "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]
                               + VCF_SAMPLE_IDS)]
        for record in RECORDS:
            interval = f"{record['chrom']}:{record['pos']}-{record['end']}"
            vc = interval if record["trid"].startswith("VC:") else ""
            interval_metadata_lines += [f"{record['trid']}\t{locus_id}\t{record['motif']}\t{interval}\t{vc}"
                                        for locus_id in record["locus_ids"]]
            lps_table_lines.append("\t".join([record["trid"], record["motif"]] + [
                record["lps"][sample_id] for sample_id in TABLE_SAMPLE_IDS]))
            total_length_table_lines.append("\t".join([record["trid"], record["motif"]] + [
                convert_sample_field_to_total_lengths_in_repeats(":".join(record["samples"][sample_id].split(":")[:2]),
                                                                 len(record["motif"]))
                for sample_id in TABLE_SAMPLE_IDS]))
            vcf_lines.append("\t".join([
                f"chr{record['chrom']}", str(record["pos"]), ".", "N", ".", ".", ".",
                f"TRID={record['trid']};END={record['end']};MOTIFS={record['motif']};STRUC={record['struc']}",
                VCF_FORMAT] + [record["samples"][sample_id] for sample_id in VCF_SAMPLE_IDS]))

        write_gzipped_lines(temp_dir / "interval_metadata.tsv.gz", interval_metadata_lines)
        write_gzipped_lines(temp_dir / "lps.txt.gz", lps_table_lines)
        write_gzipped_lines(temp_dir / "total_length.txt.gz", total_length_table_lines)
        (temp_dir / "records.vcf").write_text("\n".join(vcf_lines) + "\n")

        for table_name in ["lps", "total_length"]:
            result = run_script(["-m", CONVERTER_MODULE, "--input-table", temp_dir / f"{table_name}.txt.gz",
                                 "--vcf-trid-metadata-tsv", temp_dir / "interval_metadata.tsv.gz",
                                 "--sample-metadata-tsv", sample_metadata_path, "--stratify-by-population",
                                 "--stratify-by-sex"], temp_dir)
            if result.returncode != 0:
                raise RuntimeError(result.stdout + result.stderr)
        result = run_script([PURITY_SCRIPT, "--input-vcf", temp_dir / "records.vcf", "--sample-metadata-tsv",
                             sample_metadata_path, "--stratify-by-population", "--stratify-by-sex"], SCRIPT_DIR)
        if result.returncode != 0:
            raise RuntimeError(result.stdout + result.stderr)

        cls.reference_tsv_paths = {
            "lps": temp_dir / "lps.per_locus_and_motif.by_population.by_sex.4_samples.tsv.gz",
            "total_length": temp_dir / "total_length.per_locus_and_motif.by_population.by_sex.4_samples.tsv.gz",
            "purity": temp_dir / "records.allele_size_purity.stratified.by_population.by_sex.4_samples.tsv.gz",
            "methylation": temp_dir / "records.methylation.stratified.by_population.by_sex.4_samples.tsv.gz",
        }

    @classmethod
    def tearDownClass(cls):
        cls.temp_dir_object.cleanup()

    def run_check(self, name, rows, extra_arguments=(), reference_tsv_paths=None):
        """Writes the per-sample TSV of these rows and runs the check on it. Returns (exit code, output, mismatches)."""
        reference_tsv_paths = reference_tsv_paths or self.reference_tsv_paths
        data_file_path = self.temp_dir / f"{name}.tsv.gz"
        mismatches_path = self.temp_dir / f"{name}.mismatches.tsv"
        write_per_sample_tsv(data_file_path, rows)
        result = run_script([
            CHECK_SCRIPT, "--per-sample-tsv", data_file_path, "--chromosomes", "1,X",
            "--lps-reference-tsv", reference_tsv_paths["lps"],
            "--total-length-reference-tsv", reference_tsv_paths["total_length"],
            "--purity-reference-tsv", reference_tsv_paths["purity"],
            "--methylation-reference-tsv", reference_tsv_paths["methylation"],
            "--mismatches-tsv", mismatches_path, "--n-processes", "2", "--temp-dir", self.temp_dir,
        ] + list(extra_arguments), SCRIPT_DIR)
        output = result.stdout + result.stderr
        mismatches = mismatches_path.read_text().splitlines()[1:] if mismatches_path.exists() else []
        return result.returncode, output, [line.split("\t") for line in mismatches]

    def get_count(self, output, table, label):
        """Returns the number printed on a table's line starting with label."""
        table_section = output.split(f"Table {table} ")[1].split("Table ")[0]
        for line in table_section.splitlines():
            if line.strip().startswith(label):
                return int(line.rsplit(" ", 1)[1].replace(",", ""))
        raise AssertionError(f"No {label!r} line for table {table} in:\n{output}")

    def test_per_sample_tsv_that_matches_the_references(self):
        exit_code, output, mismatches = self.run_check("matching", build_per_sample_rows())
        self.assertEqual(exit_code, 0, output)
        self.assertIn("No differences", output)
        for table in REFERENCE_TABLES:
            self.assertEqual(self.get_count(output, table, "equal:"), 4, output)
            self.assertEqual(self.get_count(output, table, "different:"), 0, output)
        self.assertEqual(self.get_count(output, "decomposed_alleles", "rows with unique_alleles:"), 4)
        self.assertEqual(mismatches, [])

    def test_one_intentional_mismatch_per_table(self):
        rows = build_per_sample_rows()
        # LPS: HG001's cell at the isolated repeat
        rows[("1-100-112-AT", "1:100-112")]["entries"][0][3] = "5,9"
        # Total length: NA002's cell at one repeat of the variation cluster
        rows[("1-200-220-CAG", "1:200-260")]["entries"][3][4] = "20,21"
        # Purity: HG001's first cell at the other repeat of the variation cluster
        rows[("1-230-260-CAG", "1:200-260")]["entries"][0][6] = "20/0.5,21/0.96"
        # Methylation: NA001's cell at the chrX repeat
        rows[("X-1000-1012-AC", "X:1000-1012")]["entries"][2][7] = "6/0.9,6/0.2"
        # unique_alleles: a row id that makes the counts disagree
        rows[("1-100-112-AT", "1:100-112")]["entries"][1][5] = "1,1"
        # A row that no reference TSV has, with the values of the isolated repeat
        extra_row = build_per_sample_rows()[("1-100-112-AT", "1:100-112")]
        extra_row["columns"] = ["1", "300", "310", "1-300-310-A", "1:300-310", "", "1-300-310-A"]
        rows[("1-300-310-A", "1:300-310")] = extra_row

        exit_code, output, mismatches = self.run_check("mismatching", rows)
        self.assertEqual(exit_code, 1, output)
        for table in REFERENCE_TABLES:
            self.assertEqual(self.get_count(output, table, "different:"), 1, output)
            self.assertEqual(self.get_count(output, table, "only in the per-sample TSV:"), 1, output)
            self.assertEqual(self.get_count(output, table, "only in the reference TSV:"), 0, output)
        self.assertEqual(self.get_count(output, "decomposed_alleles", "rows whose counts differ:"), 1, output)
        self.assertEqual(sorted(tuple(mismatch[:4]) for mismatch in mismatches), sorted([
            ("decomposed_alleles", "1-100-112-AT", "1:100-112", "unique_alleles_counts_differ"),
            ("lps", "1-100-112-AT", "1:100-112", DIFFERENT),
            ("total_length", "1-200-220-CAG", "1:200-260", DIFFERENT),
            ("purity", "1-230-260-CAG", "1:200-260", DIFFERENT),
            ("methylation", "X-1000-1012-AC", "X:1000-1012", DIFFERENT),
            ("lps", "1-300-310-A", "1:300-310", ONLY_IN_PER_SAMPLE_TSV),
            ("total_length", "1-300-310-A", "1:300-310", ONLY_IN_PER_SAMPLE_TSV),
            ("purity", "1-300-310-A", "1:300-310", ONLY_IN_PER_SAMPLE_TSV),
            ("methylation", "1-300-310-A", "1:300-310", ONLY_IN_PER_SAMPLE_TSV),
        ]))
        # The second pass prints the differing columns
        self.assertIn("Differing columns of the first 1 rows of table lps with status different:", output)
        self.assertIn("AlleleSizeHistogram: reference '5x:1,6x:3,7x:1', rebuilt '5x:1,6x:2,7x:1,9x:1'", output)

    def test_rows_only_in_the_reference_tsvs(self):
        rows = build_per_sample_rows()
        del rows[("X-1000-1012-AC", "X:1000-1012")]
        exit_code, output, mismatches = self.run_check("missing_row", rows)
        self.assertEqual(exit_code, 1, output)
        for table in REFERENCE_TABLES:
            self.assertEqual(self.get_count(output, table, "only in the reference TSV:"), 1, output)
        self.assertEqual(sorted(mismatch[0] for mismatch in mismatches), sorted(REFERENCE_TABLES))

    def test_region_limits_both_the_per_sample_tsv_and_the_reference_tsvs(self):
        exit_code, output, _ = self.run_check("region", build_per_sample_rows(), ["--region", "1:150-300"])
        self.assertEqual(exit_code, 0, output)
        self.assertIn("Per-sample TSV rows: 2 checked of 3 read", output)
        self.assertEqual(self.get_count(output, "lps", "equal:"), 2, output)

    def test_difference_only_in_a_column_the_live_table_lacks_is_not_a_problem(self):
        # The HemiAllele99thPercentile that the converter wrote before 2026-09-17, from every allele of the male samples
        lps_lines = gzip.open(self.reference_tsv_paths["lps"], "rt").read().splitlines()
        header = lps_lines[0].split("\t")
        for i, line in enumerate(lps_lines):
            fields = line.split("\t")
            if fields[0] == "X-1000-1012-AC":
                self.assertEqual(fields[header.index("HemiAllele99thPercentile")], "7")
                fields[header.index("HemiAllele99thPercentile")] = "6.98"
                lps_lines[i] = "\t".join(fields)
        reference_tsv_paths = dict(self.reference_tsv_paths, lps=self.temp_dir / "lps_with_old_hemi_allele.tsv.gz")
        write_gzipped_lines(reference_tsv_paths["lps"], lps_lines)

        exit_code, output, mismatches = self.run_check("old_hemi_allele", build_per_sample_rows(),
                                                       reference_tsv_paths=reference_tsv_paths)
        self.assertEqual(exit_code, 0, output)
        self.assertEqual(self.get_count(output, "lps", "different only in columns the live table lacks"), 1, output)
        self.assertEqual([tuple(mismatch[:4]) for mismatch in mismatches], [
            ("lps", "X-1000-1012-AC", "X:1000-1012", DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS)])
        self.assertIn("HemiAllele99thPercentile: reference '6.98', rebuilt '7'", output)
        self.assertIn("0 problems (1 rows differ only in columns the live tables lack, not counted)", output)
        self.assertNotIn("No differences", output)

    def test_a_reference_tsv_with_two_rows_for_a_pair_is_reported_apart(self):
        # A second row for the isolated repeat's (LocusId, Interval), as from a second VCF record with the same span
        lps_lines = gzip.open(self.reference_tsv_paths["lps"], "rt").read().splitlines()
        header = lps_lines[0].split("\t")
        second_row = next(line.split("\t") for line in lps_lines if line.startswith("1-100-112-AT\t"))
        second_row[header.index("VC")] = "1:100-112"
        second_row[header.index("Max")] = "99"
        reference_tsv_paths = dict(self.reference_tsv_paths, lps=self.temp_dir / "lps_with_two_rows.tsv.gz")
        write_gzipped_lines(reference_tsv_paths["lps"], lps_lines + ["\t".join(second_row)])

        exit_code, output, _ = self.run_check("two_rows", build_per_sample_rows(),
                                              reference_tsv_paths=reference_tsv_paths)
        self.assertEqual(exit_code, 0, output)
        self.assertEqual(self.get_count(output, "lps", "equal:"), 3, output)
        self.assertIn("pairs that a reference TSV holds several rows for (from two VCF records with the same span; "
                      "not counted above): 1", output)
        self.assertIn("1-100-112-AT 1:100-112: lps equal, total_length equal, purity equal, methylation equal", output)


class RebuildTests(unittest.TestCase):

    def setUp(self):
        self.strata = build_strata(SAMPLE_IDS, POPULATIONS, SEX_CHROMOSOMES)

    def test_strata(self):
        converter_sample_id_to_strata, converter_strata_labels = self.strata["converter"]
        self.assertEqual(converter_sample_id_to_strata["HG002"], ["EUR_male", "EUR", "male"])
        self.assertEqual(converter_strata_labels, ["AFR", "AFR_female", "EAS", "EAS_female", "EUR", "EUR_male", "SAS",
                                                   "SAS_male", "female", "male"])
        purity_sample_id_to_strata, purity_strata_labels = self.strata["purity_script"]
        self.assertEqual(purity_sample_id_to_strata["HG002"], ["", "EUR_male", "EUR", "male"])
        self.assertEqual(purity_strata_labels, [""] + converter_strata_labels)
        self.assertEqual(self.strata["sample_id_to_sex"], {"HG001": "female", "HG002": "male", "NA001": "female",
                                                           "NA002": "male"})

    def test_rebuild_allele_size_table_row(self):
        # HG001 diploid, HG002 hemizygous, NA001 no-call, NA002 partial
        row = rebuild_allele_size_table_row("X-1000-1012-AC", "X:1000-1012", "", "X-1000-1012-AC",
                                            ("5,6", "6", ".", "7,."), SAMPLE_IDS, self.strata)
        self.assertEqual(row["Motif"], "AC")
        self.assertEqual(row["AlleleSizeHistogram"], "5x:1,6x:2,7x:1")
        # The hemizygous call counts as a homozygous genotype, the partial call is left out
        self.assertEqual(row["BiallelicHistogram"], "5/6:1,6/6:1")
        self.assertEqual((row["Min"], row["Mode"], row["Max"], row["NumCalledAlleles"]), ("5", "6", "7", "4"))
        self.assertEqual((row["ShortAlleleMax"], row["HemiAlleleMax"]), ("6", "6"))
        self.assertEqual(row["AlleleSizeHistogram__female"], "5x:1,6x:1")
        self.assertEqual(row["AlleleSizeHistogram__SAS_male"], "7x:1")
        self.assertEqual(row["BiallelicHistogram__SAS_male"], "")
        self.assertEqual(row["AlleleSizeHistogram__EAS"], "")
        self.assertEqual(row["TRID"], "X-1000-1012-AC")

    def test_rebuild_allele_size_table_row_without_values(self):
        self.assertIsNone(rebuild_allele_size_table_row("1-1-5-A", "1:1-5", "", "1-1-5-A", ("", "", "", ""),
                                                        SAMPLE_IDS, self.strata))
        self.assertIsNone(rebuild_allele_size_table_row("1-1-5-A", "1:1-5", "", "1-1-5-A", (".", ".", ".,.", "."),
                                                        SAMPLE_IDS, self.strata))
        with self.assertRaises(ValueError):
            rebuild_allele_size_table_row("1-1-5-A", "1:1-5", "", "1-1-5-A", ("5,6", "", ".", "."), SAMPLE_IDS,
                                          self.strata)

    def test_rebuild_distribution_row(self):
        row = rebuild_distribution_row("1:1-200", "VC:1:1-200", ("17/0.92,89/0.4", "", "17/0.92", ""), SAMPLE_IDS,
                                       self.strata, "AlleleSizeAndPurityDistribution")
        self.assertEqual(row["vc"], "1:1-200")
        self.assertEqual(row["trid"], "VC:1:1-200")
        self.assertEqual(row["AlleleSizeAndPurityDistribution"], "17/0.92:2,89/0.4:1")
        self.assertEqual(row["AlleleSizeAndPurityDistribution__AFR"], "17/0.92:1,89/0.4:1")
        self.assertEqual(row["AlleleSizeAndPurityDistribution__EAS_female"], "17/0.92:1")
        self.assertEqual(row["AlleleSizeAndPurityDistribution__male"], "")
        self.assertIsNone(rebuild_distribution_row("", "1-1-5-A", ("", "", "", ""), SAMPLE_IDS, self.strata,
                                                   "AlleleSizeAndPurityDistribution"))

    def test_recount_unique_alleles_records(self):
        unique_alleles = "AAA|A,A,A|3|0;AA|A,A|2|1"
        self.assertIsNone(recount_unique_alleles_records(unique_alleles, ("0,1", "0,0", ".", ".,1")))
        self.assertIn("differ", recount_unique_alleles_records(unique_alleles, ("0,1", "0,1", ".", ".,1")))
        self.assertIn("names no record", recount_unique_alleles_records(unique_alleles, ("0,2", "0,0", ".", ".,1")))
        self.assertIn("names no record", recount_unique_alleles_records(unique_alleles, ("0,1", "0,0", "", ".,1")))
        self.assertIsNone(recount_unique_alleles_records("", ("", "", "", "")))
        self.assertIn("filled in", recount_unique_alleles_records("", ("0", "", "", "")))


class ComparisonTests(unittest.TestCase):

    def test_get_compared_columns(self):
        header = ["LocusId", "Motif", "Interval", "VC", "TRID", "Min", "HemiAlleleMax", "AlleleSizeHistogram__AFR"]
        self.assertEqual(get_compared_columns("total_length", header),
                         (["VC", "Min", "AlleleSizeHistogram__AFR"], ["Motif", "TRID", "HemiAlleleMax"]))
        purity_header = ["locus_id", "interval", "vc", "trid", "AlleleSizeAndPurityDistribution"]
        self.assertEqual(get_compared_columns("purity", purity_header),
                         (["vc", "AlleleSizeAndPurityDistribution"], ["trid"]))
        with self.assertRaises(ValueError):
            get_compared_columns("purity", ["LocusId", "Interval", "vc"])

    def test_get_status(self):
        digest = compute_row_digest(["a", "b"], ["c"])
        digest_differing_only_in_columns_the_live_table_lacks = compute_row_digest(["a", "b"], ["d"])
        other_digest = compute_row_digest(["a", "x"], ["c"])
        self.assertIsNone(get_status(None, ()))
        self.assertEqual(get_status(None, (digest,)), ONLY_IN_REFERENCE_TSV)
        self.assertEqual(get_status(digest, ()), ONLY_IN_PER_SAMPLE_TSV)
        self.assertEqual(get_status(digest, (digest,)), EQUAL)
        self.assertEqual(get_status(digest, (other_digest, digest)), EQUAL)
        self.assertEqual(get_status(digest, (other_digest,)), DIFFERENT)
        self.assertEqual(get_status(digest, (digest_differing_only_in_columns_the_live_table_lacks,)),
                         DIFFERENT_ONLY_IN_COLUMNS_THE_LIVE_TABLE_LACKS)

    def test_load_reference_digests_of_chromosome(self):
        digest_a, digest_b, digest_c = (compute_row_digest([value], []) for value in "abc")
        with tempfile.TemporaryDirectory() as temp_dir:
            paths = {table: Path(temp_dir) / f"{table}.tsv.gz" for table in REFERENCE_TABLES}
            write_gzipped_lines(paths["lps"], [
                f"1-1-5-A\t1:1-5\t\t{digest_a.hex()}",
                f"1-1-5-A\t1:1-5\t\t{digest_b.hex()}",
                f"1-9-20-AC\t1:9-20\t\t{digest_c.hex()}"])
            # Of two rows, the loader keeps the one with the smaller TRID, whichever comes first
            write_gzipped_lines(paths["total_length"], [
                f"1-1-5-A\t1:1-5\tVC:1:1-5\t{digest_a.hex()}",
                f"1-1-5-A\t1:1-5\t1-1-5-A\t{digest_b.hex()}",
                f"1-9-20-AC\t1:9-20\t1-9-20-AC\t{digest_c.hex()}",
                f"1-9-20-AC\t1:9-20\tVC:1:9-20\t{digest_a.hex()}"])
            write_gzipped_lines(paths["purity"], [f"1-9-20-AC\t1:9-20\t\t{digest_c.hex()}"])
            write_gzipped_lines(paths["methylation"], [])

            digests_by_key, keys_with_several_reference_rows = load_reference_digests_of_chromosome(
                paths, {"total_length"})
        self.assertEqual(digests_by_key, {
            "1-1-5-A\t1:1-5": [(digest_a, digest_b), digest_b, None, None],
            "1-9-20-AC\t1:9-20": [digest_c, digest_c, digest_c, None],
        })
        self.assertEqual(keys_with_several_reference_rows, {"1-1-5-A\t1:1-5", "1-9-20-AC\t1:9-20"})


class FakeBqRunner:
    """Answers bq commands with canned rows, by the live table the SQL names, and records the commands."""

    def __init__(self, rows_by_table_id, returncode=0):
        self.rows_by_table_id = rows_by_table_id
        self.returncode = returncode
        self.calls = []

    def __call__(self, command, **kwargs):
        self.calls.append((command, kwargs))
        table_id = next(table_id for table_id in self.rows_by_table_id if table_id in command[-1])
        return subprocess.CompletedProcess(command, self.returncode, stdout=json.dumps(self.rows_by_table_id[table_id]),
                                           stderr="error message" if self.returncode else "")


class SpotCheckTests(unittest.TestCase):

    def test_build_live_table_query(self):
        sql, parameters = build_live_table_query("lps", "4-93448788-93448861-CCCTT", "4:93448783-93448949")
        self.assertEqual(sql, "SELECT * FROM "
                              "`cmg-analysis.tandem_repeat_explorer.hprc256_stratified_lps_20260902_143605` "
                              "WHERE `LocusId` = @locus_id AND `Interval` = @interval")
        self.assertEqual(parameters, [("locus_id", "STRING", "4-93448788-93448861-CCCTT"),
                                      ("interval", "STRING", "4:93448783-93448949")])
        sql, parameters = build_live_table_query("purity", "X-1-5-A", "X:1-5")
        self.assertIn("WHERE `locus_id` = @locus_id AND `interval` = @interval", sql)
        sql, parameters = build_live_table_query("decomposed_alleles", "X-1-5-A", "X:1-5")
        self.assertEqual(sql, "SELECT locus_id, `interval`, allele_data FROM "
                              "`cmg-analysis.tandem_repeat_explorer.hprc256_decomposed_alleles_20260520_210656` "
                              "WHERE chrom_index = @chrom_index AND locus_id = @locus_id AND `interval` = @interval")
        self.assertEqual(parameters[0], ("chrom_index", "INT64", "23"))

    def test_build_bq_query_command(self):
        command = build_bq_query_command("SELECT 1", [("interval", "STRING", "4:100-200")])
        self.assertEqual(command[0], "bq")
        self.assertLess(command.index("--location=us-central1"), command.index("query"))
        self.assertIn(f"--maximum_bytes_billed={BIGQUERY_MAXIMUM_BYTES_BILLED}", command)
        self.assertEqual(BIGQUERY_MAXIMUM_BYTES_BILLED, 2000000000)
        self.assertIn("--format=json", command)
        self.assertIn("--nouse_legacy_sql", command)
        self.assertIn("--parameter=interval:STRING:4:100-200", command)
        self.assertEqual(command[-1], "SELECT 1")

    def test_parse_bq_json_rows(self):
        self.assertEqual(parse_bq_json_rows(""), [])
        self.assertEqual(parse_bq_json_rows("[]\n"), [])
        self.assertEqual(parse_bq_json_rows('[{"Min": "15", "VC": null}]'), [{"Min": "15", "VC": None}])
        with self.assertRaises(ValueError):
            parse_bq_json_rows('{"Min": "15"}')

    def test_run_bq_query(self):
        runner = FakeBqRunner({"table_a": [{"x": "1"}]})
        self.assertEqual(run_bq_query(["bq", "query", "SELECT x FROM table_a"], runner), [{"x": "1"}])
        # bq inherits this process's environment, so CLOUDSDK_CORE_ACCOUNT set by the caller picks its account
        self.assertNotIn("env", runner.calls[0][1])
        with self.assertRaises(RuntimeError):
            run_bq_query(["bq", "query", "SELECT x FROM table_a"], FakeBqRunner({"table_a": []}, returncode=1))

    def test_live_value_matches_reference_value(self):
        self.assertTrue(live_value_matches_reference_value(None, ""))
        self.assertFalse(live_value_matches_reference_value(None, "3"))
        self.assertTrue(live_value_matches_reference_value("17.5", "17.50"))
        self.assertTrue(live_value_matches_reference_value("0", "0.00"))
        self.assertTrue(live_value_matches_reference_value("15x:2", "15x:2"))
        self.assertFalse(live_value_matches_reference_value("15x:2", "15x:3"))
        self.assertFalse(live_value_matches_reference_value("17.5", "17.51"))

    def test_compare_live_rows_with_reference_rows(self):
        reference_row = {"LocusId": "1-1-5-A", "Mean": "17.50", "Motif": "A", "HemiAlleleMax": ""}
        self.assertEqual(compare_live_rows_with_reference_rows([], []), ("absent_from_both", []))
        self.assertEqual(compare_live_rows_with_reference_rows([{"LocusId": "1-1-5-A", "Mean": "17.5"}],
                                                               [reference_row]), ("equal", []))
        self.assertEqual(compare_live_rows_with_reference_rows([{"LocusId": "1-1-5-A", "Mean": "18"}], [reference_row]),
                         ("different", ["Mean"]))
        self.assertEqual(compare_live_rows_with_reference_rows([], [reference_row])[0], "different_number_of_rows")

    def test_spot_check_against_live_tables(self):
        key = "X-1-5-A\tX:1-5"
        runner = FakeBqRunner({
            LIVE_TABLE_IDS["lps"]: [{"LocusId": "X-1-5-A", "Interval": "X:1-5", "Max": "7"}],
            LIVE_TABLE_IDS["total_length"]: [{"LocusId": "X-1-5-A", "Interval": "X:1-5", "Max": "8"}],
            LIVE_TABLE_IDS["purity"]: [],
            LIVE_TABLE_IDS["methylation"]: [],
            LIVE_TABLE_IDS["decomposed_alleles"]: [{"locus_id": "X-1-5-A", "interval": "X:1-5",
                                                    "allele_data": "AAAAA|A,A,A,A,A|2|1"}],
        })
        reference_rows = {"lps": {key: [{"LocusId": "X-1-5-A", "Interval": "X:1-5", "Max": "7"}]},
                          "total_length": {key: [{"LocusId": "X-1-5-A", "Interval": "X:1-5", "TRID": "X-1-5-A",
                                                  "Max": "9"}]},
                          "purity": {}, "methylation": {}}
        results = spot_check_against_live_tables([key], {key: "AAAAA|A,A,A,A,A|2|1"}, reference_rows, runner)
        self.assertEqual(results["lps"], [(key, "equal", [])])
        self.assertEqual(results["total_length"], [(key, "different", ["Max"])])
        self.assertEqual(results["purity"], [(key, "absent_from_both", [])])
        self.assertEqual(results["decomposed_alleles"], [(key, "equal", [])])
        self.assertEqual(len(runner.calls), 5)
        for command, _ in runner.calls:
            self.assertIn("--maximum_bytes_billed=2000000000", command)
            self.assertIn("--parameter=interval:STRING:X:1-5", command)

    def test_spot_check_query_that_fails(self):
        key = "X-1-5-A\tX:1-5"
        runner = FakeBqRunner({table_id: [] for table_id in LIVE_TABLE_IDS.values()}, returncode=1)
        results = spot_check_against_live_tables([key], {key: ""}, {table: {} for table in REFERENCE_TABLES}, runner)
        # Every query is tried, and each failure is reported with bq's message
        self.assertEqual(len(runner.calls), 5)
        for table_results in results.values():
            self.assertEqual(table_results, [(key, "query_failed",
                                              ["the bq query failed: bq exited with code 1: error message"])])


if __name__ == "__main__":
    unittest.main()
