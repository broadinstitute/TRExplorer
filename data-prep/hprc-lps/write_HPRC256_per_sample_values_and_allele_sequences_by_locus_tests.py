import collections
import contextlib
import gzip
import io
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
from str_analysis.extract_trid_metadata_from_TRGT_vcf import parse_vcf_line

from compute_allele_size_purity_and_methylation_distributions_from_TRGT_vcf import parse_constituent_locus_ids
from write_HPRC256_per_sample_values_and_allele_sequences_by_locus import (
    TRVIZ_PARQUET_SHARDS_URL,
    build_sample_table,
    compute_allele_sequence_row_ids,
    concatenate_chunks_into_data_file_and_row_index,
    get_row_index_path,
    group_records_by_position,
    index_lps_rows_by_trid_and_motif,
    join_vcf_records_with_trviz_rows,
    list_trviz_parquet_shards_in_record_order,
    parse_regions,
    split_table_by_chromosome_of_trid,
    write_per_sample_tsv,
    write_rows_of_chromosome_to_gzip_members,
)

# decompose_hprc_alleles.py, which wrote the TRViz parquet shards, is in the parent directory
sys.path.append(str(Path(__file__).resolve().parent.parent))
from decompose_hprc_alleles import build_seq_counts, chrom_to_index, parse_trid  # noqa: E402

FORMAT = "GT:AL:ALLR:SD:MC:MS:AP:AM"

# The sample columns of the synthetic VCF, and of the synthetic trgt-lps table, in different orders. Sorted, the codes
# are HG001 = 00, HG002 = 01, NA001 = 02, NA002 = 03.
VCF_SAMPLE_IDS = ["NA002", "HG002", "NA001", "HG001"]
LPS_SAMPLE_IDS = ["NA001", "HG001", "NA002", "HG002"]

SAMPLE_METADATA_ROWS = [
    ("HG001", "female", "AFR"),
    ("HG002", "male", "EUR"),
    ("NA001", "female", "EAS"),
    ("NA002", "male", "SAS"),
    ("NA999", "female", "AMR"),
]


def same_value_for_every_sample(value):
    return {sample_id: value for sample_id in VCF_SAMPLE_IDS}


# Synthetic VCF records, in VCF order. samples: sample id -> (GT, AL, AP, AM). lps_rows: motif -> sample id -> cell.
# Records with in_trviz False get no TRViz rows.
RECORDS = [
    # An isolated repeat with a diploid, a no-call, a partial and a homozygous genotype
    dict(chrom="chr1", pos=100, end=112, trid="1-100-112-AT", motifs="AT", struc="<TR:1-100-112-AT>",
         ref="G" + "AT" * 6, alts=["G" + "AT" * 7, "G" + "AT" * 5],
         samples={"HG001": ("1|1", "14,14", "1.0,0.9", ".,."),
                  "HG002": (".", ".", ".", "."),
                  "NA001": ("./2", ".,10", ".,0.9", ".,0.3"),
                  "NA002": ("0/1", "12,14", "0.96,0.88", "0.1,0.2")},
         lps_rows={"AT": {"HG001": "7,7", "HG002": ".", "NA001": ".,5", "NA002": "6,7"}}),
    # A variation cluster with two motifs, a "*" allele, an ALT whose sequence equals REF's after the anchor base, and
    # an ALT the TRViz helper below marks too_long
    dict(chrom="chr1", pos=200, end=230, trid="VC:1:200-230", motifs="CAG,AT", struc="<VC:1-205-215-CAG,1-215-230-AT>",
         ref="T" + "CAG" * 3 + "AT" * 10 + "A",
         alts=["*", "A" + "CAG" * 3 + "AT" * 10 + "A", "T" + "CAG" * 4 + "AT" * 10],
         samples={"HG001": ("0/2", "30,30", ".,.", ".,."),
                  "HG002": ("3", "32", ".", "."),
                  "NA001": ("1/3", ".,32", ".,.", ".,."),
                  "NA002": ("./.", ".", ".", ".")},
         lps_rows={"CAG": {"HG001": "3,3", "HG002": "4", "NA001": "3,4", "NA002": "."},
                   "AT": {"HG001": "7,7", "HG002": "9", "NA001": ".,8", "NA002": "."}}),
    # A single-locus record of a LocusId that the variation cluster above covers: the total-length table leaves it
    # out, so its total_length is empty
    dict(chrom="chr1", pos=205, end=215, trid="1-205-215-CAG", motifs="CAG", struc="<TR:1-205-215-CAG>",
         ref="T" + "CAG" * 3 + "C", alts=["T" + "CAG" * 4 + "C"],
         samples=same_value_for_every_sample(("0/1", "10,13", "1.0,1.0", ".,.")),
         lps_rows={"CAG": same_value_for_every_sample("3,4")}),
    # Two records with the same POS and END that cover the same LocusId: the second one's TRID is smaller, so it is
    # the one kept
    dict(chrom="chr1", pos=300, end=320, trid="VC:1:300-320", motifs="GGC", struc="<VC:1-300-320-GGC>",
         ref="C" + "GGC" * 7, alts=["C" + "GGC" * 8],
         samples=same_value_for_every_sample(("0/0", "21,21", "1.0,1.0", ".,.")),
         lps_rows={"GGC": same_value_for_every_sample("7,7")}),
    dict(chrom="chr1", pos=300, end=320, trid="1-300-320-GGC", motifs="GGC", struc="<TR:1-300-320-GGC>",
         ref="C" + "GGC" * 7, alts=["C" + "GGC" * 8],
         samples=same_value_for_every_sample(("0/1", "21,24", "1.0,0.8", ".,.")),
         lps_rows={"GGC": same_value_for_every_sample("7,8")}),
    # A record with an LPS row but no TRViz rows
    dict(chrom="chr1", pos=400, end=410, trid="1-400-410-A", motifs="A", struc="<TR:1-400-410-A>",
         ref="C" + "A" * 10, alts=["C" + "A" * 11],
         samples=same_value_for_every_sample(("0/1", "10,11", "1.0,1.0", ".,.")),
         lps_rows={"A": same_value_for_every_sample("10,11")}, in_trviz=False),
    # A variation cluster whose MOTIFS lacks the motif of its second LocusId, which therefore has a TRViz row but no
    # LPS row
    dict(chrom="chr1", pos=500, end=520, trid="VC:1:500-520", motifs="AC", struc="<VC:1-500-510-AC,1-510-520-TTG>",
         ref="G" + "AC" * 10, alts=["G" + "AC" * 11],
         samples={"HG001": ("0/1", "20,22", "0.8,0.7", "0.5,0.6"),
                  "HG002": ("0/0", "20,20", "1.0,1.0", ".,."),
                  "NA001": ("0/0", "20,20", "1.0,1.0", ".,."),
                  "NA002": ("0/0", "20,20", "1.0,1.0", ".,.")},
         lps_rows={"AC": {"HG001": "10,11", "HG002": "10,10", "NA001": "10,10", "NA002": "10,10"}}),
    # A variation cluster where nothing was called, which the interval metadata leaves out, so it neither gets
    # total_length values itself nor takes them from the single-locus record of its LocusId that follows
    dict(chrom="chr1", pos=600, end=640, trid="VC:1:600-640", motifs="AAAC", struc="<VC:1-600-612-AAAC>",
         ref="G" + "AAAC" * 10, alts=[],
         samples=same_value_for_every_sample((".", ".", ".", ".")),
         lps_rows={}),
    dict(chrom="chr1", pos=600, end=612, trid="1-600-612-AAAC", motifs="AAAC", struc="<TR:1-600-612-AAAC>",
         ref="G" + "AAAC" * 3, alts=["G" + "AAAC" * 4],
         samples=same_value_for_every_sample(("1/1", "16,16", "1.0,1.0", ".,.")),
         lps_rows={"AAAC": same_value_for_every_sample("4,4")}),
    # A record where nothing was called: no LPS row, a TRViz row with count 0
    dict(chrom="chr2", pos=50, end=60, trid="2-50-60-T", motifs="T", struc="<TR:2-50-60-T>",
         ref="A" + "T" * 10, alts=[],
         samples=same_value_for_every_sample((".", ".", ".", ".")),
         lps_rows={}),
    # Hemizygous genotypes of the male samples
    dict(chrom="chrX", pos=1000, end=1010, trid="X-1000-1010-AG", motifs="AG", struc="<TR:X-1000-1010-AG>",
         ref="G" + "AG" * 5, alts=["G" + "AG" * 6],
         samples={"HG001": ("0/1", "10,12", "1.0,1.0", ".,."),
                  "HG002": ("1", "12", "1.0", "."),
                  "NA001": ("1|1", "12,12", "1.0,1.0", ".,."),
                  "NA002": ("0", "10", "1.0", ".")},
         lps_rows={"AG": {"HG001": "5,6", "HG002": "6", "NA001": "6,6", "NA002": "5"}}),
]

# The TRViz rows of these records go into shards named so that sorting by name would put the second one first
TRVIZ_SHARD_NAMES_AND_RECORD_INDEXES = [("shard_1_9.parquet", [0, 1, 2, 3]),
                                        ("shard_10_12.parquet", [4, 5, 6, 7, 8, 9, 10])]

TRVIZ_SCHEMA = pa.schema([
    ("locus_id", pa.string()), ("chrom", pa.string()), ("chrom_index", pa.int64()), ("start_0based", pa.int64()),
    ("end_1based", pa.int64()), ("vcf_start_0based", pa.int64()), ("vcf_end_1based", pa.int64()),
    ("interval", pa.string()), ("vc", pa.string()), ("motifs", pa.string()), ("total_allele_number", pa.int64()),
    ("total_unique_alleles", pa.int64()), ("allele_data", pa.string()),
])


def make_vcf_line(record):
    sample_fields = [":".join([gt, al, ".", ".", ".", ".", ap, am])
                     for gt, al, ap, am in (record["samples"][sample_id] for sample_id in VCF_SAMPLE_IDS)]
    info = f"TRID={record['trid']};END={record['end']};MOTIFS={record['motifs']};STRUC={record['struc']}"
    return "\t".join([record["chrom"], str(record["pos"]), ".", record["ref"], ",".join(record["alts"]) or ".", ".",
                      ".", info, FORMAT] + sample_fields)


def make_allele_data(record):
    """Returns an allele_data string counted the way the TRViz shards count it, with simplified compositions."""
    ref_sequence = record["ref"][1:]
    alt_sequences = [alt if alt == "*" else alt[1:] for alt in record["alts"]]
    sample_fields = make_vcf_line(record).split("\t")[9:]
    sequence_counts, _ = build_seq_counts(ref_sequence, alt_sequences, sample_fields, 0)
    allele_records = []
    for sequence, count in sorted(sequence_counts.items(), key=lambda item: -item[1]):
        if sequence == "*":
            composition, skip_reason = "", "spanning_del"
        elif len(sequence) > 30:
            composition, skip_reason = "", "too_long"
        else:
            composition, skip_reason = ",".join(sequence[i:i + 2] for i in range(0, len(sequence), 2)), ""
        allele_record = f"{sequence}|{composition}|{count}|{1 if sequence == ref_sequence else 0}"
        allele_records.append(allele_record + (f"|{skip_reason}" if skip_reason else ""))
    return ";".join(allele_records)


def make_trviz_rows(record):
    rows = []
    if not record.get("in_trviz", True):
        return rows
    chrom = record["chrom"].removeprefix("chr")
    allele_data = make_allele_data(record)
    for locus_id in parse_constituent_locus_ids(record["trid"], record["struc"]):
        locus_chrom, start, end, motif = parse_trid(locus_id)
        rows.append({
            "locus_id": locus_id, "chrom": locus_chrom, "chrom_index": chrom_to_index(record["chrom"]),
            "start_0based": start, "end_1based": end, "vcf_start_0based": record["pos"],
            "vcf_end_1based": record["end"], "interval": f"{chrom}:{record['pos']}-{record['end']}",
            "vc": f"{chrom}:{record['pos']}-{record['end']}" if record["struc"].startswith("<VC") else "",
            "motifs": motif, "total_allele_number": sum(int(r.split("|")[2]) for r in allele_data.split(";")),
            "total_unique_alleles": len(allele_data.split(";")), "allele_data": allele_data,
        })
    return rows


def write_synthetic_inputs(input_dir):
    """Writes the VCF, trgt-lps table, interval metadata TSV, sample metadata and TRViz shards of RECORDS."""
    vcf_text = "".join([
        "##fileformat=VCFv4.2\n",
        "".join(f"##contig=<ID={contig},length=100000>\n" for contig in ["chr1", "chr2", "chrX"]),
        '##INFO=<ID=TRID,Number=1,Type=String,Description="Tandem repeat ID">\n',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n',
        '##INFO=<ID=MOTIFS,Number=.,Type=String,Description="Motifs">\n',
        '##INFO=<ID=STRUC,Number=1,Type=String,Description="Structure">\n',
        "".join(f'##FORMAT=<ID={key},Number=.,Type=String,Description="{key}">\n' for key in FORMAT.split(":")),
        "#" + "\t".join(["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + VCF_SAMPLE_IDS),
        "\n",
        "".join(make_vcf_line(record) + "\n" for record in RECORDS),
    ])
    vcf_path = input_dir / "test.vcf.gz"
    with open(vcf_path, "wb") as f:
        f.write(subprocess.run(["bgzip", "-c"], input=vcf_text.encode(), stdout=subprocess.PIPE, check=True).stdout)
    subprocess.run(["tabix", "-p", "vcf", str(vcf_path)], check=True)

    metadata_path = input_dir / "test.interval_metadata.tsv.gz"
    with gzip.open(metadata_path, "wt") as f, contextlib.redirect_stdout(io.StringIO()):
        f.write("trid\tlocus_id\tmotif\tinterval\tvc\n")
        for record in RECORDS:
            for metadata_row in parse_vcf_line(make_vcf_line(record)):
                f.write("\t".join(metadata_row) + "\n")

    lps_rows = [[record["trid"], motif] + [cells[sample_id] for sample_id in LPS_SAMPLE_IDS]
                for record in reversed(RECORDS) for motif, cells in record["lps_rows"].items()]
    lps_rows.append(lps_rows[-1])  # an exact repeat of an earlier row
    lps_rows.append(["1-900-910-A", "A", "1", "1", "1", "1"])  # a row whose key isn't in the interval metadata
    lps_path = input_dir / "test.lps.txt.gz"
    with gzip.open(lps_path, "wt") as f:
        f.write("\t".join(["trid", "motif"] + LPS_SAMPLE_IDS) + "\n")
        f.write("".join("\t".join(row) + "\n" for row in lps_rows))

    sample_metadata_path = input_dir / "sample_metadata.tsv"
    with open(sample_metadata_path, "w") as f:
        f.write("SampleId\tSex\tPopulation\tSubpopulation\n")
        f.write("".join(f"{sample_id}\t{sex}\t{population}\tX\n"
                        for sample_id, sex, population in SAMPLE_METADATA_ROWS))

    shards_dir = input_dir / "shards"
    shards_dir.mkdir()
    for shard_name, record_indexes in TRVIZ_SHARD_NAMES_AND_RECORD_INDEXES:
        rows = [row for i in record_indexes for row in make_trviz_rows(RECORDS[i])]
        pq.write_table(pa.Table.from_pylist(rows, schema=TRVIZ_SCHEMA), shards_dir / shard_name, row_group_size=2)

    return vcf_path, lps_path, metadata_path, sample_metadata_path, shards_dir


def read_output_rows(output_path):
    """Returns (header lines, data rows split into columns) of an output TSV."""
    with gzip.open(output_path, "rt") as f:
        lines = f.read().splitlines()
    return [line for line in lines if line.startswith("#")], [line.split("\t") for line in lines if
                                                               not line.startswith("#")]


def entries_by_code(row):
    return {entry.split("|", 1)[0]: entry for entry in row[7].split(";")}


class WritePerSampleTsvTests(unittest.TestCase):
    """Runs the whole writer on the synthetic inputs once, for all chromosomes and for one region."""

    @classmethod
    def setUpClass(cls):
        cls.temp_dir = tempfile.TemporaryDirectory()
        temp_dir = Path(cls.temp_dir.name)
        (temp_dir / "inputs").mkdir()
        cls.inputs = write_synthetic_inputs(temp_dir / "inputs")
        cls.output_path = temp_dir / "outputs" / "per_sample.tsv.gz"
        cls.region_output_path = temp_dir / "outputs" / "per_sample.region.tsv.gz"
        with contextlib.redirect_stdout(io.StringIO()):
            cls.counts_by_chrom = write_per_sample_tsv(*cls.inputs, cls.output_path, n_processes=1,
                                                       expected_sample_count=4)
            cls.region_counts_by_chrom = write_per_sample_tsv(*cls.inputs, cls.region_output_path,
                                                              regions=["chr1:250-450"], n_processes=1,
                                                              expected_sample_count=4)
        cls.header_lines, cls.rows = read_output_rows(cls.output_path)
        cls.rows_by_locus_id_and_interval = {(row[3], row[4]): row for row in cls.rows}
        cls.row_index_path = get_row_index_path(cls.output_path)

    @classmethod
    def tearDownClass(cls):
        cls.temp_dir.cleanup()

    def test_header_lines(self):
        self.assertEqual(self.header_lines, [
            "##HPRC256_sample_ids_in_code_order=HG001,HG002,NA001,NA002",
            "##source_vcf=test.vcf.gz",
            "##source_lps_table=test.lps.txt.gz",
            f"##source_trviz_parquet_shards={TRVIZ_PARQUET_SHARDS_URL}",
            "##per_sample_entry_fields=code|population|sex|lps|total_length|allele_sequence_row_ids|purity|methylation",
            "#chrom\tstart_0based\tend_1based\tLocusId\tinterval\tvc\ttrid\tper_sample_entries\tunique_alleles",
        ])

    def test_rows_and_their_order(self):
        self.assertEqual([row[:7] for row in self.rows], [
            ["1", "100", "112", "1-100-112-AT", "1:100-112", "", "1-100-112-AT"],
            ["1", "200", "230", "1-205-215-CAG", "1:200-230", "1:200-230", "VC:1:200-230"],
            ["1", "200", "230", "1-215-230-AT", "1:200-230", "1:200-230", "VC:1:200-230"],
            ["1", "205", "215", "1-205-215-CAG", "1:205-215", "", "1-205-215-CAG"],
            ["1", "300", "320", "1-300-320-GGC", "1:300-320", "", "1-300-320-GGC"],
            ["1", "400", "410", "1-400-410-A", "1:400-410", "", "1-400-410-A"],
            ["1", "500", "520", "1-500-510-AC", "1:500-520", "1:500-520", "VC:1:500-520"],
            ["1", "500", "520", "1-510-520-TTG", "1:500-520", "1:500-520", "VC:1:500-520"],
            ["1", "600", "640", "1-600-612-AAAC", "1:600-640", "1:600-640", "VC:1:600-640"],
            ["1", "600", "612", "1-600-612-AAAC", "1:600-612", "", "1-600-612-AAAC"],
            ["2", "50", "60", "2-50-60-T", "2:50-60", "", "2-50-60-T"],
            ["X", "1000", "1010", "X-1000-1010-AG", "X:1000-1010", "", "X-1000-1010-AG"],
        ])

    def test_counts(self):
        self.assertEqual(sum(counts["records"] for counts in self.counts_by_chrom.values()), len(RECORDS))
        self.assertEqual(self.counts_by_chrom["1"]["records_without_trviz_rows"], 1)
        self.assertEqual(self.counts_by_chrom["1"]["records_joined_with_trviz_rows"], 8)
        self.assertEqual(self.counts_by_chrom["1"]["duplicate_locus_id_and_interval_pairs_dropped"], 1)
        self.assertEqual(self.counts_by_chrom["1"]["lps_rows_skipped_because_they_repeat_an_earlier_row_exactly"], 1)
        self.assertEqual(
            self.counts_by_chrom["1"]["lps_rows_skipped_because_their_key_is_not_in_the_interval_metadata"], 1)

    def test_diploid_no_call_partial_and_homozygous_entries(self):
        row = self.rows_by_locus_id_and_interval[("1-100-112-AT", "1:100-112")]
        self.assertEqual(row[7], ";".join([
            "00|AFR|XX|7,7|7,7|0,0|7/1.0,7/0.9|",
            "01|EUR|XY|.|.|.||",
            "02|EAS|XX|.,5|.,5|.,2|5/0.9|5/0.3",
            "03|SAS|XY|6,7|6,7|1,0|6/0.96,7/0.88|6/0.1,7/0.2",
        ]))
        self.assertEqual(row[8], make_allele_data(RECORDS[0]))
        self.assertEqual([allele_record.split("|")[0] for allele_record in row[8].split(";")],
                         ["AT" * 7, "AT" * 6, "AT" * 5])

    def test_variation_cluster_with_two_motifs(self):
        # LPS cells come from each motif's row, total lengths use each LocusId's motif, and a record with more than
        # one motif has no purity or methylation values
        cag_row = self.rows_by_locus_id_and_interval[("1-205-215-CAG", "1:200-230")]
        at_row = self.rows_by_locus_id_and_interval[("1-215-230-AT", "1:200-230")]
        self.assertEqual(cag_row[7], "00|AFR|XX|3,3|10,10|0,0||;01|EUR|XY|4|10|1||;02|EAS|XX|3,4|.,10|2,1||;"
                                     "03|SAS|XY|.|.|.||")
        self.assertEqual(at_row[7], "00|AFR|XX|7,7|15,15|0,0||;01|EUR|XY|9|16|1||;02|EAS|XX|.,8|.,16|2,1||;"
                                    "03|SAS|XY|.|.|.||")
        # The REF and the ALT with the same sequence share row 0; the too_long ALT is row 1 and "*" is row 2
        self.assertEqual(cag_row[8], make_allele_data(RECORDS[1]))
        self.assertEqual([allele_record.split("|")[2:] for allele_record in cag_row[8].split(";")],
                         [["2", "1"], ["2", "0", "too_long"], ["1", "0", "spanning_del"]])

    def test_record_with_the_smaller_trid_is_kept(self):
        row = self.rows_by_locus_id_and_interval[("1-300-320-GGC", "1:300-320")]
        self.assertEqual(row[6], "1-300-320-GGC")
        # The kept record is a single-locus record of a LocusId that the dropped variation cluster record covers, so
        # its total_length is empty
        self.assertEqual(entries_by_code(row)["00"], "00|AFR|XX|7,8||0,1|7/1.0,8/0.8|")

    def test_locus_id_with_lps_row_but_no_trviz_row(self):
        row = self.rows_by_locus_id_and_interval[("1-400-410-A", "1:400-410")]
        self.assertEqual(entries_by_code(row)["00"], "00|AFR|XX|10,11|10,11||10/1.0,11/1.0|")
        self.assertEqual(row[8], "")

    def test_locus_id_with_trviz_row_but_no_lps_row(self):
        ac_row = self.rows_by_locus_id_and_interval[("1-500-510-AC", "1:500-520")]
        ttg_row = self.rows_by_locus_id_and_interval[("1-510-520-TTG", "1:500-520")]
        self.assertEqual(entries_by_code(ac_row)["00"], "00|AFR|XX|10,11|10,11|0,1|10/0.8,11/0.7|10/0.5,11/0.6")
        # No LPS row, no total length (the interval metadata doesn't attach this LocusId to the record), and no purity,
        # since the purity script writes rows only for LocusIds ending in -{motif}
        self.assertEqual(entries_by_code(ttg_row)["00"], "00|AFR|XX|||0,1||")
        self.assertEqual(entries_by_code(ttg_row)["03"], "03|SAS|XY|||0,0||")

    def test_record_where_nothing_was_called(self):
        row = self.rows_by_locus_id_and_interval[("2-50-60-T", "2:50-60")]
        self.assertEqual(row[7], "00|AFR|XX|||.||;01|EUR|XY|||.||;02|EAS|XX|||.||;03|SAS|XY|||.||")
        self.assertEqual(row[8], "TTTTTTTTTT|TT,TT,TT,TT,TT|0|1")

    def test_total_length_is_empty_for_a_single_locus_record_of_a_locus_that_a_variation_cluster_covers(self):
        row = self.rows_by_locus_id_and_interval[("1-205-215-CAG", "1:205-215")]
        self.assertEqual(row[7], ";".join(f"{code}|{population}|{sex}|3,4||0,1|3/1.0,4/1.0|" for code, population, sex
                                          in [("00", "AFR", "XX"), ("01", "EUR", "XY"), ("02", "EAS", "XX"),
                                              ("03", "SAS", "XY")]))
        # This row and the 1-300-320-GGC row of test_record_with_the_smaller_trid_is_kept
        self.assertEqual(self.counts_by_chrom["1"][
            "rows_without_total_length_because_a_variation_cluster_record_covers_the_locus"], 2)
        # A variation cluster record where nothing was called isn't in the interval metadata, so the single-locus
        # record of its LocusId keeps its total_length
        row = self.rows_by_locus_id_and_interval[("1-600-612-AAAC", "1:600-612")]
        self.assertEqual(entries_by_code(row)["00"], "00|AFR|XX|4,4|4,4|0,0|4/1.0,4/1.0|")

    def test_total_length_is_empty_when_the_interval_metadata_does_not_attach_the_locus_to_the_record(self):
        # Nothing was called in this variation cluster record, so the interval metadata leaves it out. Also counted:
        # the TTG LocusId of VC:1:500-520 and the record of chromosome 2 where nothing was called.
        row = self.rows_by_locus_id_and_interval[("1-600-612-AAAC", "1:600-640")]
        self.assertEqual(row[7], "00|AFR|XX|||.||;01|EUR|XY|||.||;02|EAS|XX|||.||;03|SAS|XY|||.||")
        self.assertEqual(row[8], make_allele_data(RECORDS[7]))
        name = "rows_without_total_length_because_the_interval_metadata_does_not_attach_the_locus"
        self.assertEqual(self.counts_by_chrom["1"][name], 2)
        self.assertEqual(self.counts_by_chrom["2"][name], 1)

    def test_hemizygous_entries(self):
        row = self.rows_by_locus_id_and_interval[("X-1000-1010-AG", "X:1000-1010")]
        self.assertEqual(row[7], "00|AFR|XX|5,6|5,6|1,0|5/1.0,6/1.0|;01|EUR|XY|6|6|0|6/1.0|;"
                                 "02|EAS|XX|6,6|6,6|0,0|6/1.0,6/1.0|;03|SAS|XY|5|5|1|5/1.0|")

    def test_region(self):
        _, region_rows = read_output_rows(self.region_output_path)
        self.assertEqual([row[3] for row in region_rows], ["1-300-320-GGC", "1-400-410-A"])
        self.assertEqual(list(self.region_counts_by_chrom), ["1"])
        self.assertEqual(region_rows, [self.rows_by_locus_id_and_interval[(row[3], row[4])] for row in region_rows])

    def test_reading_rows_through_the_row_index(self):
        # A tabix query at the LocusId's first base, then each row's gzip member read from the data file
        output = subprocess.run(["tabix", str(self.row_index_path), "1:206-206"], capture_output=True, text=True,
                                check=True).stdout
        row_index_rows = [line.split("\t") for line in output.splitlines()]
        self.assertEqual([row_index_row[:5] for row_index_row in row_index_rows],
                         [["1", "205", "215", "1-205-215-CAG", "1:200-230"],
                          ["1", "205", "215", "1-205-215-CAG", "1:205-215"]])
        with open(self.output_path, "rb") as data_file:
            for row_index_row in row_index_rows:
                data_file.seek(int(row_index_row[5]))
                row_text = gzip.decompress(data_file.read(int(row_index_row[6]))).decode()
                self.assertEqual(row_text,
                                 "\t".join(self.rows_by_locus_id_and_interval[tuple(row_index_row[3:5])]) + "\n")

    def test_row_index_lists_every_row_and_the_gzip_members_are_contiguous(self):
        with gzip.open(self.row_index_path, "rt") as f:
            lines = f.read().splitlines()
        self.assertEqual([line for line in lines if line.startswith("#")], [
            "##HPRC256_sample_ids_in_code_order=HG001,HG002,NA001,NA002",
            "##data_file=per_sample.tsv.gz",
            "#chrom\tlocus_start_0based\tlocus_end_1based\tLocusId\tinterval\trow_byte_offset\t"
            "row_compressed_byte_length",
        ])
        row_index_rows = [line.split("\t") for line in lines if not line.startswith("#")]

        # Sorted by chromosome, then the LocusId's own start and end, LocusId and interval
        sort_keys = [(["1", "2", "X"].index(chrom), int(start), int(end), locus_id, interval)
                     for chrom, start, end, locus_id, interval, _, _ in row_index_rows]
        self.assertEqual(sort_keys, sorted(sort_keys))
        for _, start, end, locus_id, _, _, _ in row_index_rows:
            self.assertEqual([start, end], locus_id.split("-")[1:3])

        # In data file order: the header's member, then each row's member right after the previous one, in row order
        data_file_bytes = self.output_path.read_bytes()
        members = sorted((int(offset), int(length), locus_id, interval)
                         for _, _, _, locus_id, interval, offset, length in row_index_rows)
        self.assertEqual([(locus_id, interval) for _, _, locus_id, interval in members],
                         [(row[3], row[4]) for row in self.rows])
        self.assertEqual(gzip.decompress(data_file_bytes[:members[0][0]]).decode(),
                         "".join(line + "\n" for line in self.header_lines))
        for (offset, length, _, _), (next_offset, _, _, _) in zip(members, members[1:]):
            self.assertEqual(offset + length, next_offset)
        self.assertEqual(members[-1][0] + members[-1][1], len(data_file_bytes))


class ComputeAlleleSequenceRowIdsTests(unittest.TestCase):

    # REF, ALT1 and ALT3 have different sequences; ALT2 has REF's sequence; ALT4 is a spanning deletion
    ALLELE_SEQUENCES = ["CAGCAG", "CAGCAGCAG", "CAGCAG", "CAG", "*"]

    def test_diploid_hemizygous_no_call_partial_and_spanning_deletion(self):
        genotypes = ["0/1", "1|0", "3", ".", "./.", "./4", "2/0"]
        unique_alleles = "CAGCAG|CAG,CAG|4|1;CAGCAGCAG|CAG,CAG,CAG|2|0;CAG|CAG|1|0;*||1|0|spanning_del"
        self.assertEqual(compute_allele_sequence_row_ids(genotypes, self.ALLELE_SEQUENCES, unique_alleles),
                         ["0,1", "1,0", "2", ".", ".", ".,3", "0,0"])

    def test_count_that_differs_from_the_genotypes_raises(self):
        with self.assertRaisesRegex(ValueError, "differ from the counts"):
            compute_allele_sequence_row_ids(["0/1"], self.ALLELE_SEQUENCES, "CAGCAG||2|1;CAGCAGCAG||1|0")

    def test_sequence_missing_from_unique_alleles_raises(self):
        with self.assertRaisesRegex(ValueError, "isn't in unique_alleles"):
            compute_allele_sequence_row_ids(["0/3"], self.ALLELE_SEQUENCES, "CAGCAG||1|1;CAGCAGCAG||0|0")


class BuildSampleTableTests(unittest.TestCase):

    METADATA = {"HG001": ("AFR", "female"), "HG002": ("EUR", "male"), "NA001": ("EAS", "female")}

    def test_codes_follow_sorted_sample_ids(self):
        self.assertEqual(build_sample_table(["NA001", "HG002", "HG001"], ["HG001", "NA001", "HG002"],
                                            self.METADATA, 3),
                         [("00", "HG001", "AFR", "XX"), ("01", "HG002", "EUR", "XY"), ("02", "NA001", "EAS", "XX")])

    def test_problems_raise(self):
        with self.assertRaisesRegex(ValueError, "different sample ids"):
            build_sample_table(["HG001", "HG002"], ["HG001", "NA001"], self.METADATA, 2)
        with self.assertRaisesRegex(ValueError, "Expected 3 samples"):
            build_sample_table(["HG001", "HG002"], ["HG001", "HG002"], self.METADATA, 3)
        with self.assertRaisesRegex(ValueError, "missing from the sample metadata"):
            build_sample_table(["HG001", "HG003"], ["HG001", "HG003"], self.METADATA, 2)
        with self.assertRaisesRegex(ValueError, "population"):
            build_sample_table(["HG001"], ["HG001"], {"HG001": ("EUR,AFR", "female")}, 1)
        with self.assertRaisesRegex(ValueError, "sex"):
            build_sample_table(["HG001"], ["HG001"], {"HG001": ("EUR", "unknown")}, 1)


class ParseRegionsTests(unittest.TestCase):

    def test_overlapping_regions_are_merged_and_chr_is_dropped(self):
        self.assertEqual(parse_regions(["chr4:100-200", "4:150-300", "4:1,000-2,000", "X:5-6"]),
                         {"4": [(100, 300), (1000, 2000)], "X": [(5, 6)]})

    def test_malformed_region_raises(self):
        with self.assertRaises(ValueError):
            parse_regions(["4:200-100"])
        with self.assertRaises(ValueError):
            parse_regions(["4-100-200"])


def make_record(pos, end, trid, struc):
    return {"chrom": "1", "pos": pos, "end": end, "trid": trid, "struc": struc}


class JoinVcfRecordsWithTrvizRowsTests(unittest.TestCase):

    def test_variation_cluster_record_joins_through_struc(self):
        records = [make_record(10, 50, "VC:1:10-50", "<VC:1-12-20-AC,HTT,1-30-50-CAG>"),
                   make_record(60, 70, "1-60-70-A", "<TR:1-60-70-A>")]
        trviz_rows = [("1-12-20-AC", 10, 50, "a"), ("1-30-50-CAG", 10, 50, "b")]
        counts = collections.Counter()
        joined = list(join_vcf_records_with_trviz_rows(records, iter(trviz_rows), counts))
        self.assertEqual([allele_data for _, allele_data in joined], [{"1-12-20-AC": "a", "1-30-50-CAG": "b"}, {}])
        self.assertEqual(counts, {"records_joined_with_trviz_rows": 1, "records_without_trviz_rows": 1})

    def test_records_with_the_same_position_and_end_each_get_their_own_rows(self):
        records = [make_record(10, 50, "1-10-50-A", "<TR:1-10-50-A>"),
                   make_record(10, 50, "VC:1:10-50", "<VC:1-10-50-A>")]
        trviz_rows = [("1-10-50-A", 10, 50, "first"), ("1-10-50-A", 10, 50, "second")]
        joined = list(join_vcf_records_with_trviz_rows(records, iter(trviz_rows), collections.Counter()))
        self.assertEqual([allele_data for _, allele_data in joined], [{"1-10-50-A": "first"},
                                                                      {"1-10-50-A": "second"}])

    def test_trviz_row_that_matches_no_record_raises(self):
        records = [make_record(60, 70, "1-60-70-A", "<TR:1-60-70-A>")]
        with self.assertRaisesRegex(ValueError, "matches no VCF record"):
            list(join_vcf_records_with_trviz_rows(records, iter([("1-10-20-A", 10, 20, "a")]),
                                                  collections.Counter()))
        with self.assertRaisesRegex(ValueError, "matches no VCF record"):
            list(join_vcf_records_with_trviz_rows(records, iter([("1-60-70-A", 60, 70, "a"),
                                                                 ("1-80-90-A", 80, 90, "b")]),
                                                  collections.Counter()))

    def test_partial_match_raises(self):
        records = [make_record(10, 50, "VC:1:10-50", "<VC:1-12-20-AC,1-30-50-CAG>")]
        with self.assertRaisesRegex(ValueError, "out of sync"):
            list(join_vcf_records_with_trviz_rows(records, iter([("1-12-20-AC", 10, 50, "a")]),
                                                  collections.Counter()))


class GroupRecordsByPositionTests(unittest.TestCase):

    def test_groups_and_sort_check(self):
        joined = [({"pos": 1}, {}), ({"pos": 1}, {}), ({"pos": 5}, {})]
        self.assertEqual([len(group) for group in group_records_by_position(joined)], [2, 1])
        with self.assertRaisesRegex(ValueError, "not sorted"):
            list(group_records_by_position([({"pos": 5}, {}), ({"pos": 1}, {})]))


class IndexLpsRowsByTridAndMotifTests(unittest.TestCase):

    def test_two_different_rows_for_one_key_raise(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            lps_path = Path(temp_dir) / "lps.tsv"
            lps_path.write_text("trid\tmotif\tS1\n1-1-5-A\tA\t4\n1-1-5-A\tA\t5\n")
            metadata = {("1-1-5-A", "A"): ("1:1-5", "", ["1-1-5-A"])}
            with self.assertRaisesRegex(ValueError, "two different rows"):
                index_lps_rows_by_trid_and_motif(lps_path, metadata, set(), collections.Counter())

    def test_offsets_and_skipped_rows(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            lps_path = Path(temp_dir) / "lps.tsv"
            lps_path.write_text("trid\tmotif\tS1\n1-1-5-A\tA\t4\n1-9-15-C\tC\t2\n1-1-5-A\tA\t4\n1-20-30-G\tG\t3\n")
            metadata = {("1-1-5-A", "A"): ("1:1-5", "", ["1-1-5-A"]), ("1-20-30-G", "G"): ("1:20-30", "", [])}
            counts = collections.Counter()
            offsets = index_lps_rows_by_trid_and_motif(lps_path, metadata, {("1-20-30-G", "G")}, counts)
            self.assertEqual(offsets, {("1-1-5-A", "A"): len("trid\tmotif\tS1\n")})
            self.assertEqual(counts, {
                "lps_rows_skipped_because_their_key_is_not_in_the_interval_metadata": 1,
                "lps_rows_skipped_because_they_repeat_an_earlier_row_exactly": 1,
                "lps_rows_skipped_because_their_key_matches_more_than_one_vcf_record": 1,
            })


class SplitTableByChromosomeOfTridTests(unittest.TestCase):

    def test_rows_go_to_their_chromosome_and_a_repeated_header_is_dropped_without_being_counted(self):
        # The repeated header is dropped, the gene-named TRID is the one unparseable row, and the chrX row is dropped
        # because chromosome X isn't requested
        with tempfile.TemporaryDirectory() as temp_dir:
            table_path = Path(temp_dir) / "table.txt.gz"
            with gzip.open(table_path, "wt") as f:
                f.write("trid\tmotif\tS1\n1-1-5-A\tA\t4\ntrid\tmotif\tS1\nHTT\tCAG\t9\nVC:2:10-20\tAC\t3\n"
                        "X-1-5-A\tA\t2\n")
            header, paths, rows_with_unparseable_trid = split_table_by_chromosome_of_trid(
                table_path, ["1", "2"], Path(temp_dir), "table")
            self.assertEqual(header, "trid\tmotif\tS1")
            self.assertEqual(paths["1"].read_text(), "trid\tmotif\tS1\n1-1-5-A\tA\t4\n")
            self.assertEqual(paths["2"].read_text(), "trid\tmotif\tS1\nVC:2:10-20\tAC\t3\n")
            self.assertEqual(rows_with_unparseable_trid, 1)


class TemporaryFilesTests(unittest.TestCase):

    def test_split_files_and_chunks_are_deleted_once_read(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            temp_dir = Path(temp_dir)
            (temp_dir / "inputs").mkdir()
            vcf_path, lps_path, metadata_path, _, shards_dir = write_synthetic_inputs(temp_dir / "inputs")
            _, lps_paths, _ = split_table_by_chromosome_of_trid(lps_path, ["X"], temp_dir, "lps_table")
            _, metadata_paths, _ = split_table_by_chromosome_of_trid(metadata_path, ["X"], temp_dir,
                                                                     "interval_metadata")
            samples = build_sample_table(VCF_SAMPLE_IDS, LPS_SAMPLE_IDS, {
                sample_id: (population, sex) for sample_id, sex, population in SAMPLE_METADATA_ROWS}, 4)
            data_chunk_paths = {"X": temp_dir / "rows.X.gzip_members"}
            row_index_chunk_paths = {"X": temp_dir / "row_index.X.tsv"}
            with contextlib.redirect_stdout(io.StringIO()):
                write_rows_of_chromosome_to_gzip_members(
                    "X", vcf_path, lps_paths["X"], metadata_paths["X"], set(),
                    list_trviz_parquet_shards_in_record_order(shards_dir), samples, [], data_chunk_paths["X"],
                    row_index_chunk_paths["X"])
            self.assertFalse(lps_paths["X"].exists())
            self.assertFalse(metadata_paths["X"].exists())

            concatenate_chunks_into_data_file_and_row_index(
                "#header\n", "#row index header\n", ["X"], data_chunk_paths, row_index_chunk_paths,
                temp_dir / "out.tsv.gz", temp_dir / "out.row_offsets.tsv.gz")
            self.assertFalse(data_chunk_paths["X"].exists())
            self.assertFalse(row_index_chunk_paths["X"].exists())
            with gzip.open(temp_dir / "out.tsv.gz", "rt") as f:
                self.assertEqual([line.split("\t")[3] for line in f.read().splitlines()[1:]], ["X-1000-1010-AG"])


if __name__ == "__main__":
    unittest.main()
