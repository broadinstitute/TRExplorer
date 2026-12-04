"""Write the population and sex of each Asm305 genome, for the Population and Sex dropdowns of the locus page's Asm305
charts.

Sex comes from the assembly metadata, which has it for every genome. Population is one of the 5 superpopulations that
HPRC256 uses (AFR, AMR, EAS, EUR, SAS) or MID (Middle Eastern, used only by Asm305):

  1. from the sample metadata that HPRC256's per-sample table was built from (--hprc256-sample-metadata-tsv), when it
     lists the genome. This covers the 205 HPRC256 samples and 44 more genomes, e.g. HG002, HG005 and CHM1_CHM13.
  2. otherwise from the assembly metadata's population column, through POPULATION_BY_ASSEMBLY_METADATA_POPULATION
     (e.g. "MiddleEast" for the APR genomes and KSA001).

The script stops when a genome gets no population, or when the two metadata files give it different sexes.

Output: a TSV with the columns sample_id, population, sex ("female" or "male") and population_source, one row per
genome, in the order of the genotype TSVs manifest.

Usage:
    python3 write_Asm305_genome_population_and_sex_table.py \
        --assembly-metadata-tsv ~/code/str-truth-set-v2/filter_vcfs_v2/all_assemblies_v2.321_samples.tsv
"""

import argparse
import collections
import csv
from pathlib import Path

from combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus import (
    POPULATIONS, read_sample_ids_and_genotype_tsvs_from_manifest)

SCRIPT_DIR = Path(__file__).resolve().parent

# The population of a genome that the HPRC256 sample metadata doesn't list, by the value of the assembly metadata's
# population column
POPULATION_BY_ASSEMBLY_METADATA_POPULATION = {
    "MiddleEast": "MID",
    "EastAsia": "EAS",
    "SouthAsia": "SAS",
}

OUTPUT_COLUMNS = ["sample_id", "population", "sex", "population_source"]


def read_tsv_rows_by_column_value(tsv_path, key_column):
    """Returns {row[key_column]: row} for the rows of a TSV with a header line.

    Raises:
        ValueError: if the TSV has no key_column, or two rows share a key.
    """
    with open(tsv_path, newline="") as tsv_file:
        reader = csv.DictReader(tsv_file, delimiter="\t")
        if key_column not in (reader.fieldnames or []):
            raise ValueError(f"{tsv_path} has no {key_column} column")
        rows_by_key = {}
        for row in reader:
            if row[key_column] in rows_by_key:
                raise ValueError(f"{tsv_path} lists {row[key_column]} more than once")
            rows_by_key[row[key_column]] = row
    return rows_by_key


def choose_population_and_sex(sample_id, hprc256_sample_metadata_row, assembly_metadata_row):
    """Returns the (population, sex, population_source) of one genome.

    Args:
        sample_id (str): the genome's sample id, e.g. "HG00438"
        hprc256_sample_metadata_row (dict): the genome's row of the HPRC256 sample metadata (columns SampleId,
            Population, Sex, ...), or None when that file doesn't list it
        assembly_metadata_row (dict): the genome's row of the assembly metadata (columns sample_id, population,
            sex, ...)

    Returns:
        tuple: (population, sex, population_source), e.g. ("EAS", "female", "HPRC256 sample metadata")

    Raises:
        ValueError: if the genome gets no population from either file, or the two files give different sexes
    """
    sex = assembly_metadata_row["sex"]
    if sex not in ("female", "male"):
        raise ValueError(f"{sample_id} has the sex '{sex}' in the assembly metadata")
    if hprc256_sample_metadata_row is not None:
        if hprc256_sample_metadata_row["Sex"] != sex:
            raise ValueError(f"{sample_id} is {hprc256_sample_metadata_row['Sex']} in the HPRC256 sample metadata but "
                             f"{sex} in the assembly metadata")
        population = hprc256_sample_metadata_row["Population"]
        population_source = "HPRC256 sample metadata"
    else:
        assembly_metadata_population = assembly_metadata_row["population"]
        population = POPULATION_BY_ASSEMBLY_METADATA_POPULATION.get(assembly_metadata_population)
        population_source = f"assembly metadata population '{assembly_metadata_population}'"
    if population not in POPULATIONS:
        raise ValueError(f"{sample_id} gets no population: '{population}' from the {population_source}")
    return population, sex, population_source


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genotype-tsvs-manifest", type=Path, default=SCRIPT_DIR / "Asm305_genotype_tsvs.tsv",
                        help="TSV with the columns sample_id and genotype_tsv, one row per Asm305 genome")
    parser.add_argument("--hprc256-sample-metadata-tsv", type=Path,
                        default=SCRIPT_DIR.parent / "hprc-lps_2026-05-19" / "1kGP_metadata.tsv",
                        help="the sample metadata HPRC256's per-sample table was built from, with the columns "
                             "SampleId, Population and Sex")
    parser.add_argument("--assembly-metadata-tsv", type=Path, required=True,
                        help="str-truth-set-v2's assembly metadata (filter_vcfs_v2/all_assemblies_v2.321_samples.tsv), "
                             "with the columns sample_id, population and sex")
    parser.add_argument("--output-tsv", type=Path, default=SCRIPT_DIR / "Asm305_genome_population_and_sex.tsv")
    args = parser.parse_args()

    sample_ids = [sample_id for sample_id, _ in read_sample_ids_and_genotype_tsvs_from_manifest(
        args.genotype_tsvs_manifest)]
    hprc256_sample_metadata_rows = read_tsv_rows_by_column_value(args.hprc256_sample_metadata_tsv, "SampleId")
    assembly_metadata_rows = read_tsv_rows_by_column_value(args.assembly_metadata_tsv, "sample_id")
    missing_sample_ids = [sample_id for sample_id in sample_ids if sample_id not in assembly_metadata_rows]
    if missing_sample_ids:
        raise ValueError(f"{args.assembly_metadata_tsv} doesn't list {missing_sample_ids}")

    output_rows = []
    for sample_id in sample_ids:
        population, sex, population_source = choose_population_and_sex(
            sample_id, hprc256_sample_metadata_rows.get(sample_id), assembly_metadata_rows[sample_id])
        output_rows.append([sample_id, population, sex, population_source])

    with open(args.output_tsv, "w") as output_file:
        output_file.write("\t".join(OUTPUT_COLUMNS) + "\n")
        for output_row in output_rows:
            output_file.write("\t".join(output_row) + "\n")

    print(f"Wrote {len(output_rows)} genomes to {args.output_tsv}")
    print("By population and sex:")
    for (population, sex), count in sorted(collections.Counter((row[1], row[2]) for row in output_rows).items()):
        print(f"  {population} {sex}: {count}")
    print("By population source:")
    for population_source, count in collections.Counter(row[3] for row in output_rows).most_common():
        print(f"  {count:4d}  {population_source}")


if __name__ == "__main__":
    main()
