"""Step 4 of the tissue expression pipeline (see README.md): lists the released GRCh38 human tissue total RNA-seq
experiments on the ENCODE portal and, for every biological replicate of each, its files on GENCODE v29: the RSEM
transcript quantifications (the TPM table; RSEM, as GTEx uses, rather than the experiment's kallisto table) and the plus
and minus strand signal of unique reads (or, for an experiment that has only that, the unstranded signal of unique
reads, which is then marked). Files pooled over replicates are not used.

Writes ENCODE_total_RNA_seq_tissue_files_manifest.tsv: one line per replicate, with the experiment, its tissue, life
stage and tissue group (tissue name plus embryonic or postnatal), the replicate's donor, the portal's error-level
quality warnings of the experiment, and for each file its accession, its address in ENCODE's public Amazon bucket, its
size and its md5. All these files are open access. The last columns come from the STAR quality metric of the
replicate's genome alignments file (its accession is listed): the run type (single-ended or paired-ended), the number
of uniquely mapped reads, and the mate read length (STAR's average input read length, halved for paired-end runs). Step
6 uses them to turn the signal files, which are in reads per million uniquely mapped reads, into TPM.

Usage:
    python3 select_encode_total_rna_seq_tissue_files.py
"""

import argparse
import collections
import sys
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "columns_from_EncodeV4"))
from download_encode4_source_files import query_encode_portal  # noqa: E402

from transcripts_spanning_loci_utils import ENCODE_TOTAL_RNA_SOURCE, format_number_for_tsv, \
    read_tissue_to_tissue_category_tsv  # noqa: E402

EXPERIMENT_FILTERS = [
    ("type", "Experiment"), ("assay_title", "total RNA-seq"), ("biosample_ontology.classification", "tissue"),
    ("replicates.library.biosample.donor.organism.scientific_name", "Homo sapiens"), ("status", "released"),
    ("assembly", "GRCh38"),
]
EXPERIMENT_FIELDS = [
    "accession", "biosample_ontology.term_name", "replicates.biological_replicate_number",
    "replicates.technical_replicate_number",
    "replicates.library.biosample.life_stage", "replicates.library.biosample.donor.accession", "audit.ERROR.category",
]
FILE_FILTERS = [
    ("type", "File"), ("assay_title", "total RNA-seq"), ("biosample_ontology.classification", "tissue"),
    ("status", "released"), ("assembly", "GRCh38"), ("genome_annotation", "V29"),
    ("output_type", "transcript quantifications"), ("output_type", "plus strand signal of unique reads"),
    ("output_type", "minus strand signal of unique reads"), ("output_type", "signal of unique reads"),
    ("output_type", "alignments"),
]
FILE_FIELDS = [
    "accession", "dataset", "output_type", "technical_replicates", "file_size", "md5sum", "cloud_metadata.url",
    "analysis_step_version.analysis_step.name", "mapped_run_type", "quality_metrics.@type",
    "quality_metrics.Uniquely mapped reads number", "quality_metrics.Average input read length",
]
STAR_QUALITY_METRIC_TYPE = "StarQualityMetric"
RSEM_STEP_NAME_PREFIX = "bulk-rna-seq-rsem-quantification-step"

# The manifest's file kinds, by ENCODE output type
FILE_KIND_BY_OUTPUT_TYPE = {
    "transcript quantifications": "tpm_table",
    "plus strand signal of unique reads": "plus_strand_signal",
    "minus strand signal of unique reads": "minus_strand_signal",
    "signal of unique reads": "unstranded_signal",
    "alignments": "alignments",
}
FILE_KINDS = ["tpm_table", "plus_strand_signal", "minus_strand_signal", "unstranded_signal"]

MANIFEST_COLUMNS = [
    "experiment", "tissue", "life_stage", "tissue_group", "replicate", "donor", "experiment_quality_errors",
    "has_only_unstranded_signal",
] + [f"{kind}_{field}" for kind in FILE_KINDS for field in ("accession", "url", "size", "md5")] + [
    "alignments_accession", "run_type", "uniquely_mapped_reads", "mate_read_length"]


def get_star_numbers_of_alignments_file(alignments_file):
    """Returns (run type, uniquely mapped reads, mate read length) of a genome alignments file, from its STAR quality
    metric: the read length is STAR's average input read length, halved for a paired-end run, since STAR counts both
    mates of a pair as one input read."""
    [star_metric] = [q for q in alignments_file.get("quality_metrics", []) if STAR_QUALITY_METRIC_TYPE in q["@type"]]
    run_type = alignments_file["mapped_run_type"]
    if run_type not in ("single-ended", "paired-ended"):
        raise ValueError(f"{alignments_file['accession']} has an unexpected run type: {run_type}")
    input_read_length = star_metric["Average input read length"]
    mate_read_length = input_read_length / 2 if run_type == "paired-ended" else input_read_length
    return run_type, int(star_metric["Uniquely mapped reads number"]), mate_read_length


def build_search_path(filters, fields):
    """Returns the portal search path for these (name, value) filters and fields, listing every result."""
    return "/search/?" + urllib.parse.urlencode(filters + [("limit", "all")] + [("field", f) for f in fields])


def get_tissue_group(tissue, life_stages):
    """Returns the tissue group of a tissue name and its replicates' life stages: embryonic when every replicate is
    embryonic, postnatal when none is, eg. "heart left ventricle (postnatal)". Raises on a mix."""
    if life_stages == {"embryonic"}:
        return f"{tissue} (embryonic)"
    if "embryonic" in life_stages:
        raise ValueError(f"{tissue}: replicates mix embryonic and postnatal life stages {sorted(life_stages)}")
    return f"{tissue} (postnatal)"


def select_files_of_each_replicate(experiment, files):
    """Picks one file of each kind for each replicate of an experiment. A replicate is one technical replicate of one
    biological replicate, named as ENCODE does (eg. "1_2" for technical replicate 2 of biological replicate 1); most
    experiments have one technical replicate per biological replicate.

    Args:
        experiment (dict): the experiment, as the portal's search returns it with EXPERIMENT_FIELDS.
        files (list): the experiment's files, as the portal's search returns them with FILE_FIELDS.

    Returns:
        list: one manifest row (a dict with MANIFEST_COLUMNS keys) per replicate, by replicate name.
    """
    files_by_replicate_and_kind = collections.defaultdict(list)
    for f in files:
        if len(f.get("technical_replicates", [])) != 1:
            continue  # pooled over replicates
        kind = FILE_KIND_BY_OUTPUT_TYPE[f["output_type"]]
        if kind == "tpm_table" and not f.get("analysis_step_version", {}).get("analysis_step", {}).get(
                "name", "").startswith(RSEM_STEP_NAME_PREFIX):
            continue  # the kallisto table
        files_by_replicate_and_kind[(f["technical_replicates"][0], kind)].append(f)

    replicates = {}
    for replicate in experiment["replicates"]:
        biosample = replicate["library"]["biosample"]
        name = f"{replicate['biological_replicate_number']}_{replicate['technical_replicate_number']}"
        replicates.setdefault(name, set()).add((biosample["life_stage"], biosample["donor"]["accession"]))
    life_stages = {life_stage for values in replicates.values() for life_stage, _ in values}
    tissue = experiment["biosample_ontology"]["term_name"]
    rows = []
    for replicate_name in sorted(replicates):
        row = {
            "experiment": experiment["accession"],
            "tissue": tissue,
            "life_stage": ",".join(sorted({life_stage for life_stage, _ in replicates[replicate_name]})),
            "tissue_group": get_tissue_group(tissue, life_stages),
            "replicate": replicate_name,
            "donor": ",".join(sorted({donor for _, donor in replicates[replicate_name]})),
            "experiment_quality_errors": ",".join(sorted({a["category"] for a in experiment.get("audit", {}).get("ERROR", [])})),
        }
        for kind in FILE_KINDS:
            candidates = files_by_replicate_and_kind.get((replicate_name, kind), [])
            if len(candidates) > 1:
                raise ValueError(f"{experiment['accession']} replicate {replicate_name} has {len(candidates)} {kind} files")
            f = candidates[0] if candidates else {}
            row[f"{kind}_accession"] = f.get("accession", "")
            row[f"{kind}_url"] = f.get("cloud_metadata", {}).get("url", "")
            row[f"{kind}_size"] = str(f.get("file_size", ""))
            row[f"{kind}_md5"] = f.get("md5sum", "")
        stranded = bool(row["plus_strand_signal_accession"] and row["minus_strand_signal_accession"])
        if not row["tpm_table_accession"] or not (stranded or row["unstranded_signal_accession"]):
            continue  # a replicate without its own files
        row["has_only_unstranded_signal"] = "" if stranded else "yes"
        alignments_files = files_by_replicate_and_kind.get((replicate_name, "alignments"), [])
        if len(alignments_files) != 1:
            raise ValueError(f"{experiment['accession']} replicate {replicate_name} has {len(alignments_files)} "
                             f"alignments files instead of 1")
        run_type, uniquely_mapped_reads, mate_read_length = get_star_numbers_of_alignments_file(alignments_files[0])
        row["alignments_accession"] = alignments_files[0]["accession"]
        row["run_type"] = run_type
        row["uniquely_mapped_reads"] = str(uniquely_mapped_reads)
        row["mate_read_length"] = format_number_for_tsv(mate_read_length)
        rows.append(row)
    if not rows:
        raise ValueError(f"{experiment['accession']} has no replicate with a TPM table and a signal file")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tissue-to-tissue-category-tsv", default=str(Path(__file__).parent / "tissue_to_tissue_category.tsv"))
    parser.add_argument("--output-tsv", default="ENCODE_total_RNA_seq_tissue_files_manifest.tsv")
    args = parser.parse_args()

    experiments = query_encode_portal(build_search_path(EXPERIMENT_FILTERS, EXPERIMENT_FIELDS))["@graph"]
    files_by_experiment = collections.defaultdict(list)
    for f in query_encode_portal(build_search_path(FILE_FILTERS, FILE_FIELDS))["@graph"]:
        files_by_experiment[f["dataset"].strip("/").split("/")[-1]].append(f)

    rows = [row for e in sorted(experiments, key=lambda e: e["accession"])
            for row in select_files_of_each_replicate(e, files_by_experiment[e["accession"]])]
    with open(args.output_tsv, "w") as out:
        out.write("\t".join(MANIFEST_COLUMNS) + "\n")
        for row in rows:
            out.write("\t".join(row[c] for c in MANIFEST_COLUMNS) + "\n")

    _, tissues_by_source = read_tissue_to_tissue_category_tsv(args.tissue_to_tissue_category_tsv)
    category_by_tissue_group = {t["tissue"]: t["category"] for t in tissues_by_source[ENCODE_TOTAL_RNA_SOURCE]}
    groups = collections.defaultdict(lambda: {"experiments": set(), "replicates": 0, "donors": set()})
    for row in rows:
        group = groups[row["tissue_group"]]
        group["experiments"].add(row["experiment"])
        group["replicates"] += 1
        group["donors"].update(row["donor"].split(","))
    unknown = set(groups) - set(category_by_tissue_group)
    if unknown:
        sys.exit(f"Tissue groups missing from {args.tissue_to_tissue_category_tsv}: {sorted(unknown)}")

    print(f"{len({r['experiment'] for r in rows})} experiments, {len(rows)} replicates, {len(groups)} tissue groups")
    for kind in FILE_KINDS:
        sizes = [int(r[f"{kind}_size"]) for r in rows if r[f"{kind}_size"]]
        print(f"  {kind}: {len(sizes)} files, {sum(sizes) / 1e9:.1f} GB")
    print(f"{sum(1 for r in rows if r['has_only_unstranded_signal'])} replicates have only an unstranded signal file")
    print("Tissue groups (category; experiments, replicates, donors):")
    for name in sorted(groups, key=str.lower):
        g = groups[name]
        print(f"  {name}: {category_by_tissue_group[name] or 'feeds no column'}; {len(g['experiments'])}, "
              f"{g['replicates']}, {len(g['donors'])}")
    flagged = sorted({(r["experiment"], r["tissue_group"], r["experiment_quality_errors"])
                      for r in rows if r["experiment_quality_errors"]})
    print(f"{len(flagged)} experiments have error-level quality warnings (kept):")
    for experiment, group, errors in flagged:
        print(f"  {experiment} {group}: {errors}")
    print(f"Wrote {args.output_tsv}")


if __name__ == "__main__":
    main()
