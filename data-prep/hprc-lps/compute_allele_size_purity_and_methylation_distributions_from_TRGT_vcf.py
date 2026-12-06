"""Parse TRGT VCF to compute joint distributions of allele size vs. purity (AP) and
allele size vs. methylation (AM) for each single-motif locus.

Two gzipped TSVs are emitted (one per metric). One row is emitted per LocusId
that matches the VCF record's motif: compound TRIDs (a comma-separated INFO/TRID
field) produce one output row per LocusId, all sharing the same interval/vc.
Each row carries three identifier columns: ``locus_id`` (one of the LocusIds the
record covers, read from INFO/TRID, or from INFO/STRUC when the TRID names a
variation cluster itself), ``interval`` = ``{chrom}:{vcf_start_0based}-{vcf_end_1based}``
(always set), and ``vc`` = the variation cluster's own span
``{chrom}:{vcf_start_0based}-{vcf_end_1based}`` when the row was genotyped as
part of a cluster, or the empty string for an isolated TR. A cluster is
recognized under any of the catalog conventions in circulation: ``INFO/STRUC``
starting with ``<VC``, which covers both the bare counter ``<VC1>`` and
``<VC:chrom:start-end>``, or ``INFO/TRID`` starting with ``VC:``.
These three columns together uniquely identify
the (LocusId, TRGT-interval) pair; a ``locus_id`` that appears in multiple
intervals (once as a standalone TR and once or more inside a VC) emits multiple
rows that differ in ``interval`` and ``vc``.

The first distribution column is always the unsuffixed "All samples" value.
Stratification options mirror those of
str_analysis/convert_multisample_LPS_table_to_allele_frequency_histograms.py: when both
--stratify-by-population and --stratify-by-sex are set, each sample additionally
contributes to its Pop_Sex cell plus the Pop row-marginal and the Sex column-marginal,
adding 17 stratum-suffixed columns (5 populations + 2 sexes + 10 Pop_Sex cells).

Output column format:
    locus_id, interval, vc, trid, AlleleSizeAndPurityDistribution, AlleleSizeAndPurityDistribution__<stratum>, ...
    locus_id, interval, vc, trid, AlleleSizeAndMethylationDistribution, AlleleSizeAndMethylationDistribution__<stratum>, ...

Output filenames (suffixes match the LPS script):
    <stem>.allele_size_purity.stratified[.only_<pop>][.only_<sex>][.by_population][.by_sex].{N}_samples.tsv.gz
    <stem>.methylation.stratified[.only_<pop>][.only_<sex>][.by_population][.by_sex].{N}_samples.tsv.gz
"""

import argparse
import collections
import gzip
import os
from pathlib import Path

import pandas as pd


def format_distribution(counter):
    """Format a Counter of (repeat_count, binned_value) pairs as 'rc/val:count,...' string,
    sorted by repeat_count then value."""
    if not counter:
        return ""
    return ",".join(
        f"{rc}/{val}:{count}"
        for (rc, val), count in sorted(counter.items())
    )


def bin_value(v):
    """Bin a float value to nearest 0.02 increment."""
    return round(round(v / 0.02) * 0.02, 2)


def extract_purity_and_methylation_cells_from_sample_field(sample_field, al_index, ap_index, am_index, motif_length):
    """Returns the purity and methylation cells that one sample's VCF values add to a record's distributions.

    A cell is ``(repeat_count, binned_value)``: an allele's length in repeats and its AP (purity) or AM
    (methylation) value rounded to the 0.02 grid by ``bin_value``. These rules decide which alleles of a
    sample count toward the distributions this script writes, including the unusual ones:

    - The genotype is the first ``:``-separated value of the sample field, whatever FORMAT says (TRGT
      writes GT first). A genotype of exactly ``.`` or ``./.`` skips the sample. Every other genotype,
      including a partial one such as ``./1``, goes on to the checks below.
    - If the sample field has too few ``:``-separated values to reach ``al_index`` or ``ap_index``, the
      sample is skipped. If it reaches those but not ``am_index``, only its methylation cells are left out.
    - Alleles are the ``,``-separated AL values, in order. An AL value that ``int()`` rejects (such as
      ``.``) skips that allele, together with its AP and AM values. Otherwise
      ``repeat_count = AL // motif_length``.
    - Allele i gets a purity cell when AP has an i-th value and ``float()`` accepts it (``.`` is rejected).
    - Allele i gets a methylation cell when ``am_index`` is not None, AM has an i-th value, that value is not
      ``.``, and ``float()`` accepts it. A missing or rejected AP value does not affect the methylation cell,
      and vice versa.
    - An AP or AM value of ``nan`` or ``inf`` passes ``float()`` and then makes ``bin_value`` raise
      ValueError or OverflowError, which is not caught.

    Args:
        sample_field (str): one sample's column of a VCF record, for example
            ``"0/1:51,60:51-51,60-60:10,12:10,12:0(0-50),0(0-60):0.95,0.88:0.1,."``.
        al_index (int): position of AL among the record's FORMAT keys.
        ap_index (int): position of AP among the record's FORMAT keys.
        am_index (int or None): position of AM among the record's FORMAT keys, or None when FORMAT has no AM.
        motif_length (int): length of the record's motif in bp.

    Returns:
        tuple: ``(purity_cells, methylation_cells)``, two lists of ``(repeat_count, binned_value)`` tuples
        (int, float) in AL order. Both lists are empty when the sample is skipped.
    """
    parts = sample_field.split(":")
    gt = parts[0]
    if gt == "." or gt == "./.":
        return [], []

    try:
        al_values = parts[al_index].split(",")
        ap_values = parts[ap_index].split(",")
    except IndexError:
        return [], []

    am_values = None
    if am_index is not None:
        try:
            am_values = parts[am_index].split(",")
        except IndexError:
            pass

    purity_cells = []
    methylation_cells = []
    for i, al_value in enumerate(al_values):
        try:
            al = int(al_value)
        except ValueError:
            continue

        repeat_count = al // motif_length

        if i < len(ap_values):
            try:
                ap = float(ap_values[i])
            except ValueError:
                pass
            else:
                purity_cells.append((repeat_count, bin_value(ap)))

        if am_values is not None and i < len(am_values) and am_values[i] != ".":
            try:
                am = float(am_values[i])
            except ValueError:
                pass
            else:
                methylation_cells.append((repeat_count, bin_value(am)))

    return purity_cells, methylation_cells


def parse_struc_vc_span(struc, trid, chrom, vcf_start_0based, vcf_end_1based):
    """Returns the VC span for a variation cluster record, or ``""`` for an isolated TR row.

    Three catalog conventions are in circulation. The v1.0.1 variation_clusters_and_isolated_TRs
    catalog, the one the gnomAD-LR pipeline ran TRGT against, puts the comma-joined repeat ids in
    the TRID and writes ``STRUC`` as a bare counter, ``<VC1>``, ``<VC2>``, which carries no span at
    all. A later convention keeps the ids in the TRID but writes the span into ``STRUC``,
    ``<VC:chrom:start-end>``. The newest one, which fixes the duplicate-TRID problem in
    https://github.com/PacificBiosciences/trgt-lps/issues/5, gives the cluster its own TRID
    ``VC:chrom:start-end`` and moves the repeat ids into ``STRUC``.

    All three put the span on the record itself, so derive it from POS and END rather than from
    whichever field happens
    to carry it. The span follows the no-``chr`` convention used by TRIDs in this catalog
    (e.g. ``13:102161564-102161724``).
    """
    if not struc.startswith("<VC") and not trid.startswith("VC:"):
        return ""
    return f"{_strip_chr(chrom)}:{vcf_start_0based}-{vcf_end_1based}"


def parse_constituent_locus_ids(trid, struc):
    """Returns the ids of the repeats a record covers, under any of the catalog conventions.

    A cluster written in the newer convention names itself in TRID and lists its repeats in
    ``STRUC``; every other row lists them in TRID.
    """
    if trid.startswith("VC:") and struc.startswith("<VC:"):
        return struc[4:-1].split(",") if struc.endswith(">") else struc[4:].split(",")
    return trid.split(",")


def find_purity_locus_ids_and_format_indexes(trid, struc, motifs, format_keys):
    """Returns which LocusIds of a TRGT VCF record get purity and methylation values, and where the values are.

    A record gets them unless it has more than one motif or its FORMAT lacks AL or AP, and only its constituent LocusIds
    that end with "-{motif}" get them (for an isolated TR, the TRID itself; for a single-motif cluster, every listed
    LocusId with that motif).

    Args:
        trid (str): the record's TRID
        struc (str): the record's STRUC, or "" when it has none
        motifs (str): the record's MOTIFS
        format_keys (list): the record's FORMAT keys

    Returns:
        tuple: (list of LocusIds, index of AL, index of AP, index of AM or None when FORMAT lacks it), or None when no
        LocusId of the record gets values.
    """
    if "," in motifs or "AL" not in format_keys or "AP" not in format_keys:
        return None
    locus_ids = [locus_id for locus_id in parse_constituent_locus_ids(trid, struc) if locus_id.endswith(f"-{motifs}")]
    if not locus_ids:
        return None
    am_index = format_keys.index("AM") if "AM" in format_keys else None
    return locus_ids, format_keys.index("AL"), format_keys.index("AP"), am_index


def _strip_chr(chrom):
    """Strips a leading ``chr`` from a chromosome name (matching TRID/STRUC convention)."""
    return chrom[3:] if chrom.startswith("chr") else chrom


def get_vcf_sample_ids(input_vcf):
    """Read the VCF header and return the list of sample IDs in column order."""
    opener = gzip.open if str(input_vcf).endswith(".gz") else open
    with opener(input_vcf, "rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
            if not line.startswith("#"):
                break
    raise ValueError(f"No #CHROM header line found in {input_vcf}")


def build_sample_id_to_strata(df_metadata, sample_ids_to_include, stratify_by_population, stratify_by_sex):
    """Build a {sample_id: [stratum_label, ...]} mapping. Every sample always contributes
    to the unsuffixed "All" stratum (label ""). With both stratify flags, each sample
    additionally contributes to its Pop_Sex cell plus the Pop and Sex marginals."""
    df_for_strata = df_metadata[df_metadata.SampleId.isin(set(sample_ids_to_include))]
    if stratify_by_population and stratify_by_sex:
        return {
            sid: ["", f"{pop}_{sex}", pop, sex]
            for sid, pop, sex in zip(df_for_strata.SampleId, df_for_strata.Population, df_for_strata.Sex)
        }
    if stratify_by_population:
        return {sid: ["", pop] for sid, pop in zip(df_for_strata.SampleId, df_for_strata.Population)}
    if stratify_by_sex:
        return {sid: ["", sex] for sid, sex in zip(df_for_strata.SampleId, df_for_strata.Sex)}
    return {sid: [""] for sid in sample_ids_to_include}


def parse_vcf_and_compute_distributions(input_vcf, sample_index_to_strata, num_loci=None):
    """Parse VCF and yield (locus_ids, interval, vc, trid, purity_counters, methylation_counters) per locus.

    ``locus_ids`` is the list of LocusIds (each ``chrom-start-end-motif``) the record covers
    from ``INFO/TRID`` whose motif suffix matches the record's single
    ``INFO/MOTIFS`` value — exactly one LocusId for a standalone TR row, but
    multiple LocusIds for a compound TRID that lists several loci with the
    same motif. The caller writes one output row per LocusId; all LocusIds
    of one VCF record share the same purity/methylation distributions plus
    interval/vc, differing only in the LocusId column.

    purity_counters and methylation_counters are dicts mapping stratum label -> Counter
    of (repeat_count, binned_value) -> count. ``interval`` is
    ``{chrom}:{vcf_start_0based}-{vcf_end_1based}`` (no ``chr`` prefix); ``vc`` is
    the cluster's own span in that same form (e.g. ``13:102161564-102161724``), or
    ``""`` for an isolated TR row.
    """
    opener = gzip.open if str(input_vcf).endswith(".gz") else open
    with opener(input_vcf, "rt") as f:
        rows_processed = 0
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                continue

            if num_loci is not None and rows_processed >= num_loci:
                break

            fields = line.rstrip("\n").split("\t")
            chrom = fields[0]
            pos = fields[1]
            info = fields[7]

            motifs = None
            trid = None
            end = None
            struc = ""
            for kv in info.split(";"):
                if kv.startswith("MOTIFS="):
                    motifs = kv[7:]
                elif kv.startswith("TRID="):
                    trid = kv[5:]
                elif kv.startswith("END="):
                    end = kv[4:]
                elif kv.startswith("STRUC="):
                    struc = kv[6:]

            if motifs is None or trid is None:
                continue
            purity_locus_ids_and_format_indexes = find_purity_locus_ids_and_format_indexes(
                trid, struc, motifs, fields[8].split(":"))
            if purity_locus_ids_and_format_indexes is None:
                continue
            matching_locus_ids, al_idx, ap_idx, am_idx = purity_locus_ids_and_format_indexes

            try:
                vcf_start_0based = int(pos)
                vcf_end_1based = int(end) if end is not None else None
            except ValueError:
                continue
            if vcf_end_1based is None:
                continue

            interval = f"{_strip_chr(chrom)}:{vcf_start_0based}-{vcf_end_1based}"
            vc = parse_struc_vc_span(struc, trid, chrom, vcf_start_0based, vcf_end_1based)

            motif_length = len(motifs)

            purity_counters = collections.defaultdict(collections.Counter)
            methylation_counters = collections.defaultdict(collections.Counter)

            for sample_idx, sample_field in enumerate(fields[9:]):
                strata = sample_index_to_strata.get(sample_idx)
                if not strata:
                    continue

                purity_cells, methylation_cells = extract_purity_and_methylation_cells_from_sample_field(
                    sample_field, al_idx, ap_idx, am_idx, motif_length)
                for cell in purity_cells:
                    for stratum in strata:
                        purity_counters[stratum][cell] += 1
                for cell in methylation_cells:
                    for stratum in strata:
                        methylation_counters[stratum][cell] += 1

            rows_processed += 1
            if rows_processed % 100000 == 0:
                print(f"Processed {rows_processed:,d} rows...", flush=True)

            yield matching_locus_ids, interval, vc, trid, purity_counters, methylation_counters

    print(f"Done. Processed {rows_processed:,d} rows total.", flush=True)


def main():
    parser = argparse.ArgumentParser(
        description="Compute allele size vs. purity and methylation distributions from TRGT VCF.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("--input-vcf", default="trgt-hprc.vcf.gz",
                        help="Path to TRGT VCF file")
    parser.add_argument("--sample-metadata-tsv",
                        default="https://storage.googleapis.com/tandem-repeat-catalog/1kGP_metadata.tsv",
                        help="Sample ancestry metadata TSV file (local path or URL)")
    parser.add_argument("--population", choices=["AFR", "AMR", "EAS", "EUR", "SAS"],
                        help="If specified, only include samples from this population")
    parser.add_argument("--sex", choices=["male", "female"],
                        help="If specified, only include samples from this sex")
    parser.add_argument("--stratify-by-population", action="store_true",
                        help="Add per-population distribution columns")
    parser.add_argument("--stratify-by-sex", action="store_true",
                        help="Add per-sex distribution columns")
    parser.add_argument("-n", "--num-samples", type=int, default=None,
                        help="Limit number of samples to process")
    parser.add_argument("-l", "--num-loci", type=int, default=None,
                        help="Limit number of VCF data rows (loci) to process")
    args = parser.parse_args()

    if args.stratify_by_population and args.population:
        parser.error("--stratify-by-population and --population are mutually exclusive")
    if args.stratify_by_sex and args.sex:
        parser.error("--stratify-by-sex and --sex are mutually exclusive")

    print(f"Reading sample IDs from {args.input_vcf}")
    vcf_sample_ids = get_vcf_sample_ids(args.input_vcf)
    print(f"Found {len(vcf_sample_ids):,d} samples in VCF")

    df_metadata = pd.read_table(args.sample_metadata_tsv, dtype={"SampleId": str})
    metadata_ids = set(df_metadata.SampleId)
    unexpected = set(vcf_sample_ids) - metadata_ids
    if unexpected:
        parser.error(f"{len(unexpected):,d} VCF sample id(s) not found in {args.sample_metadata_tsv}: "
                     f"{', '.join(sorted(unexpected))}")

    df_included = df_metadata[df_metadata.SampleId.isin(set(vcf_sample_ids))]
    if args.population:
        df_included = df_included[df_included.Population == args.population]
        print(f"Kept {len(df_included):,d} samples from population {args.population}")
    if args.sex:
        df_included = df_included[df_included.Sex == args.sex]
        print(f"Kept {len(df_included):,d} samples from sex {args.sex}")

    valid_ids = set(df_included.SampleId)
    sample_ids_to_include = [s for s in vcf_sample_ids if s in valid_ids]
    if args.num_samples is not None and len(sample_ids_to_include) > args.num_samples:
        sample_ids_to_include = sample_ids_to_include[:args.num_samples]

    if not sample_ids_to_include:
        parser.error("No samples remain after applying --population/--sex/--num-samples filters; nothing to do.")

    sample_id_to_strata = build_sample_id_to_strata(
        df_included, sample_ids_to_include, args.stratify_by_population, args.stratify_by_sex
    )
    strata_labels = sorted({label for labels in sample_id_to_strata.values() for label in labels})

    sample_index_to_strata = {}
    for sample_idx, sample_id in enumerate(vcf_sample_ids):
        if sample_id in sample_id_to_strata:
            sample_index_to_strata[sample_idx] = sample_id_to_strata[sample_id]

    base_stem = str(Path(args.input_vcf)).replace(".vcf.gz", "").replace(".vcf", "")
    suffix = ".stratified"
    if args.population:
        suffix += f".only_{args.population}"
    if args.sex:
        suffix += f".only_{args.sex}"
    if args.stratify_by_population:
        suffix += ".by_population"
    if args.stratify_by_sex:
        suffix += ".by_sex"
    suffix += f".{len(sample_ids_to_include)}_samples.tsv.gz"
    purity_path = Path(base_stem + ".allele_size_purity" + suffix)
    methylation_path = Path(base_stem + ".methylation" + suffix)

    purity_header = ["locus_id", "interval", "vc", "trid"] + [
        f"AlleleSizeAndPurityDistribution__{label}" if label else "AlleleSizeAndPurityDistribution"
        for label in strata_labels
    ]
    methylation_header = ["locus_id", "interval", "vc", "trid"] + [
        f"AlleleSizeAndMethylationDistribution__{label}" if label else "AlleleSizeAndMethylationDistribution"
        for label in strata_labels
    ]

    print(f"Writing data from {len(sample_ids_to_include):,d} samples to:")
    print(f"  {purity_path}")
    print(f"  {methylation_path}")

    purity_rows_written = 0
    methylation_rows_written = 0
    # Process-wide uniqueness check on (locus_id, interval, vc, trid) — matches the
    # design contract enforced by the LPS convert and decompose scripts.
    seen_output_keys = set()
    # Atomic write: stream into .tmp files so a mid-run failure (duplicate
    # key, parse error) doesn't overwrite a previous good output.
    purity_tmp = Path(str(purity_path) + ".tmp")
    methylation_tmp = Path(str(methylation_path) + ".tmp")
    try:
        with gzip.open(purity_tmp, "wt") as purity_out, gzip.open(methylation_tmp, "wt") as methylation_out:
            purity_out.write("\t".join(purity_header) + "\n")
            methylation_out.write("\t".join(methylation_header) + "\n")

            for locus_ids, interval, vc, trid, purity_counters, methylation_counters in parse_vcf_and_compute_distributions(
                args.input_vcf, sample_index_to_strata, args.num_loci
            ):
                purity_values = [format_distribution(purity_counters.get(label, collections.Counter())) for label in strata_labels]
                has_purity = any(purity_values)
                methylation_values = [format_distribution(methylation_counters.get(label, collections.Counter())) for label in strata_labels]
                has_methylation = any(methylation_values)
                if not has_purity and not has_methylation:
                    continue
                for locus_id in locus_ids:
                    key = (locus_id, interval, vc, trid)
                    if key in seen_output_keys:
                        raise ValueError(
                            f"duplicate output tuple "
                            f"(locus_id={locus_id!r}, interval={interval!r}, vc={vc!r}, trid={trid!r})"
                        )
                    seen_output_keys.add(key)
                    row_prefix = f"{locus_id}\t{interval}\t{vc}\t{trid}"
                    if has_purity:
                        purity_out.write(f"{row_prefix}\t" + "\t".join(purity_values) + "\n")
                        purity_rows_written += 1
                    if has_methylation:
                        methylation_out.write(f"{row_prefix}\t" + "\t".join(methylation_values) + "\n")
                        methylation_rows_written += 1

        # Atomic promote only after BOTH writers closed cleanly without exception.
        os.replace(purity_tmp, purity_path)
        os.replace(methylation_tmp, methylation_path)
    finally:
        for tmp in (purity_tmp, methylation_tmp):
            if tmp.exists():
                try:
                    tmp.unlink()
                except OSError:
                    pass

    print(f"Wrote {purity_rows_written:,d} rows to {purity_path}")
    print(f"Wrote {methylation_rows_written:,d} rows to {methylation_path}")


if __name__ == "__main__":
    main()
