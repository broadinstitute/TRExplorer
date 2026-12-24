"""Global constants shared between BigQuery data loading and website generation.

This module contains the BigQuery schema definition with column descriptions that serve
as the single source of truth for column documentation across the project.
"""

from html.parser import HTMLParser

# Gene region priority description used in multiple column descriptions
GENE_REGION_PRIORITY = (
    "with significance defined as coding > 5' UTR > 3' UTR > exon in non-coding gene > "
    "intron > promoter region spanning 1,000bp upstream of the 5' UTR"
)

# Export group names for organizing columns in the export dialog
GROUP_CORE = "Core"
GROUP_ADDITIONAL_LAYERS = "Additional Layers"
GROUP_ADDITIONAL_LAYERS2 = "Additional Layers #2"
GROUP_GENE_ANNOTATIONS = "Gene Annotations"
GROUP_POLYMORPHISM_HPRC256 = "Polymorphism (HPRC256:LPS)"
GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH = "Polymorphism (HPRC256:Length)"
GROUP_POLYMORPHISM_ASM305 = "Polymorphism (Asm305:LPS)"
GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH = "Polymorphism (Asm305:Length)"
GROUP_POLYMORPHISM_AOU1 = "Polymorphism (AoU1:LPS)"
GROUP_POLYMORPHISM_AOU2_MID = "Polymorphism (AoU2Mid:LPS)"
GROUP_POLYMORPHISM_AOU2_MID_TOTAL_LENGTH = "Polymorphism (AoU2Mid:Length)"
GROUP_POLYMORPHISM_AOU2_HIGH = "Polymorphism (AoU2High:LPS)"
GROUP_POLYMORPHISM_AOU2_HIGH_TOTAL_LENGTH = "Polymorphism (AoU2High:Length)"
GROUP_POLYMORPHISM_TENK10K = "Polymorphism (TenK10K)"
# The columns added in October and November 2026 (CentromereAndSatelliteRegion, the UCSC and Vollger 2022 SegDup
# columns, PseudoautosomalRegion, the Zhang 2025 STR MPRA, ENCODE4/IGVF and SpliceAI columns, the Garg 2019 and Garg 2020 DMR
# columns, and the sc-eTR fine-mapping and caQTL columns), grouped together so they're easy to find
GROUP_COLUMNS_ADDED_2026_10 = "New Columns (10-11/2026)"
GROUP_TISSUE_EXPRESSION_GTEX_V10 = "Tissue Expression (GTEx v10)"
GROUP_TISSUE_EXPRESSION_ENCODE_TOTAL_RNA = "Tissue Expression (ENCODE)"

# The export and custom filter dialogs show the column groups as boxes; each inner list is one row of boxes, and a row
# has room for 3 (website/styles_for_all_pages.html). The custom filter and plot column menus list the groups in this
# order.
GROUP_ROWS_IN_COLUMN_DIALOGS = [
    [GROUP_CORE, GROUP_ADDITIONAL_LAYERS, GROUP_ADDITIONAL_LAYERS2],
    [GROUP_COLUMNS_ADDED_2026_10, GROUP_GENE_ANNOTATIONS, GROUP_POLYMORPHISM_AOU1],
    [GROUP_POLYMORPHISM_HPRC256, GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH],
    [GROUP_POLYMORPHISM_ASM305, GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH],
    [GROUP_POLYMORPHISM_AOU2_MID, GROUP_POLYMORPHISM_AOU2_MID_TOTAL_LENGTH, GROUP_POLYMORPHISM_TENK10K],
    [GROUP_POLYMORPHISM_AOU2_HIGH, GROUP_POLYMORPHISM_AOU2_HIGH_TOTAL_LENGTH],
    [GROUP_TISSUE_EXPRESSION_GTEX_V10, GROUP_TISSUE_EXPRESSION_ENCODE_TOTAL_RNA],
]

# How the search results plots can use a column: as a categorical axis (one bar, box or color per value, keeping the
# most frequent values) or as a numerical axis (scatter plot axes, histogram bins, and the values that bar heights and
# boxes summarize). A column's "plotAxisType" key overrides the default for its type. PLOT_AXIS_TYPE_EMPTY_OR_NOT plots a
# text column whose values are too varied to be categories (e.g. lists of values) as two categories, Empty and Not
# empty. None keeps the column out of the plot dialog (identifiers and sequences, which every locus has).
PLOT_AXIS_TYPE_CATEGORICAL = "categorical"
PLOT_AXIS_TYPE_NUMERICAL = "numerical"
PLOT_AXIS_TYPE_CATEGORICAL_OR_NUMERICAL = "categorical_or_numerical"
PLOT_AXIS_TYPE_EMPTY_OR_NOT = "empty_or_not"
DEFAULT_PLOT_AXIS_TYPE_BY_COLUMN_TYPE = {
    "STRING": PLOT_AXIS_TYPE_CATEGORICAL,
    "INTEGER": PLOT_AXIS_TYPE_CATEGORICAL_OR_NUMERICAL,
    "FLOAT": PLOT_AXIS_TYPE_NUMERICAL,
}

HPRC256_TOTAL_LENGTH_DESCRIPTION = (
    "Based on TRGT calls in 256 PacBio HiFi samples from the Human Pan-genome Reference Consortium (HPRC), using "
    "each allele's total length (the TRGT allele length divided by the motif length, rounded down) rather than its "
    "longest pure segment (LPS). For a locus in a variation cluster, the total length of the whole cluster is used.")

# The two ways the Asm305 allele size columns measure an allele, from
# ../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
ASM305_LPS_DESCRIPTION = (
    "Based on the allele sequences at this locus in 305 diploid haplotype-resolved assemblies (Asm305), using each "
    "allele's longest pure segment (LPS): the longest pure stretch of the catalog motif in its sequence. Each "
    "allele is the assembly sequence between the locus's start and end coordinates.")
ASM305_TOTAL_LENGTH_DESCRIPTION = (
    "Based on the allele sequences at this locus in 305 diploid haplotype-resolved assemblies (Asm305), using each "
    "allele's total length (the allele sequence's length divided by the motif length, rounded down) rather than its "
    "longest pure segment (LPS). Each allele is the assembly sequence between the locus's start and end coordinates.")

# The All of Us (AoU) phase 2 TRGT summary statistics shared by Danzi et al., in two coverage tiers, each measured both
# by the longest pure segment (LPS) and by the total allele length. Reformatted by
# ../data-prep/reformat_AoU_phase2_tables.py.
AOU2_MID_SAMPLES_DESCRIPTION = "11,150 mid-coverage (~11x-23x) PacBio HiFi genomes from All of Us (AoU) phase 2"
AOU2_HIGH_SAMPLES_DESCRIPTION = "1,145 high-coverage (~28x-40x) PacBio HiFi genomes from All of Us (AoU) phase 2"
# AoU1 and the AoU2 LPS datasets both summarize only the alleles whose LPS has the motif of the locus (see
# ../data-prep/combine_AoU_tables.py and ../data-prep/reformat_AoU_phase2_tables.py)
AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE = (
    "The allele size statistics use only the alleles whose LPS has the catalog motif, while the number of called "
    "alleles includes every called allele, whatever its LPS motif")
AOU2_LPS_MEASURE_DESCRIPTION = f"using the longest pure segment (LPS) of each allele. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}"
AOU2_TOTAL_LENGTH_MEASURE_DESCRIPTION = (
    "using each allele's total length (the TRGT allele length) rather than its longest pure segment (LPS). The allele "
    "size statistics (e.g. min, median and max) are the base-pair values divided by the motif length and rounded down, "
    "and the standard deviation is the base-pair standard deviation divided by the motif length, without rounding. For "
    "a locus in a variation cluster, this dataset uses the total length of the whole cluster divided by the length of "
    "the catalog motif")
# How the short-allele and hemizygous columns of the two high-coverage datasets are measured. Danzi's shorter-allele
# tables summarize one allele per sample: the shorter of the two on the autosomes, and the male (hemizygous) call on
# chrX and chrY, where they leave out the females. Only the high-coverage tier has them.
AOU2_HIGH_SHORT_ALLELE_LPS_MEASURE_DESCRIPTION = (
    "using the longest pure segment (LPS) of any motif (not only the catalog motif)")
AOU2_HIGH_SHORT_ALLELE_TOTAL_LENGTH_MEASURE_DESCRIPTION = "using each allele's total length (the TRGT allele length)"


# The short-allele and hemizygous statistics other than the 99th percentile and max: (BigQuery type, statistic, display
# name)
SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS_OTHER_THAN_99TH_PERCENTILE_AND_MAX = [
    ("INTEGER", "Min", "Min"),
    ("INTEGER", "Mode", "Mode"),
    ("FLOAT", "Stdev", "Stdev"),
    ("FLOAT", "Median", "Median"),
    ("INTEGER", "NumCalledAlleles", "Num Called"),
]


def list_short_and_hemizygous_allele_columns_other_than_99th_percentile_and_max(
        sizes_are_base_pair_lengths_in_repeats=False, short_allele_on_chrx_and_chry_is_the_male_allele=False):
    """Returns the ShortAllele* and HemiAllele* columns of
    SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS_OTHER_THAN_99TH_PERCENTILE_AND_MAX, without the dataset's context, which the
    caller adds to each description.

    Args:
        sizes_are_base_pair_lengths_in_repeats: whether the sizes are lengths in base pairs divided by the motif length
            and rounded down (as for the AoU phase 2 datasets), so that the mode is that of the lengths in base pairs.
        short_allele_on_chrx_and_chry_is_the_male_allele: whether the shorter-allele statistics of chrX and chrY loci
            count only the male samples' allele (as in the AoU phase 2 shorter-allele tables).

    Returns:
        list of (BigQuery type, column name suffix, display name suffix, description) tuples.
    """
    in_repeats = ", in repeats" if sizes_are_base_pair_lengths_in_repeats else ""
    short_allele_size_note = (" (on chrX and chrY, of the male samples' allele)"
                              if short_allele_on_chrx_and_chry_is_the_male_allele else "")
    short_allele_count_note = (" (on chrX and chrY, male samples only)"
                               if short_allele_on_chrx_and_chry_is_the_male_allele else "")
    if sizes_are_base_pair_lengths_in_repeats:
        short_allele_mode = ("Mode of the shorter allele size per sample: the most common length in base pairs, divided "
                             "by the motif length and rounded down")
        hemizygous_allele_mode = ("Mode allele size among male samples only: the most common length in base pairs, "
                                  "divided by the motif length and rounded down")
    else:
        short_allele_mode = "Most common shorter allele size per sample (the smallest, when several are equally common)"
        hemizygous_allele_mode = ("Most common allele size among male samples only (the smallest, when several are "
                                  "equally common)")
    description_by_statistic = {
        "Min": (f"Minimum shorter allele size per sample{in_repeats}{short_allele_size_note}",
                f"Minimum allele size among male samples only{in_repeats}"),
        "Mode": (f"{short_allele_mode}{short_allele_size_note}", hemizygous_allele_mode),
        "Stdev": (f"Standard deviation of the shorter allele size per sample{in_repeats}{short_allele_size_note}",
                  f"Standard deviation of the allele sizes of male samples only{in_repeats}"),
        "Median": (f"Median shorter allele size per sample{in_repeats}{short_allele_size_note}",
                   f"Median allele size among male samples only{in_repeats}"),
        "NumCalledAlleles": (f"Number of samples counted, one shorter allele each{short_allele_count_note}",
                             "Number of male samples counted, one allele each"),
    }
    return [
        (column_type, f"ShortAllele{statistic}", f"Short Allele {display_name}",
         f"{description_by_statistic[statistic][0]}.")
        for column_type, statistic, display_name
        in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS_OTHER_THAN_99TH_PERCENTILE_AND_MAX
    ] + [
        (column_type, f"HemiAllele{statistic}", f"Hemi Allele {display_name}",
         f"{description_by_statistic[statistic][1]}, for loci on chrX or chrY (hemizygous calls). Null for autosomal loci.")
        for column_type, statistic, display_name
        in SHORT_AND_HEMIZYGOUS_ALLELE_STATISTICS_OTHER_THAN_99TH_PERCENTILE_AND_MAX
    ]


def build_exportable_column_entries_from_tuples(column_prefix, dataset_label, group, columns,
                                                name_suffixes_of_columns_without_custom_filter):
    """Returns the MAIN_BIGQUERY_TABLE_COLUMNS entries of one dataset's columns, which can all be exported.

    The columns other than those in name_suffixes_of_columns_without_custom_filter can also be used in custom filters,
    and a StdevRankByMotif column is plotted on a numerical axis.

    Args:
        column_prefix: prefix of the dataset's column names, e.g. "HPRC256_".
        dataset_label: the dataset's label on the website, e.g. "HPRC256:LPS", which starts each display name.
        group: the column group of the export and custom filter dialogs.
        columns: list of (BigQuery type, column name suffix, display name suffix, full description) tuples.
        name_suffixes_of_columns_without_custom_filter: the column name suffixes of the columns that can be exported
            but not used in custom filters.

    Returns:
        list of column dicts.
    """
    result = []
    for column_type, name_suffix, display_name_suffix, description in columns:
        column = {
            "type": column_type,
            "name": f"{column_prefix}{name_suffix}",
            "description": description,
            "displayName": f"{dataset_label} {display_name_suffix}",
            "allowExport": True,
            "group": group,
        }
        if name_suffix not in name_suffixes_of_columns_without_custom_filter:
            column["allowCustomFilter"] = True
        if name_suffix == "StdevRankByMotif":
            column["plotAxisType"] = PLOT_AXIS_TYPE_NUMERICAL
        result.append(column)
    return result


def describe_aou_variation_cluster_span_column(dataset_label, has_any_motif_short_and_hemizygous_allele_columns=False,
                                               measures_total_length=False):
    """Returns the description of the VariationClusterSpan column of an AoU dataset (AoU1:LPS, or one of the four AoU
    phase 2 datasets), whose value comes from ../data-prep/AoU_LPS_row_to_locus_assignment.compute_variation_cluster_span.

    Args:
        dataset_label: the dataset's label on the website, e.g. "AoU2High:LPS".
        has_any_motif_short_and_hemizygous_allele_columns: whether the dataset's short-allele and hemizygous columns
            come from the same TRID but measure the LPS of any motif (as for AoU2High:LPS).
        measures_total_length: whether the dataset measures each allele's total length (AoU2Mid:Length and
            AoU2High:Length) rather than its LPS.
    """
    any_motif_note = (" The shorter-allele and hemizygous statistics come from the same cluster but use the LPS of any "
                      "motif." if has_any_motif_short_and_hemizygous_allele_columns else "")
    what_the_statistics_describe = (
        "the total length of the cluster divided by the motif length" if measures_total_length
        else "the longest pure segment (LPS) of this locus's motif anywhere in the cluster, so other loci of the "
             "cluster with the same motif can have the same statistics")
    return (f"When the {dataset_label} statistics of this locus come from a variation cluster rather than from the "
            "locus alone, the cluster's span (chrom:start-end, from the start of its first locus to the end of its last "
            f"one). The statistics then describe {what_the_statistics_describe}.{any_motif_note} "
            "NULL when they come from the locus alone.")


def build_aou2_dataset_columns(column_prefix, dataset_label, samples_description, measure_description, group,
                               short_allele_measure_description=None):
    """Returns the MAIN_BIGQUERY_TABLE_COLUMNS entries of one AoU phase 2 dataset.

    The four AoU phase 2 datasets (two coverage tiers, each measured two ways) have the same statistics as AoU1, other
    than the O/E length constraint columns, which phase 2 has no table for, and each has a VariationClusterSpan column.
    The two high-coverage datasets also have short-allele and hemizygous columns, like HPRC256.

    Args:
        column_prefix: prefix of the dataset's column names, e.g. "AoU2Mid_".
        dataset_label: the dataset's label on the website, e.g. "AoU2Mid:LPS".
        samples_description: the genomes the statistics are based on.
        measure_description: how each allele's size was measured.
        group: the column group of the export and custom filter dialogs.
        short_allele_measure_description: how the allele sizes of the short-allele and hemizygous columns were
            measured, or None for a dataset without those columns.

    Returns:
        list of column dicts.
    """
    based_on = f"Based on TRGT calls in {samples_description}, {measure_description}."
    columns = [
        ("INTEGER", "MinAllele", "Min Allele", "Minimum allele size, in repeats."),
        ("INTEGER", "ModeAllele", "Mode Allele",
         "Mode allele size: the most common allele length in base pairs, divided by the motif length and rounded down."),
        ("FLOAT", "Stdev", "Stdev", "Standard deviation of allele sizes, in repeats."),
        ("FLOAT", "Median", "Median", "Median allele size, in repeats."),
        ("FLOAT", "99thPercentile", "99th Percentile", "99th percentile allele size, in repeats."),
        ("INTEGER", "MaxAllele", "Max Allele", "Maximum allele size, in repeats."),
        ("INTEGER", "NumCalledAlleles", "Num Called", "Total number of alleles called at this locus."),
        ("INTEGER", "StdevRankByMotif", "Stdev Rank",
         "Rank of this locus by standard deviation among all loci with the same motif. Lower = more variable (rank 1 = "
         "highest stdev)."),
        ("INTEGER", "StdevRankTotalNumberByMotif", "Stdev Rank Total",
         "Total number of loci with the same motif used for ranking."),
        ("FLOAT", "StdevRankPercentile", "Stdev Rank Percentile",
         "Fraction of loci with the same motif that have equal or lower stdev. Higher = more variable (1.00 = the "
         "highest stdev among loci with the same canonical motif)."),
    ]
    columns = [(column_type, name_suffix, display_name_suffix, f"{description} {based_on}")
               for column_type, name_suffix, display_name_suffix, description in columns]
    # An LPS dataset's short-allele table (lpsAllMotifStats) is by any motif. The total length datasets' column prefixes
    # end with "TotalLength_".
    measures_total_length = column_prefix.endswith("TotalLength_")
    columns.append(("STRING", "VariationClusterSpan", "Variation Cluster Span",
                    describe_aou_variation_cluster_span_column(
                        dataset_label, has_any_motif_short_and_hemizygous_allele_columns=bool(
                            short_allele_measure_description) and not measures_total_length,
                        measures_total_length=measures_total_length)))
    if short_allele_measure_description:
        short_allele_based_on = f"Based on TRGT calls in {samples_description}, {short_allele_measure_description}."
        columns += [
            (column_type, name_suffix, display_name_suffix, f"{description} {short_allele_based_on}")
            for column_type, name_suffix, display_name_suffix, description in [
                ("FLOAT", "ShortAllele99thPercentile", "Short Allele 99th Percentile",
                 "99th percentile of the shorter allele size per sample, in repeats (on chrX and chrY, of the male "
                 "samples' allele)."),
                ("INTEGER", "ShortAlleleMax", "Short Allele Max",
                 "Maximum shorter allele size per sample, in repeats (on chrX and chrY, of the male samples' allele)."),
                ("FLOAT", "HemiAllele99thPercentile", "Hemi Allele 99th Percentile",
                 "99th percentile allele size among male samples only, in repeats, for loci on chrX or chrY "
                 "(hemizygous calls). Null for autosomal loci."),
                ("INTEGER", "HemiAlleleMax", "Hemi Allele Max",
                 "Maximum allele size among male samples only, in repeats, for loci on chrX or chrY (hemizygous "
                 "calls). Null for autosomal loci."),
                *list_short_and_hemizygous_allele_columns_other_than_99th_percentile_and_max(
                    sizes_are_base_pair_lengths_in_repeats=True, short_allele_on_chrx_and_chry_is_the_male_allele=True),
            ]]
    # As for AoU1, the total number of loci with the motif and the variation cluster span can be exported but not
    # filtered on
    return build_exportable_column_entries_from_tuples(column_prefix, dataset_label, group, columns,
                                                       ("StdevRankTotalNumberByMotif", "VariationClusterSpan"))


def build_allele_size_statistics_and_stdev_rank_columns(column_prefix, dataset_label, measure_description, group):
    """Returns the MAIN_BIGQUERY_TABLE_COLUMNS entries of the allele size statistics of one allele size measure
    (HPRC256TotalLength, or the Asm305 LPS or total length), followed by its standard deviation ranks.

    The statistics come from the same converter as those of HPRC256 (str-analysis's
    convert_multisample_LPS_table_to_allele_frequency_histograms.py), so they have the same names, order, types and
    flags as HPRC256's, other than its interval, reference allele and methylation columns, which the callers add
    themselves where they apply. The standard deviation ranks come last, as for HPRC256.

    Args:
        column_prefix: prefix of the column names, e.g. "HPRC256TotalLength_" or "Asm305_".
        dataset_label: the measure's label on the website, e.g. "HPRC256:Length" or "Asm305:LPS".
        measure_description: the description of the measure, e.g. HPRC256_TOTAL_LENGTH_DESCRIPTION or
            ASM305_LPS_DESCRIPTION, which starts each description.
        group: the column group of the export and custom filter dialogs.

    Returns:
        list of column dicts.
    """
    columns = [
        ("STRING", "AlleleHistogram", "Allele Histogram", "Allele size histogram."),
        ("STRING", "BiallelicHistogram", "Biallelic Histogram", "Biallelic genotype histogram."),
        ("INTEGER", "MinAllele", "Min Allele", "Minimum allele size."),
        ("INTEGER", "ModeAllele", "Mode Allele", "Mode (most common) allele size."),
        ("FLOAT", "Stdev", "Stdev", "Standard deviation of allele sizes."),
        ("FLOAT", "Median", "Median", "Median allele size."),
        ("FLOAT", "99thPercentile", "99th Percentile", "99th percentile allele size."),
        ("INTEGER", "MaxAllele", "Max Allele", "Maximum allele size."),
        ("FLOAT", "ShortAllele99thPercentile", "Short Allele 99th Percentile",
         "99th percentile of the shorter allele size per sample."),
        ("INTEGER", "ShortAlleleMax", "Short Allele Max", "Maximum shorter allele size per sample."),
        ("FLOAT", "HemiAllele99thPercentile", "Hemi Allele 99th Percentile",
         "99th percentile allele size among male samples only, for loci on chrX or chrY (hemizygous calls). Null for "
         "autosomal loci."),
        ("INTEGER", "HemiAlleleMax", "Hemi Allele Max",
         "Maximum allele size among male samples only, for loci on chrX or chrY (hemizygous calls). Null for autosomal "
         "loci."),
        *list_short_and_hemizygous_allele_columns_other_than_99th_percentile_and_max(),
        ("INTEGER", "UniqueAlleleLengths", "Unique Allele Lengths", "Number of distinct allele sizes."),
        ("INTEGER", "NumCalledAlleles", "Num Called", "Total number of called alleles."),
        ("INTEGER", "StdevRankByMotif", "Stdev Rank",
         "Rank of this locus by standard deviation among all loci with the same motif. Lower = more variable (rank 1 = "
         "highest stdev)."),
        ("INTEGER", "StdevRankTotalNumberByMotif", "Stdev Rank Total",
         "Total number of loci with the same motif used for ranking."),
        ("FLOAT", "StdevRankPercentile", "Stdev Rank Percentile",
         "Fraction of loci with the same motif that have equal or lower stdev. Higher = more variable (99th percentile "
         "= most polymorphic)."),
    ]
    # As for HPRC256 (LPS), the histograms and the total number of loci with the motif can be exported but not filtered
    # on
    return build_exportable_column_entries_from_tuples(
        column_prefix, dataset_label, group,
        [(column_type, name_suffix, display_name_suffix, f"{measure_description} {description}")
         for column_type, name_suffix, display_name_suffix, description in columns],
        ("AlleleHistogram", "BiallelicHistogram", "StdevRankTotalNumberByMotif"))


SPLICEAI_SIMULATED_ALLELES_DESCRIPTION = (
    "SpliceAI (via the SpliceAI-lookup code, GENCODE v50 basic, max distance 10,000 bp, on the transcript the "
    "server selects) scores of simulated alleles at loci with at least 2 distinct HPRC256 allele sizes. Allele "
    "sizes: 2.5pct, 97.5pct and 99.5pct are those percentiles of the HPRC256 total allele lengths; "
    "99.5pct+1xMotifRange, 99.5pct+2xMotifRange and 99.5pct+3xMotifRange are the 99.5th percentile plus 1, 2 or 3 "
    "times the motif's range (the 75th percentile, across loci with the same motif, of the 97.5th minus 2.5th "
    "percentile length). Sizes in increasing order: 2.5pct, 97.5pct, 99.5pct, 99.5pct+1xMotifRange, "
    "99.5pct+2xMotifRange, 99.5pct+3xMotifRange.")

# The part of the UCSC_SegDupMaxSequenceIdentity and Vollger2022_SegDupMaxSequenceIdentity descriptions that is the
# same for both
SEGDUP_MAX_SEQUENCE_IDENTITY_DEFINITION = (
    "Segdups are duplicated regions, mostly 1 kb or longer, whose copies are at least 90% identical. The identity is the fraction of aligned bases that match between the two copies, not counting indels. "
    "The closer it is to 1, the harder it is to tell which copy a sequencing read came from, especially for short "
    "reads. NULL if the TR locus doesn't overlap a segdup. Range: 0.9 to 1.")

# The tissue categories of the tissue expression columns, in their fixed order, as (2-letter code, name). The list
# columns (eg. GTExV10_ExpressedTissueCategoryCodes) hold the codes. The same list, with each source's tissues, is in
# ../data-prep/tissue_expression/tissue_to_tissue_category.tsv; global_constants_tests checks that they match.
TISSUE_CATEGORIES = [
    ("BR", "Brain"), ("NE", "Nerve"), ("MU", "Muscle"), ("HE", "Heart"), ("VE", "Vessels"), ("SK", "Skin"),
    ("DT", "DigestiveTract"), ("SG", "SecretoryGlands"), ("HG", "HormoneGlands"), ("LI", "Liver"), ("LU", "Lung"),
    ("KI", "Kidney"), ("AD", "Adipose"), ("BL", "Blood"), ("SP", "Spleen"), ("TE", "Testis"), ("OV", "Ovary"),
    ("FB", "Fibroblasts"), ("LY", "Lymphocytes"), ("PL", "Placenta"),
]

# The cutoff behind the list and count columns of every tissue expression source
MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED = 0.3

# The GTEx v10 tissues of each tissue category (GTEx's tissue names), from tissue_to_tissue_category.tsv
GTEX_V10_TISSUES_BY_TISSUE_CATEGORY = {
    "Brain": ["Brain - Amygdala", "Brain - Anterior cingulate cortex (BA24)", "Brain - Caudate (basal ganglia)",
              "Brain - Cerebellar Hemisphere", "Brain - Cerebellum", "Brain - Cortex", "Brain - Frontal Cortex (BA9)",
              "Brain - Hippocampus", "Brain - Hypothalamus", "Brain - Nucleus accumbens (basal ganglia)",
              "Brain - Putamen (basal ganglia)", "Brain - Spinal cord (cervical c-1)", "Brain - Substantia nigra"],
    "Nerve": ["Nerve - Tibial"],
    "Muscle": ["Muscle - Skeletal"],
    "Heart": ["Heart - Atrial Appendage", "Heart - Left Ventricle"],
    "Vessels": ["Artery - Aorta", "Artery - Coronary", "Artery - Tibial"],
    "Skin": ["Skin - Not Sun Exposed (Suprapubic)", "Skin - Sun Exposed (Lower leg)"],
    "DigestiveTract": ["Colon - Transverse", "Esophagus - Mucosa", "Small Intestine - Terminal Ileum", "Stomach"],
    "SecretoryGlands": ["Minor Salivary Gland", "Pancreas", "Prostate"],
    "HormoneGlands": ["Adrenal Gland", "Pituitary", "Thyroid"],
    "Liver": ["Liver"],
    "Lung": ["Lung"],
    "Kidney": ["Kidney - Cortex"],
    "Adipose": ["Adipose - Subcutaneous", "Adipose - Visceral (Omentum)"],
    "Blood": ["Whole Blood"],
    "Spleen": ["Spleen"],
    "Testis": ["Testis"],
    "Ovary": ["Ovary"],
    "Fibroblasts": ["Cells - Cultured fibroblasts"],
    "Lymphocytes": ["Cells - EBV-transformed lymphocytes"],
}

# The ENCODE total RNA-seq tissue groups of each tissue category, from tissue_to_tissue_category.tsv, as (tissue
# group, number of experiments, number of donors), from
# ../data-prep/tissue_expression/select_encode_total_rna_seq_tissue_files.py
ENCODE_TOTAL_RNA_TISSUE_GROUPS_BY_TISSUE_CATEGORY = {
    "Brain": [("dorsolateral prefrontal cortex (postnatal)", 120, 118), ("spinal cord (embryonic)", 2, 3),
              ("cerebellum (embryonic)", 1, 2), ("diencephalon (embryonic)", 1, 2), ("frontal cortex (embryonic)", 1, 2),
              ("occipital lobe (embryonic)", 1, 2), ("parietal lobe (embryonic)", 1, 2),
              ("temporal lobe (embryonic)", 1, 2)],
    "Nerve": [("tibial nerve (postnatal)", 4, 4), ("sciatic nerve (postnatal)", 1, 1)],
    "Muscle": [("gastrocnemius medialis (postnatal)", 4, 4), ("psoas muscle (postnatal)", 4, 4),
               ("muscle of leg (embryonic)", 1, 1), ("muscle of trunk (embryonic)", 1, 1),
               ("skeletal muscle tissue (embryonic)", 1, 2)],
    "Heart": [("heart right ventricle (postnatal)", 10, 10), ("heart left ventricle (postnatal)", 9, 9),
              ("right cardiac atrium (postnatal)", 4, 4), ("left cardiac atrium (postnatal)", 2, 2),
              ("right atrium auricular region (postnatal)", 2, 2), ("cardiac septum (postnatal)", 1, 1),
              ("heart (embryonic)", 1, 2), ("heart (postnatal)", 1, 1),
              ("left ventricle myocardium inferior (postnatal)", 1, 1),
              ("left ventricle myocardium superior (postnatal)", 1, 1),
              ("Right ventricle myocardium inferior (postnatal)", 1, 1),
              ("Right ventricle myocardium superior (postnatal)", 1, 1)],
    "Vessels": [("aorta (postnatal)", 2, 2), ("posterior vena cava (postnatal)", 2, 2), ("thoracic aorta (postnatal)", 2, 2),
                ("ascending aorta (postnatal)", 1, 1)],
    "Skin": [("lower leg skin (postnatal)", 4, 4), ("suprapubic skin (postnatal)", 4, 4), ("skin of body (embryonic)", 1, 2)],
    "DigestiveTract": [("esophagus squamous epithelium (postnatal)", 4, 4), ("stomach (postnatal)", 4, 4),
                       ("transverse colon (postnatal)", 4, 4), ("mucosa of descending colon (postnatal)", 3, 3),
                       ("colonic mucosa (postnatal)", 2, 2), ("left colon (postnatal)", 2, 2),
                       ("esophagus mucosa (postnatal)", 1, 1), ("mucosa of gallbladder (postnatal)", 1, 1),
                       ("stomach (embryonic)", 1, 2)],
    "SecretoryGlands": [("pancreas (postnatal)", 6, 6), ("body of pancreas (postnatal)", 2, 2),
                        ("prostate gland (postnatal)", 2, 2)],
    "HormoneGlands": [("adrenal gland (postnatal)", 8, 8), ("thyroid gland (postnatal)", 4, 4),
                      ("adrenal gland (embryonic)", 1, 1), ("thyroid gland (embryonic)", 1, 2)],
    "Liver": [("right lobe of liver (postnatal)", 6, 5), ("left lobe of liver (postnatal)", 1, 1), ("liver (embryonic)", 1, 2),
              ("liver (postnatal)", 1, 2)],
    "Lung": [("upper lobe of left lung (postnatal)", 6, 6), ("lower lobe of left lung (postnatal)", 3, 3),
             ("left lung (postnatal)", 2, 2), ("lower lobe of right lung (postnatal)", 1, 1), ("lung (embryonic)", 1, 2),
             ("lung (postnatal)", 1, 1), ("upper lobe of right lung (postnatal)", 1, 1)],
    "Kidney": [("kidney (postnatal)", 1, 1), ("metanephros (embryonic)", 1, 2)],
    "Adipose": [("omental fat pad (postnatal)", 4, 4), ("subcutaneous adipose tissue (postnatal)", 4, 4),
                ("mesenteric fat pad (postnatal)", 1, 1)],
    "Spleen": [("spleen (postnatal)", 8, 8)],
    "Testis": [("testis (postnatal)", 2, 2)],
    "Ovary": [("ovary (postnatal)", 7, 7)],
    "Placenta": [("placenta (embryonic)", 13, 12)],
}

ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_METRIC_DESCRIPTION = (
    "Based on ENCODE total RNA-seq of 305 human tissue experiments (those in tissue groups assigned to a category, of "
    "ENCODE's 335), from each experiment's own per-transcript TPM "
    "tables (RSEM, GENCODE v29 transcript models): the total TPM (transcripts per million) of every transcript, of any "
    "gene and either strand, whose span extended 1,000 bp upstream of its start overlaps the TR locus, as in the GTEx "
    "v10 columns. An experiment's value is the mean of its replicates, and a tissue group's (a tissue, embryonic or "
    "postnatal) the median of its experiments; many tissue groups have a single experiment. ENCODE's TPM values run "
    "lower than GTEx's for the same gene, because total RNA libraries spend much of their TPM on a few abundant "
    "non-coding RNAs: a gene at 1 TPM in GTEx typically reads about 0.73 (brain) or 0.59 (heart) in ENCODE. NULL for a "
    "locus with no transcript overlapping it or starting within 1,000 bp downstream of it.")

GTEX_V10_TISSUE_EXPRESSION_METRIC_DESCRIPTION = (
    "Based on GTEx v10 RNA-seq (GENCODE v39 transcript models): the total TPM (transcripts per million) of every "
    "transcript, of any gene and either strand, whose span extended 1,000 bp upstream of its start overlaps the TR "
    "locus. It is the same metric for exonic, intronic and promoter loci, so an intronic locus gets the expression of "
    "the transcripts it lies in, and a promoter locus that of the transcripts that start within 1,000 bp downstream of "
    "it. For each tissue, this total is computed per sample and the median is taken across the tissue's samples "
    "(tissues with at least 50 samples). NULL for a locus with no transcript overlapping it or starting within 1,000 "
    "bp downstream of it.")

TISSUE_EXPRESSION_LIST_COLUMN_FILTER_HELP = (
    "To find loci expressed in a category, filter this column with LIKE and the category's code followed by a colon, "
    "for example LIKE %BR:% for Brain (case-sensitive: %br:% and %Brain% find nothing). For two categories, add a "
    "second LIKE condition on this column, or use the categories' number columns with ≥ {cutoff}. For “not expressed "
    "in Brain”, use the Brain number column &lt; {cutoff} rather than NOT LIKE, which also skips loci whose list is "
    "empty.")


def build_tissue_expression_columns(column_prefix, dataset_label, group, metric_description, tissues_by_category,
                                    tissue_unit_description):
    """Returns the MAIN_BIGQUERY_TABLE_COLUMNS entries of one tissue expression source: the list of codes of the
    expressed tissue categories, their count, and one number column per category that has tissues in the source.

    Args:
        column_prefix: prefix of the column names, eg. "GTExV10".
        dataset_label: the source's label on the website, eg. "GTEx v10", which starts each display name.
        group: the column group of the export and custom filter dialogs.
        metric_description: the description of the metric, shared by all the columns.
        tissues_by_category: {category name: the source's tissues in that category}, in TISSUE_CATEGORIES order.
        tissue_unit_description: what a category's tissues are, eg. "tissues" or "tissue groups".
    """
    codes = [code for code, name in TISSUE_CATEGORIES if name in tissues_by_category]
    code_table = ", ".join(f"{code} = {name}" for code, name in TISSUE_CATEGORIES if name in tissues_by_category)
    cutoff = MIN_TPM_TO_CALL_A_TISSUE_EXPRESSED
    list_column = {
        "type": "STRING",
        "name": f"{column_prefix}_ExpressedTissueCategoryCodes",
        "description": (
            f"The tissue categories in which this TR locus is expressed (its {dataset_label} number column for that "
            f"category is at least {cutoff} TPM), as 2-letter codes each followed by a colon, in the fixed order "
            f"{':'.join(codes)}:, for example {codes[0]}:{codes[1]}:{codes[2]}:. The codes: {code_table}. "
            f"Empty both for a locus with no transcript overlapping it or starting within 1,000 bp downstream, and for "
            f"one expressed in no category; "
            f"{column_prefix}_NumExpressedTissueCategories tells them apart. "
            + TISSUE_EXPRESSION_LIST_COLUMN_FILTER_HELP.format(cutoff=cutoff) + " " + metric_description),
        "displayName": f"{dataset_label} Expressed Tissue Categories",
        "allowCustomFilter": True,
        "allowExport": True,
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "group": group,
    }
    other_columns = [
        ("INTEGER", "_NumExpressedTissueCategories", "Num Expressed Tissue Categories",
         f"The number of tissue categories in which this TR locus is expressed: those listed in "
         f"{column_prefix}_ExpressedTissueCategoryCodes, whose number column is at least {cutoff} TPM. 0 to "
         f"{len(codes)}. NULL for a locus with no transcript overlapping it or starting within 1,000 bp downstream, so "
         f"0 means the locus is in or near transcripts that are below {cutoff} TPM in every category. "
         + metric_description),
    ] + [
        ("FLOAT", f"_{name}_TranscriptsSpanningLocusTPM", f"{name} TPM",
         f"The highest value among the {name} category's {tissue_unit_description} ({'; '.join(tissues)}). "
         + metric_description)
        for name, tissues in tissues_by_category.items()
    ]
    return [list_column] + build_exportable_column_entries_from_tuples(
        column_prefix, dataset_label, group, other_columns, name_suffixes_of_columns_without_custom_filter=[])

MAIN_BIGQUERY_TABLE_COLUMNS = [
    # Core locus identifiers
    {
        "type": "INTEGER",
        "name": "id",
        "mode": "REQUIRED",
        "description": "Auto-incrementing unique identifier for each row in the database.",
    },
    {
        "type": "INTEGER",
        "name": "chrom_index",
        "mode": "REQUIRED",
        "description": "Numeric chromosome index (1-22, 23=X, 24=Y, 25=MT) used for partitioning and sorting.",
    },
    {
        "type": "STRING",
        "name": "chrom",
        "mode": "REQUIRED",
        "description": "Chromosome name without 'chr' prefix (e.g., '1', '2', 'X', 'Y', 'MT').",
        "displayName": "Chromosome",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
        "exportColumn": "CONCAT('chr', chrom) AS chrom",
    },
    {
        "type": "INTEGER",
        "name": "start_0based",
        "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL,
        "mode": "REQUIRED",
        "description": "0-based start coordinate of the TR locus in hg38.",
        "displayName": "Start (0-based)",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "INTEGER",
        "name": "end_1based",
        "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL,
        "mode": "REQUIRED",
        "description": "1-based end coordinate of the TR locus in hg38 (half-open interval).",
        "displayName": "End (1-based)",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "ReferenceRegion",
        "plotAxisType": None,
        "mode": "REQUIRED",
        "description": "Genomic coordinates of the TR locus in the hg38 reference genome. Example: chr1:94418421-94418442",
        "displayName": "Reference Region",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "LocusId",
        "plotAxisType": None,
        "description": "A unique identifier for this TR locus in hg38, formatted as chrom-start-end-motif.",
        "displayName": "Locus ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "INTEGER",
        "name": "ReferenceRegionSize",
        "description": "Size of the TR locus in base pairs (end_1based - start_0based).",
        "displayName": "Locus Size (bp)",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "INTEGER",
        "name": "MotifSize",
        "description": "Length of the repeat motif in base pairs.",
        "displayName": "Motif Size",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "ReferenceMotif",
        "description": "The repeat motif sequence as it appears in hg38.",
        "displayName": "Motif",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "CanonicalMotif",
        "description": (
            "The repeat motif in hg38, normalized by computing all cyclic rotations of the motif "
            "and its reverse complement, and then selecting the one that is alphabetically first. "
            "For example, the canonical version of CTG is AGC."
        ),
        "displayName": "Canonical Motif",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "INTEGER",
        "name": "NumRepeatsInReference",
        "description": (
            "Number of repeats calculated by taking the width of the TR locus reference interval "
            "and dividing it by the motif size, then rounding down to the nearest integer."
        ),
        "displayName": "# Repeats in Reference",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "FLOAT",
        "name": "ReferenceRepeatPurity",
        "description": (
            "The fraction of bases within the TR locus reference sequence that match perfect repeats "
            "of the specified motif. For example, CAG.CAG.CAG has purity = 1.0, while CAG.CAA.CAG "
            "has purity = 0.89. Range: 0 to 1."
        ),
        # The website shows purity as a percentage, while the table and the downloads keep the fraction
        "displayAsPercentage": True,
        "descriptionOnWebsite": (
            "The percentage of bases within the TR locus reference sequence that match perfect repeats of the "
            "specified motif. For example, CAG.CAG.CAG has purity = 100%, while CAG.CAA.CAG has purity = 89%."
            "<br /><br /><b>Range:</b> 0% to 100%"
        ),
        "displayName": "Repeat Purity",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },

    # Highest purity motif fields
    {
        "type": "STRING",
        "name": "HighestPurityMotif",
        "description": "The motif that achieves the highest purity score at this locus (may differ from ReferenceMotif).",
    },
    {
        "type": "FLOAT",
        "name": "HighestPurityMotifPurity",
        "description": "The purity score achieved by the HighestPurityMotif. Range: 0 to 1.",
    },
    {
        "type": "FLOAT",
        "name": "HighestPurityMotifQuality",
        "description": "Quality score for the HighestPurityMotif assignment.",
    },

    # Locus quality and context
    {
        "type": "INTEGER",
        "name": "NsInFlanks",
        "description": "Number of N bases within the flanking regions of this locus. Used to filter loci for tools like ExpansionHunter that don't support Ns in flanks.",
        "displayName": "Ns in Flanks",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "INTEGER",
        "name": "TRsInRegion",
        "description": "Number of TR loci in the vicinity of this locus that are separated from each other by no more than 6bp of spacer sequence.",
        "displayName": "Nearby TRs",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "Source",
        "description": "TRExplorer catalog version and the source catalog that contributed this TR locus to the TRExplorer catalog.",
        "displayName": "Source",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },

    # Overlap group ID for deduplication
    {
        "type": "INTEGER",
        "name": "OverlapGroupId",
        "plotAxisType": None,
        "description": "Group ID shared by each set of overlapping TR loci. NULL for TR loci that don't overlap another TR locus.",
        "displayName": "Overlap Group ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },

    # Source catalog membership flags
    {
        "type": "STRING",
        "name": "FoundInKnownDiseaseAssociatedLoci",
        "description": "Whether this locus was found in the known disease-associated loci catalog.",
    },
    {
        "type": "STRING",
        "name": "FoundInIllumina174kPolymorphicTRs",
        "description": "Whether this locus was found in the Illumina 174k polymorphic TR catalog.",
    },
    {
        "type": "STRING",
        "name": "FoundInPerfectRepeatsInReference",
        "description": "Whether this locus was found in the perfect repeats in reference catalog.",
    },
    {
        "type": "STRING",
        "name": "FoundInPolymorphicTRsInT2TAssemblies",
        "description": "Whether this locus was found in the polymorphic TRs in T2T assemblies catalog.",
    },
    {
        "type": "INTEGER",
        "name": "FoundInGangSTRCatalog",
        "description": "Whether this locus was found in the GangSTR v17 catalog (1 = yes, NULL = no).",
    },

    # Mappability
    {
        "type": "FLOAT",
        "name": "LeftFlankMappability",
        "description": "UCSC 36-mer mappability score for the left flanking region. Range: 0 to 1.",
    },
    {
        "type": "FLOAT",
        "name": "RightFlankMappability",
        "description": "UCSC 36-mer mappability score for the right flanking region. Range: 0 to 1.",
    },
    {
        "type": "FLOAT",
        "name": "FlanksAndLocusMappability",
        "description": "UCSC 36-mer mappability scores averaged across the TR locus and ± 150bp of its flanking sequences. Range: 0 to 1.",
        "displayName": "Mappability",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_CORE,
    },

    # Variation clusters
    {
        "type": "STRING",
        "name": "VariationCluster",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": (
            "Genomic interval of the variation cluster containing this locus, if any. "
            "Variation Clusters (VCs) are genomic intervals that contain one or more TRs "
            "embedded within a wider region that harbors multiple common polymorphisms."
        ),
        "displayName": "Variation Cluster Interval",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "VariationClusterId",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated list of locus IDs of all TR loci in the variation cluster.",
        "displayName": "Variation Cluster ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "VariationClusterMotifs",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated list of unique motifs of TR loci in the variation cluster.",
        "displayName": "Variation Cluster Motifs",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "INTEGER",
        "name": "VariationClusterSizeDiff",
        "description": "Size difference in bp between the variation cluster interval and the reference repeat interval.",
        "displayName": "VC Size Diff",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "VariationClusterFilterReason",
        "description": "Reason why this locus was excluded from the variation cluster analysis.",
        "displayName": "VC Filter Reason",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },

    # Disease association
    {
        "type": "STRING",
        "name": "KnownDiseaseAssociatedLocus",
        "description": "Name of the known disease-associated locus if this TR overlaps one.",
        "displayName": "Known Disease Locus",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "KnownDiseaseAssociatedMotif",
        "description": "The pathogenic repeat motif at the known disease-associated locus.",
        "displayName": "Known Disease Motif",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "DiseaseInfo",
        "description": "JSON object containing detailed disease information including LocusId, STRchiveId, STRipyId, and disease names.",
    },

    # Gene annotations - Gencode
    {
        "type": "STRING",
        "name": "GencodeGeneRegion",
        "description": f"The most significant gene region that overlaps the TR locus in Gencode v50 (comprehensive), {GENE_REGION_PRIORITY}.",
        "displayName": "Gencode Gene Region",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "GencodeGeneName",
        "description": "Gencode v50 (comprehensive) gene name",
        "displayName": "Gencode Gene Name",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "GencodeGeneId",
        "description": "Gencode v50 (comprehensive) gene ID (ENSG)",
        "displayName": "Gencode Gene ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "GencodeTranscriptId",
        "description": "Gencode v50 (comprehensive) transcript ID (ENST)",
        "displayName": "Gencode Transcript ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },

    # Gene annotations - RefSeq
    {
        "type": "STRING",
        "name": "RefseqGeneRegion",
        "description": f"The most significant RefSeq gene region that overlaps the TR locus, {GENE_REGION_PRIORITY}.",
        "displayName": "RefSeq Gene Region",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "RefseqGeneName",
        "description": "RefSeq gene name",
        "displayName": "RefSeq Gene Name",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "RefseqGeneId",
        "description": "RefSeq gene ID",
        "displayName": "RefSeq Gene ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "RefseqTranscriptId",
        "description": "RefSeq transcript ID",
        "displayName": "RefSeq Transcript ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },

    # Gene annotations - MANE
    {
        "type": "STRING",
        "name": "ManeGeneRegion",
        "description": f"The most significant gene region that overlaps the TR locus in MANE v1.4, {GENE_REGION_PRIORITY}.",
        "displayName": "MANE Gene Region",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "ManeGeneName",
        "description": "MANE v1.4 gene name",
        "displayName": "MANE Gene Name",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "ManeGeneId",
        "description": "MANE v1.4 gene ID",
        "displayName": "MANE Gene ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "ManeTranscriptId",
        "description": "MANE v1.4 transcript ID",
        "displayName": "MANE Transcript ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },

    # Filled by add_or_update_motif_amino_acids_columns_in_catalog_table.py from the TSV written by
    # ../data-prep/protein_domains/build_motif_amino_acids_for_catalog_loci.py
    {
        "type": "STRING",
        "name": "MotifAminoAcids",
        "description": (
            "The amino acid sequence encoded by the motif that spans the longest uninterrupted stretch of repeats "
            "within the reference amino acid sequence (e.g. Gln for the CAG repeat in HTT). Gln x 3 means "
            "Gln-Gln-Gln, and (Gln-Ala) x 2 means Gln-Ala-Gln-Ala. In interrupted repeats, it can differ from what "
            "the catalog motif codes for. The value is empty if the locus has no such repeat, if it isn't in a "
            "protein coding region, or if the motif size isn't a multiple of 3bp. The reading frame is based on the "
            "MANE or Ensembl canonical transcript or, if the value ends with “(minor isoform)”, on the longest "
            "isoform in which the locus sits inside a coding region."),
        "displayName": "Motif AA",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "FLOAT",
        "name": "AminoAcidPurity",
        "description": (
            "The purity of repeats of the amino acid sequence motif specified in the Motif AA column. For example, "
            "Gln-Gln-Gln-Gln has purity = 1.0, while Gln-Gln-Gln-His has purity = 0.75. Range: 0 to 1."),
        # Shown as a percentage, like ReferenceRepeatPurity
        "displayAsPercentage": True,
        "descriptionOnWebsite": (
            "The purity of repeats of the amino acid sequence motif specified in the Motif AA column. For example, "
            "Gln-Gln-Gln-Gln has purity = 100%, while Gln-Gln-Gln-His has purity = 75%."
            "<br /><br /><b>Range:</b> 0% to 100%"),
        "displayName": "AA Purity",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_GENE_ANNOTATIONS,
    },

    # Gene annotations - Pfam and MobiDB-lite, filled by add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py
    # from the TSV written by ../data-prep/protein_domains/build_pfam_and_mobidblite_annotations_for_catalog_loci.py
    {
        "type": "STRING",
        "name": "PfamDomains",
        "description": (
            "Pfam domains that overlap the TR locus, shown as their Pfam accession, short name, type (in square "
            "brackets), and amino acid range. For example: PF20926 Htt_N-HEAT_1 [Repeat] (aa 132-282). Multiple "
            "domains are separated by ; and listed in order of their start positions in the protein. The possible "
            "types are Domain, Family, Repeat, Motif, Coiled-coil, and Disordered."),
        "displayName": "Pfam Domains",
        "allowCustomFilter": True,
        "allowExport": True,
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "MobiDBLiteDisorderedRegions",
        "description": (
            "Disordered regions that overlap the TR locus based on MobiDB-lite, which combines the results of several "
            "disorder predictors. Each region is listed by its amino acid range (for example, aa 14-85). Multiple "
            "regions are separated by ; while overlapping regions are merged into a single range."),
        "displayName": "Disordered Regions",
        "allowCustomFilter": True,
        "allowExport": True,
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "PfamAndMobiDBLiteProteinId",
        "description": (
            "The Ensembl protein used to annotate the Pfam Domains and Disordered Regions, along with why this protein "
            "was selected out of the set of proteins produced by the given gene. For example: ENSP00000347184 (MANE "
            "Select). The protein is chosen from among the gene's GENCODE v50 protein-coding regions which overlap the "
            "TR locus. The selection follows this priority:"
            "<ul><li>MANE Select</li><li>MANE Plus Clinical</li><li>Ensembl canonical</li>"
            "<li>Longest protein isoform</li></ul>"),
        "displayName": "Pfam/MobiDB Protein",
        "allowCustomFilter": True,
        "allowExport": True,
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "group": GROUP_GENE_ANNOTATIONS,
    },
    {
        "type": "STRING",
        "name": "PfamDomainDetails",
        "description": "JSON list with the details of each Pfam match in PfamDomains (accession, short name, "
                       "description, type, amino acid range and genomic span), which the website's popups show.",
    },
    {
        "type": "STRING",
        "name": "MobiDBLiteDisorderedRegionDetails",
        "description": "JSON list with the details of each disordered region in MobiDBLiteDisorderedRegions (amino "
                       "acid range and genomic span), which the website's popups show.",
    },
    # Filled by add_or_update_protein_structure_details_column_in_catalog_table.py
    {
        "type": "STRING",
        "name": "ProteinStructureDetails",
        "description": "JSON with the TR's place on the UniProt Swiss-Prot sequence of the protein in "
                       "PfamAndMobiDBLiteProteinId, and up to 10 experimental PDB structures whose resolved residues "
                       "include part of the TR, which the locus page's Protein Structure section draws.",
    },

    # Illumina174k / 1kGP data
    {
        "type": "STRING",
        "name": "AlleleFrequenciesFromIllumina174k",
        "description": "Allele frequencies based on ExpansionHunter calls in 2,504 short-read genomes from 1kGP.",
        "displayName": "1kGP Allele Frequencies",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "FLOAT",
        "name": "StdevFromIllumina174k",
        "description": "Standard deviation of the allele frequency distribution based on ExpansionHunter calls in 2,504 short-read genomes from 1kGP.",
        "displayName": "1kGP Stdev",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },

    # T2T assemblies data: kept in the table, but no longer offered on the website
    {
        "type": "STRING",
        "name": "AlleleFrequenciesFromT2TAssemblies",
        "description": "Allele frequencies based on assembly-to-hg38 alignments of 78 diploid T2T assemblies.",
        "displayName": "T2T Allele Frequencies",
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "FLOAT",
        "name": "StdevFromT2TAssemblies",
        "description": "Standard deviation of the allele frequency distribution based on assembly-to-hg38 alignments of 78 diploid T2T assemblies.",
        "displayName": "T2T Stdev",
        "group": GROUP_ADDITIONAL_LAYERS,
    },

    # TenK10K data
    {
        "type": "STRING",
        "name": "TenK10K_AlleleHistogram",
        "description": "Allele frequencies based on ExpansionHunter calls in 1,925 short-read genomes from the TenK10K Phase 1 dataset.",
        "displayName": "TenK10K Allele Histogram",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "STRING",
        "name": "TenK10K_BiallelicHistogram",
        "description": "Biallelic genotype histogram from TenK10K Phase 1 short-read genomes.",
        "displayName": "TenK10K Biallelic Histogram",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_MinAllele",
        "description": "Minimum allele size observed in TenK10K Phase 1.",
        "displayName": "TenK10K Min Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_ModeAllele",
        "description": "Mode (most common) allele size in TenK10K Phase 1.",
        "displayName": "TenK10K Mode Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "FLOAT",
        "name": "TenK10K_Stdev",
        "description": "Standard deviation of allele sizes in TenK10K Phase 1.",
        "displayName": "TenK10K Stdev",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "FLOAT",
        "name": "TenK10K_Median",
        "description": "Median allele size in TenK10K Phase 1.",
        "displayName": "TenK10K Median",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "FLOAT",
        "name": "TenK10K_99thPercentile",
        "description": "99th percentile allele size in TenK10K Phase 1.",
        "displayName": "TenK10K 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_MaxAllele",
        "description": "Maximum allele size observed in TenK10K Phase 1.",
        "displayName": "TenK10K Max Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "FLOAT",
        "name": "TenK10K_ShortAllele99thPercentile",
        "description": "99th percentile of the shorter-of-paired allele size per sample in TenK10K Phase 1.",
        "displayName": "TenK10K Short Allele 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_ShortAlleleMax",
        "description": "Maximum shorter-of-paired allele size per sample in TenK10K Phase 1.",
        "displayName": "TenK10K Short Allele Max",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_UniqueAlleleLengths",
        "description": "Number of unique allele lengths observed in TenK10K Phase 1.",
        "displayName": "TenK10K Unique Allele Lengths",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_NumCalledAlleles",
        "description": "Total number of alleles called in TenK10K Phase 1.",
        "displayName": "TenK10K Num Called",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_StdevRankByMotif",
        "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL,
        "description": "Rank of this locus by standard deviation among all loci with the same motif in TenK10K Phase 1. Lower = more variable (rank 1 = highest stdev).",
        "displayName": "TenK10K Stdev Rank",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "INTEGER",
        "name": "TenK10K_StdevRankTotalNumberByMotif",
        "description": "Total number of loci with the same motif used for ranking in TenK10K Phase 1.",
        "displayName": "TenK10K Stdev Rank Total",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },
    {
        "type": "FLOAT",
        "name": "TenK10K_StdevRankPercentile",
        "description": "Fraction of loci with the same motif that have equal or lower stdev. Higher = more variable (99th percentile = most polymorphic).",
        "displayName": "TenK10K Stdev Rank Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_TENK10K,
    },

    # HPRC256 data
    {
        "type": "STRING",
        "name": "HPRC256_AlleleHistogram",
        "description": "Allele frequencies based on TRGT calls in 256 PacBio HiFi samples from the Human Pan-genome Reference Consortium (HPRC). Allele sizes are each allele's longest pure segment (LPS): the largest number of consecutive exact repeat copies of the catalog motif in the allele, counted using <a href='https://github.com/broadinstitute/strict-lps' target='_blank'>strict-lps</a>.",
        "displayName": "HPRC256:LPS Allele Histogram",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "STRING",
        "name": "HPRC256_BiallelicHistogram",
        "description": "Biallelic genotype histogram from HPRC 256 PacBio samples.",
        "displayName": "HPRC256:LPS Biallelic Histogram",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_MinAllele",
        "description": "Minimum allele size (LPS) observed in HPRC256.",
        "displayName": "HPRC256:LPS Min Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_ModeAllele",
        "description": "Mode (most common) allele size (LPS) in HPRC256.",
        "displayName": "HPRC256:LPS Mode Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_Stdev",
        "description": "Standard deviation of allele sizes (LPS) in HPRC256.",
        "displayName": "HPRC256:LPS Stdev",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_Median",
        "description": "Median allele size (LPS) in HPRC256.",
        "displayName": "HPRC256:LPS Median",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_99thPercentile",
        "description": "99th percentile allele size (LPS) in HPRC256.",
        "displayName": "HPRC256:LPS 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_MaxAllele",
        "description": "Maximum allele size (LPS) observed in HPRC256.",
        "displayName": "HPRC256:LPS Max Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_ShortAllele99thPercentile",
        "description": "99th percentile of the shorter-of-paired allele size (LPS) per sample in HPRC256.",
        "displayName": "HPRC256:LPS Short Allele 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_ShortAlleleMax",
        "description": "Maximum shorter-of-paired allele size (LPS) per sample in HPRC256.",
        "displayName": "HPRC256:LPS Short Allele Max",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_HemiAllele99thPercentile",
        "description": "99th percentile allele size (LPS) among male samples only, for loci on chrX or chrY (hemizygous calls) in HPRC256. Null for autosomal loci.",
        "displayName": "HPRC256:LPS Hemi Allele 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_HemiAlleleMax",
        "description": "Maximum allele size (LPS) among male samples only, for loci on chrX or chrY (hemizygous calls) in HPRC256. Null for autosomal loci.",
        "displayName": "HPRC256:LPS Hemi Allele Max",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    *build_exportable_column_entries_from_tuples(
        "HPRC256_", "HPRC256:LPS", GROUP_POLYMORPHISM_HPRC256,
        [(column_type, name_suffix, display_name_suffix,
          f"{description} Based on the HPRC256 longest pure segment (LPS) calls.")
         for column_type, name_suffix, display_name_suffix, description
         in list_short_and_hemizygous_allele_columns_other_than_99th_percentile_and_max()],
        name_suffixes_of_columns_without_custom_filter=()),
    {
        "type": "INTEGER",
        "name": "HPRC256_UniqueAlleleLengths",
        "description": "Number of unique LPS allele lengths observed in HPRC256.",
        "displayName": "HPRC256:LPS Unique Allele Lengths",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_NumCalledAlleles",
        "description": "Total number of alleles called in HPRC256.",
        "displayName": "HPRC256:LPS Num Called",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_StdevRankByMotif",
        "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL,
        "description": "Rank of this locus by standard deviation among all loci with the same motif in HPRC256. Lower = more variable (rank 1 = highest stdev).",
        "displayName": "HPRC256:LPS Stdev Rank",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_StdevRankTotalNumberByMotif",
        "description": "Total number of loci with the same motif used for ranking in HPRC256.",
        "displayName": "HPRC256:LPS Stdev Rank Total",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "FLOAT",
        "name": "HPRC256_StdevRankPercentile",
        "description": "Fraction of loci with the same motif that have equal or lower stdev. Higher = more variable (99th percentile = most polymorphic).",
        "displayName": "HPRC256:LPS Stdev Rank Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_NumIntervalsThatIncludeThisLocusId",
        "description": "Number of distinct TRGT catalog intervals in the HPRC256 data that contain this LocusId. 1 = locus only genotyped as a standalone TR. >1 = also genotyped as part of one or more variation clusters.",
        "displayName": "HPRC256:LPS # Intervals",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "STRING",
        "name": "HPRC256_NarrowestInterval",
        "description": "The TRGT catalog interval (chrom:vcf_start_0based-vcf_end_1based) whose HPRC256 stats are embedded in the catalog row's HPRC256_* summary columns. This is the narrowest interval containing this LocusId.",
        "displayName": "HPRC256:LPS Narrowest Interval",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_ReferenceLPSRepeatCount",
        "description": "Longest pure segment (LPS) of the motif in the hg38 reference allele of HPRC256_NarrowestInterval, counted the same way as the HPRC256 alleles: the largest number of consecutive exact copies of the motif. This is where the HPRC256:LPS allele histograms mark the reference allele.",
        "displayName": "HPRC256:LPS Reference Repeat Count",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "STRING",
        "name": "HPRC256_AlleleSizeAndPurityDistribution",
        "description": "Joint distribution of allele size (repeat count) and allele purity from TRGT calls in 256 HPRC PacBio HiFi samples. Format: repeat_count/purity:count pairs.",
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "STRING",
        "name": "HPRC256_AlleleSizeAndMethylationDistribution",
        "description": "Joint distribution of allele size (repeat count) and methylation from TRGT calls in 256 HPRC PacBio HiFi samples. Format: repeat_count/methylation:count pairs.",
        "group": GROUP_POLYMORPHISM_HPRC256,
    },
    {
        "type": "STRING",
        "name": "HPRC256_MethylationInterval",
        "description": "The TRGT catalog interval (chrom:vcf_start_0based-vcf_end_1based) that HPRC256_AlleleSizeAndMethylationDistribution comes from. This is HPRC256_NarrowestInterval, except for loci with no methylation data at that interval, whose distribution comes from the narrowest interval that has it.",
        "displayName": "HPRC256 Methylation Interval",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256,
    },

    # HPRC256 data based on each allele's total length instead of its longest pure segment, from
    # ../data-prep/generate_total_allele_length_tables.sh
    *build_allele_size_statistics_and_stdev_rank_columns("HPRC256TotalLength_", "HPRC256:Length",
                                                         HPRC256_TOTAL_LENGTH_DESCRIPTION,
                                                         GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH),
    {
        "type": "STRING",
        "name": "HPRC256TotalLength_Interval",
        "description": HPRC256_TOTAL_LENGTH_DESCRIPTION + " The TRGT interval (chrom:vcf_start_0based-vcf_end_1based) the allele lengths were measured over: the variation cluster's span for a locus in a variation cluster, otherwise the locus itself.",
        "displayName": "HPRC256:Length Interval",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH,
    },

    # AoU1 (All of Us phase 1) data
    {
        "type": "INTEGER",
        "name": "AoU1_MinAllele",
        "description": f"Minimum allele size (LPS) observed in AoU1 (All of Us phase 1: 1,027 African American participants). {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS Min Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "INTEGER",
        "name": "AoU1_ModeAllele",
        "description": f"Mode (most common) allele size (LPS) in AoU1. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS Mode Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_Stdev",
        "description": f"Standard deviation of allele sizes (LPS) in AoU1. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS Stdev",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_Median",
        "description": f"Median allele size (LPS) in AoU1. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS Median",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_99thPercentile",
        "description": f"99th percentile allele size (LPS) in AoU1. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS 99th Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "INTEGER",
        "name": "AoU1_MaxAllele",
        "description": f"Maximum allele size (LPS) observed in AoU1. {AOU_LPS_MOTIF_MATCHING_ALLELES_NOTE}.",
        "displayName": "AoU1:LPS Max Allele",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "INTEGER",
        "name": "AoU1_NumCalledAlleles",
        "description": "Total number of alleles called in AoU1, whatever their LPS motif.",
        "displayName": "AoU1:LPS Num Called",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "INTEGER",
        "name": "AoU1_StdevRankByMotif",
        "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL,
        "description": "Rank of this locus by standard deviation among all loci with the same motif in AoU1. Lower = more variable (rank 1 = highest stdev).",
        "displayName": "AoU1:LPS Stdev Rank",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "INTEGER",
        "name": "AoU1_StdevRankTotalNumberByMotif",
        "description": "Total number of loci with the same motif used for ranking in AoU1.",
        "displayName": "AoU1:LPS Stdev Rank Total",
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_StdevRankPercentile",
        "description": "Fraction of loci with the same motif that have equal or lower stdev. Higher = more variable (1.00 = the highest stdev among loci with the same canonical motif).",
        "displayName": "AoU1:LPS Stdev Rank Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "STRING",
        "name": "AoU1_VariationClusterSpan",
        "description": describe_aou_variation_cluster_span_column("AoU1:LPS"),
        "displayName": "AoU1:LPS Variation Cluster Span",
        "allowCustomFilter": False,
        "allowExport": True,
        "group": GROUP_POLYMORPHISM_AOU1,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_OE_Length",
        "description": "Observed / Expected TR length metric from the TR constraint model (Danzi et al. 2025).",
        "displayName": "Constraint: O/E Length",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "FLOAT",
        "name": "AoU1_OE_LengthPercentile",
        "description": "Observed / Expected TR length metric displayed as a percentile rank relative to all other TR loci in the catalog.",
        "displayName": "Constraint: O/E Length Percentile",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },

    # AoU2Mid, AoU2MidTotalLength, AoU2High and AoU2HighTotalLength (All of Us phase 2) data
    *build_aou2_dataset_columns("AoU2Mid_", "AoU2Mid:LPS", AOU2_MID_SAMPLES_DESCRIPTION,
                                AOU2_LPS_MEASURE_DESCRIPTION, GROUP_POLYMORPHISM_AOU2_MID),
    *build_aou2_dataset_columns("AoU2MidTotalLength_", "AoU2Mid:Length", AOU2_MID_SAMPLES_DESCRIPTION,
                                AOU2_TOTAL_LENGTH_MEASURE_DESCRIPTION, GROUP_POLYMORPHISM_AOU2_MID_TOTAL_LENGTH),
    *build_aou2_dataset_columns("AoU2High_", "AoU2High:LPS", AOU2_HIGH_SAMPLES_DESCRIPTION,
                                AOU2_LPS_MEASURE_DESCRIPTION, GROUP_POLYMORPHISM_AOU2_HIGH,
                                short_allele_measure_description=AOU2_HIGH_SHORT_ALLELE_LPS_MEASURE_DESCRIPTION),
    *build_aou2_dataset_columns("AoU2HighTotalLength_", "AoU2High:Length", AOU2_HIGH_SAMPLES_DESCRIPTION,
                                AOU2_TOTAL_LENGTH_MEASURE_DESCRIPTION, GROUP_POLYMORPHISM_AOU2_HIGH_TOTAL_LENGTH,
                                short_allele_measure_description=AOU2_HIGH_SHORT_ALLELE_TOTAL_LENGTH_MEASURE_DESCRIPTION),

    # RepeatMasker and non-coding annotations
    {
        "type": "STRING",
        "name": "RepeatMaskerIntervals",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "UCSC Repeat Masker intervals that overlap the TR locus",
        "displayName": "RepeatMasker Intervals",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },
    {
        "type": "STRING",
        "name": "NonCodingAnnotations",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Non-coding annotations from various sources collected by the Talkowski Lab",
        "displayName": "Non-coding Annotations",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS,
    },

    # Vamos data
    {
        "type": "STRING",
        "name": "VamosUniqueMotifs",
        "description": "Unique motifs detected at this locus by the Vamos v2.1 pipeline when applied to HPRC assemblies.",
        "displayName": "Vamos Unique Motifs",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "STRING",
        "name": "VamosEfficientMotifs",
        "description": "Efficient motif representation for Vamos genotyping.",
        "displayName": "Vamos Efficient Motifs",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "STRING",
        "name": "VamosMotifFrequencies",
        "description": "Different motifs and their frequencies detected at this locus by Vamos v2.1 in 94 HPRC assemblies.",
        "displayName": "Vamos Motif Frequencies",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "INTEGER",
        "name": "VamosNumUniqueMotifs",
        "description": "Number of unique motifs detected by Vamos at this locus.",
        "displayName": "Vamos Num Unique Motifs",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },

    # HPRC256 motif counts, from ../data-prep/hprc-lps/compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py
    {
        "type": "STRING",
        "name": "HPRC256_MotifFrequencies",
        "description": "The motifs found within the consensus allele sequences of the locus's narrowest TRGT interval (HPRC256_NarrowestInterval) in the HPRC256 data (256 PacBio HiFi samples), and how many times each motif was observed, represented as 'motif:count' pairs. When that interval is wider than the locus (e.g. a variation cluster), the counts can include the motifs of neighboring repeats. Each allele sequence was decomposed into repeats using TRViz, except at loci whose motifs are all 1 or 2 bp long, where a simpler splitter divides the sequence into motif copies.",
        "displayName": "HPRC256 Motif Frequencies",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_NumUniqueMotifs",
        "description": "The number of different motifs that make up at least 0.15% of the pieces counted in HPRC256_MotifFrequencies (0.2% or more when rounded to 0.1%), not counting “other”. This includes any such motifs beyond the 100 that HPRC256_MotifFrequencies lists.",
        "displayName": "HPRC256 Num Unique Motifs",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "INTEGER",
        "name": "HPRC256_NumHaplotypesCountedInMotifFrequencies",
        "description": "The number of HPRC256 haplotypes whose alleles were counted in HPRC256_MotifFrequencies. Alleles that couldn't be split (for example, because they were too long), and alleles that hold only partial copies of a motif at their ends, which aren't counted, are left out.",
        "displayName": "HPRC256 Num Haplotypes In Motif Frequencies",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    # Asm305 motif counts, from
    # ../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py
    {
        "type": "STRING",
        "name": "Asm305_MotifFrequencies",
        "description": "The motifs found within the allele sequences at this locus in the Asm305 data and how many times each was observed, represented as 'motif:count' pairs. Each allele is the assembly sequence between the locus's start and end coordinates. Allele sequences were decomposed into repeats using TRViz, except at loci whose motifs are all 1 or 2 bp long, where a simpler splitter divides the sequence into motif copies.",
        "displayName": "Asm305 Motif Frequencies",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "INTEGER",
        "name": "Asm305_NumUniqueMotifs",
        "description": "The number of different motifs that make up at least 0.15% of the pieces counted in Asm305_MotifFrequencies (0.2% or more when rounded to 0.1%), not counting “other”. This includes any such motifs beyond the 100 that Asm305_MotifFrequencies lists.",
        "displayName": "Asm305 Num Unique Motifs",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "INTEGER",
        "name": "Asm305_NumHaplotypesCountedInMotifFrequencies",
        "description": "The number of Asm305 assembly haplotypes whose alleles were counted in Asm305_MotifFrequencies: at most 2 for each genome with a call at this locus, or 1 on chrX and chrY outside the pseudoautosomal regions in male genomes. Alleles that couldn't be split (for example, because they were too long), and alleles that hold only partial copies of a motif at their ends, which aren't counted, are left out.",
        "displayName": "Asm305 Num Haplotypes In Motif Frequencies",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    # Asm305 allele size statistics, from the same script as the Asm305 motif counts, and the standard deviations' ranks
    # among the loci with the same motif, which bigquery_loader_utils.parse_asm305_allele_size_histograms_and_statistics_tsv
    # computes
    *build_allele_size_statistics_and_stdev_rank_columns("Asm305_", "Asm305:LPS", ASM305_LPS_DESCRIPTION,
                                                         GROUP_POLYMORPHISM_ASM305),
    *build_allele_size_statistics_and_stdev_rank_columns("Asm305TotalLength_", "Asm305:Length",
                                                         ASM305_TOTAL_LENGTH_DESCRIPTION,
                                                         GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH),
    {
        "type": "INTEGER",
        "name": "IncludeInVamosCatalog",
        "description": "Whether this locus should be included in Vamos catalog exports (1 = yes). Excludes overlapping loci since Vamos doesn't support them.",
        "displayName": "Include In Vamos Catalog",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },

    # The best matching gnomAD long-read (gnomAD-LR) locus, from the TSV written by
    # ../data-prep/gnomad_lr_locus_matching/match_catalog_loci_to_gnomad_lr_loci.py, which load_bigquery_main_table.py
    # loads (--gnomad-locus-id-tsv) and add_gnomad_locus_id_column_to_catalog_table.py fills in an existing table. The
    # locus page selects this column for every locus, so the table the website queries must have it before the website
    # pages that use it are published.
    {
        "type": "STRING",
        "name": "GnomADLocusId",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": (
            "Id of the gnomAD long-read (gnomAD-LR) tandem repeat locus that best matches this TR locus, for linking "
            "to its page in the gnomAD-LR browser. The gnomAD-LR loci are the tandem repeat calls in the All of Us "
            "cohort of gnomAD-LR release 0.1, which came from the TRExplorer v1.0.1 and Vamos v2.1 catalogs. A "
            "gnomAD-LR locus matches when the Jaccard index of the two intervals (their overlap divided by their "
            "combined span) is above 0.66, and their motifs have the same canonical form (motifs up to 6 bp) or the "
            "same length (longer motifs). When several match, the one with the same id is chosen, otherwise the one "
            "with the highest Jaccard index. Where gnomAD-LR genotyped several adjacent loci together, the id lists "
            "all of them, joined with +. NULL if no gnomAD-LR locus matches."),
        "displayName": "gnomAD-LR Locus ID",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },

    # sc-eTRs from Tanudisastro et al. 2026 (Nature), from ../data-prep/literature_review/Tanudisastro_2024/. The column
    # names keep the year of the paper's first preprint (2024) so that existing links, filters and exports still work.
    {
        "type": "STRING",
        "name": "Tanudisastro2024_SignificantCellTypes",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated list of the immune cell types in which this TR's length is associated with the expression of a nearby gene (a single-cell expression TR locus, or sc-eTR), most significant first, from Tanudisastro et al. 2026 (Nature), which tested 28 immune cell types from 1,925 individuals in the TenK10K cohort. Includes the associations with gene-level FDR < 5% in the paper's Supplementary Table 1, and the fine-mapped associations in its Supplementary Table 6.",
        "displayName": "sc-eTRs: Cell Types",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "FLOAT",
        "name": "Tanudisastro2024_MinPvalue",
        "description": "Smallest nominal p-value among this TR's sc-eTR associations (across cell types and genes) from Tanudisastro et al. 2026.",
        "displayName": "sc-eTRs: Min P-value",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "STRING",
        "name": "Tanudisastro2024_Details",
        "description": "JSON with this TR's sc-eTR associations from Tanudisastro et al. 2026: an associations list, most significant first, where each item has the cellType, eGene (gene symbol, or Ensembl ID for genes without one), nominal pvalue, effectSize, and for fine-mapped associations their fineMappingPIP. Also tanudisastroLocusId, the paper's locus (chrom-start-end-motif, or chrom-start-motif for loci that are only in the paper's fine-mapping table, which gives no end), when it differs from this TR's locus (matched by overlap).",
    },
    # Tanudisastro2024_FineMappingMaxPIP and Tanudisastro2024_ChromatinAccessibilityCellTypes are at the end of this list

    # Manigbas 2024 PheWAS data
    {
        "type": "STRING",
        "name": "Manigbas2024_AssociatedTraits",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated list of human traits with fine-mapped causal associations from Manigbas et al. 2024 UK Biobank PheWAS. Empty string indicates locus was tested but had no significant associations.",
        "displayName": "PheWAS: Traits",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "FLOAT",
        "name": "Manigbas2024_MinPvalue",
        "description": "Minimum (most significant) p-value across all associated traits from Manigbas et al. 2024. NULL for loci with no associations.",
        "displayName": "PheWAS: Min P-value",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },
    {
        "type": "STRING",
        "name": "Manigbas2024_Details",
        "description": "JSON with per-trait PheWAS statistics from Manigbas et al. 2024. Keys are trait names, values contain pvalue, log10Pvalue, traitType, sampleSize, caviarRank, caviarProbability, replicatedInAoU, manigbasLocusId.",
        "displayName": "PheWAS: Details",
        "allowExport": True,
        "group": GROUP_ADDITIONAL_LAYERS2,
    },

    # Added to the catalog by tandem-repeat-catalogs/scripts/add_centromere_and_satellite_region_annotations.py, and
    # to an existing BigQuery table by add_centromere_and_satellite_region_column_to_catalog_table.py. It comes first
    # among the columns of GROUP_COLUMNS_ADDED_2026_10 so that it heads that group's box in the column dialogs.
    {
        "type": "STRING",
        "name": "CentromereAndSatelliteRegion",
        "description": (
            "The class of the centromeric or pericentromeric satellite region that overlaps the TR locus, from the "
            "Miga lab's centromeric satellite annotation (hg38.cenSatv1.0, chm13v2.0.cenSatv2.1). Possible values "
            "include:<ul>"
            "<li><b>HSat3</b>: a human satellite 3 array</li>"
            "<li><b>active_hor</b>: the alpha satellite array where the centromere forms</li>"
            "<li><b>ct</b>: a centromeric transition region between satellite arrays</li>"
            "<li><b>hor</b>: an inactive alpha satellite higher-order repeat array</li>"
            "<li><b>dhor</b>: a diverged alpha satellite higher-order repeat array</li>"
            "<li><b>mon</b>: monomeric alpha satellite, which is not organized into higher-order repeats</li>"
            "<li><b>mixedAlpha</b>: alpha satellite that does not fit into one of the other alpha satellite classes</li>"
            "<li><b>HSat1A</b>: a human satellite 1A array</li>"
            "<li><b>HSat1B</b>: a human satellite 1B array</li>"
            "<li><b>HSat2</b>: a human satellite 2 array</li>"
            "<li><b>HSat2_3</b>: a human satellite array that could not be resolved as either HSat2 or HSat3</li>"
            "<li><b>GAP,HSat2</b> and <b>GAP,HSat3</b>: an HSat2 or HSat3 array that ends at a gap in the reference "
            "genome</li>"
            "<li><b>bSat</b>: a beta satellite array</li>"
            "<li><b>gSat</b>: a gamma satellite array</li>"
            "<li><b>cenSat</b>: another centromeric satellite, such as CER, SATR, SST1, ACRO, HSAT4, HSAT5 or TAF11</li>"
            "<li><b>rDNA</b>: a ribosomal DNA array</li>"
            "</ul>"
            "If the TR locus doesn't overlap any of these regions, its value is NULL or empty."),
        "displayName": "Centromere and Satellite Regions",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Added to the catalog by tandem-repeat-catalogs/scripts/add_segdup_max_sequence_identity_annotations.py, and to an
    # existing BigQuery table by add_ucsc_segdup_max_sequence_identity_column_to_catalog_table.py and
    # add_vollger2022_segdup_max_sequence_identity_column_to_catalog_table.py. The locus page selects these columns for
    # every locus, so the table the website queries must have them before the website pages that show them are
    # published.
    {
        "type": "FLOAT",
        "name": "UCSC_SegDupMaxSequenceIdentity",
        "description": (
            "The highest sequence identity among the segmental duplications (segdups) in UCSC's genomicSuperDups track "
            "(WGAC method), the track that IGV shows as SegDups, that overlap the TR locus by at least 1 bp. Unlike "
            "the Vollger et al. 2022 segdups, they include duplications whose other copy is on an unplaced contig "
            "(chrUn or _random). hg38 only, since UCSC's CHM13 segdups are the Vollger et al. 2022 set. "
            + SEGDUP_MAX_SEQUENCE_IDENTITY_DEFINITION),
        "displayName": "UCSC SegDups",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "FLOAT",
        "name": "Vollger2022_SegDupMaxSequenceIdentity",
        "description": (
            "The highest sequence identity among the segmental duplications (segdups) from Vollger et al. 2022 (SEDEF "
            "method) that overlap the TR locus by at least 1 bp. They were made the same way for hg38 and CHM13, so "
            "this column can be compared between the two genomes. For hg38 they cover only the main chromosomes. "
            "Pairs whose other copy overlaps a chrY pseudoautosomal region are left out, since the reference masks "
            "those regions. " + SEGDUP_MAX_SEQUENCE_IDENTITY_DEFINITION),
        "displayName": "Vollger 2022 SegDups",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Added to the catalog by tandem-repeat-catalogs/scripts/add_pseudoautosomal_region_annotations.py, and to an
    # existing BigQuery table by add_pseudoautosomal_region_column_to_catalog_table.py. The locus page and the
    # ExpansionHunter export dialog select this column, so the table the website queries must have it before the
    # website pages that use it are published.
    {
        "type": "STRING",
        "name": "PseudoautosomalRegion",
        "description": (
            "The pseudoautosomal region (PAR) that contains the TR locus: <b>PAR1</b> at the start of chrX and chrY, or "
            "<b>PAR2</b> at their end. The PARs have the same sequence on chrX and chrY, so male genomes have two "
            "copies of the TRs in them, like autosomal TRs, while the TRs in the rest of chrX have one copy in male "
            "genomes. The PAR coordinates come from the Genome Reference Consortium for hg38 and from the T2T "
            "consortium for CHM13. Only chrX loci have a value, since the chrY PARs are masked with Ns in the "
            "reference genome the catalog is based on. NULL if the TR locus lies outside the PARs, including a locus "
            "that crosses a PAR boundary."),
        "displayName": "Pseudoautosomal Region",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # STR MPRA from Zhang et al. 2025, from ../data-prep/literature_review/Zhang_2025/. NULL for loci that were not
    # tested (or, for 43 STRs, were tested but could not be matched to a catalog locus). The LengthEffect columns come
    # from the paper's main library (hSTR1), or from its second library (hSTR2) when hSTR1 had too few barcodes.
    {
        "type": "STRING",
        "name": "Zhang2025_LengthEffectTestResult",
        "description": "Result of the massively parallel reporter assay (MPRA) of promoter STRs from Zhang et al. 2025, which tested whether changing the repeat copy number (-5, +3, +5 copies relative to hg38) changes reporter expression in HEK293T cells. The result is from the paper's main library (hSTR1), or from its second library (hSTR2) when hSTR1 had too few barcodes to test the locus. Zhang2025_Details says which. Possible values include:<ul><li><b>“significant”</b>: FDR < 0.1</li><li><b>“not significant”</b>: FDR ≥ 0.1</li><li><b>“not enough data”</b>: in the library, but too few barcodes to test in either hSTR1 or hSTR2</li><li><b>NULL</b>: the locus was not tested</li></ul>",
        "displayName": "Zhang 2025 MPRA: Length Effect",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "FLOAT",
        "name": "Zhang2025_LengthEffectSlope",
        "description": "Change in reporter expression (RNA/DNA ratio) per added repeat copy, from the linear regression in Zhang et al. 2025, in the same library (hSTR1 or hSTR2) as Zhang2025_LengthEffectTestResult. Positive means longer alleles increase expression. The two libraries' slopes are on different scales: for loci significant in both, hSTR2 slopes are about half of hSTR1's. NULL if not tested or not enough data.",
        "displayName": "Zhang 2025 MPRA: Length Effect Slope",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "FLOAT",
        "name": "Zhang2025_LengthEffectFDR",
        "description": "Benjamini-Hochberg adjusted p-value of the length effect slope from Zhang et al. 2025, in the same library (hSTR1 or hSTR2) as Zhang2025_LengthEffectTestResult. NULL if not tested or not enough data.",
        "displayName": "Zhang 2025 MPRA: Length Effect FDR",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Zhang2025_Details",
        "description": "JSON with the Zhang et al. 2025 STR this locus was matched to: zhangLocusId, zhangInterval (0-based start), zhangMotif, and matchType ('exact' for the same interval and motif, even if zhangMotif starts at a different base, or 'fuzzy' overlap with the same motif). Also lengthEffectSourceLibrary, the library the LengthEffect columns come from ('hSTR1', 'hSTR2', or null if not enough data), and an hSTR1 and/or hSTR2 object (lengthEffectSlope, lengthEffectFDR, pearsonR) for each library that tested the locus.",
        "displayName": "Zhang 2025 MPRA: Details",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Rare DMRs (differentially methylated regions) from Garg et al. 2019 and Garg et al. 2020, from
    # ../data-prep/literature_review/Garg_2019_and_2020/. Only loci whose repeat contains CpG sites were matched to a
    # DMR. NULL for every other locus.
    {
        "type": "STRING",
        "name": "Garg2019_AutismDMRMethylationChange",
        "description": "Whether the TR overlaps a rare DMR (differentially methylated region) that Garg et al. 2019 found in at least one of 297 autism probands, and whether that region had more or less methylation than usual. A DMR is a region where one person's DNA methylation in blood (Illumina 450k array, at least 3 probes) is far outside the range seen in controls. Only TRs whose repeat contains CpG sites (CG in the motif) were matched. Possible values include:<ul><li><b>hypermethylated</b></li><li><b>hypomethylated</b></li><li><b>NULL</b>: the TR doesn't overlap one of these DMRs, or its repeat has no CpG sites</li></ul>",
        "displayName": "Garg 2019 Autism DMR: Methylation Change",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Garg2019_AutismDMRDetails",
        "description": "JSON list of the Garg et al. 2019 autism DMRs that overlap the TR (usually one), each with dmrHg38 (0-based start), dmrHg19 (as listed in the paper), methylationChange, numProbandsWithDMR, numSiblingsWithDMR (unaffected siblings), numProbes, numCarriersWithFailedProbeDetection (people with the DMR in whom a cluster of its probes failed detection, which can mean a technical problem or a deletion), promoterGenes, geneBodyGenes, numPopulationControlsWithDMR (of 2,711), numFamilialControlsWithDMR and numIntellectualDisabilityOrCongenitalAnomalyPatientsWithDMR (of 489).",
        "displayName": "Garg 2019 Autism DMR: Details",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Garg2019_SchizophreniaDMRMethylationChange",
        "description": "Whether the TR overlaps a rare DMR (differentially methylated region) that Garg et al. 2019 found in at least one of 767 individuals with schizophrenia, and whether that region had more or less methylation than usual. A DMR is a region where one person's DNA methylation in blood (Illumina 450k array, at least 3 probes) is far outside the range seen in controls. Only TRs whose repeat contains CpG sites (CG in the motif) were matched. Possible values include:<ul><li><b>hypermethylated</b></li><li><b>hypomethylated</b></li><li><b>NULL</b>: the TR doesn't overlap one of these DMRs, or its repeat has no CpG sites</li></ul>",
        "displayName": "Garg 2019 Schizophrenia DMR: Methylation Change",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Garg2019_SchizophreniaDMRDetails",
        "description": "JSON list of the Garg et al. 2019 schizophrenia DMRs that overlap the TR (usually one), each with dmrHg38 (0-based start), dmrHg19 (as listed in the paper), methylationChange, numIndividualsWithDMR, numProbes, numCarriersWithFailedProbeDetection (people with the DMR in whom a cluster of its probes failed detection, which can mean a technical problem or a deletion), promoterGenes, geneBodyGenes, numPopulationControlsWithDMR (of 2,711), numFamilialControlsWithDMR and numIntellectualDisabilityOrCongenitalAnomalyPatientsWithDMR (of 489).",
        "displayName": "Garg 2019 Schizophrenia DMR: Details",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "INTEGER",
        "name": "Garg2020_NumIndividualsWithDMR",
        "description": "Garg et al. 2020 surveyed DNA methylation in blood (Illumina 450k array) from 23,116 people, and found 25 rare hypermethylated DMRs (differentially methylated regions) within 500 bp of a CG-rich TR that they predicted to be unstable. Several of these TRs are known or were confirmed to expand, so the hypermethylation is likely caused by an expansion. For TRExplorer loci that overlap one of these 26 TRs and have a motif that includes “CG”, this field contains the number of individuals that had a DMR in this paper. NULL for every other TR.",
        "displayName": "Garg 2020 DMR: Num Individuals",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Garg2020_DMRDetails",
        "description": "JSON list of the Garg et al. 2020 TRs that overlap this TR (usually one), each with trHg38 (0-based start), trHg19 (1-based start, as listed in the paper), its DMR's dmrHg38 and dmrHg19, methylationChange, numIndividualsWithDMR (of 23,116), frequencyPer10000 (95% confidence interval), numTRAllelesIn600Genomes, promoterGenes, geneBodyGenes, geneRegion, cohorts, fragileSite, fragileSiteStatus ('previously defined' if already known to be caused by an expansion of the TR, or 'putative novel' if the authors propose it), and validation (the paper's notes on how the expansion was confirmed, or the reference that first described it).",
        "displayName": "Garg 2020 DMR: Details",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Functional elements from ENCODE4 and IGVF, from ../data-prep/columns_from_EncodeV4/. NULL means no element
    # called functional overlaps the locus, which usually means it was never tested.
    {
        "type": "STRING",
        "name": "ENCODE4_and_IGVF_CRISPR_or_MPRA_validated_elements",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated data source:assay:biosample type triples (e.g. ENCODE:MPRA:HepG2,IGVF:CRISPR:HCT116) in which an element that overlaps the locus was called functional: ENCODE CRISPR screen elements marked significant, ENCODE MPRA elements with log2 fold change > 0 and FDR < 0.05, and IGVF CRISPR screen elements called by each lab's published rule. Empty does not mean the locus was tested; most loci were not.",
        "displayName": "ENCODE4/IGVF: Validated Elements",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Reference sequence data
    {
        "type": "STRING",
        "name": "ReferenceRepeatSequence",
        "plotAxisType": None,
        "description": "The repeat sequence within the TR interval in hg38",
        "displayName": "Reference Sequence",
        "allowCustomFilter": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "ReferenceLeftFlank",
        "plotAxisType": None,
        "description": "The sequence immediately to the left of the TR locus in hg38",
        "displayName": "Left Flank Sequence",
        "allowCustomFilter": True,
        "group": GROUP_CORE,
    },
    {
        "type": "STRING",
        "name": "ReferenceRightFlank",
        "plotAxisType": None,
        "description": "The sequence immediately to the right of the TR locus in hg38",
        "displayName": "Right Flank Sequence",
        "allowCustomFilter": True,
        "group": GROUP_CORE,
    },

    # SpliceAI scores of simulated alleles, from the SpliceAI-lookup full run on Modal
    # (../data-prep/splicing_prediction/, summarize_full_run_spliceai_scores_per_locus.py). NULL for loci that were not scored: loci with
    # fewer than 2 distinct HPRC256 allele sizes, or outside every GENCODE v50 basic transcript.
    {
        "type": "FLOAT",
        "name": "SpliceAI_MaxDeltaScore",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " The largest SpliceAI delta score (acceptor or donor, "
                       "gain or loss) of any simulated allele at this locus; 0 if none reached 0.01.",
        "displayName": "SpliceAI Max Delta Score",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "SpliceAI_MaxDeltaScoreAlleleSize",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " The simulated allele size that gave the largest delta "
                       "score (the smallest such size if several tie); empty if no allele reached 0.01.",
        "displayName": "SpliceAI Max Delta Score Allele Size",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "SpliceAI_MinAlleleSizeThatAffectsSplicing",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " The smallest simulated allele size with a SpliceAI "
                       "delta score of at least 0.2; empty if none.",
        "displayName": "SpliceAI Min Allele Size That Affects Splicing",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "SpliceAI_DeltaScoreByRepeatCount",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " Every simulated allele, sorted by repeat count, as "
                       "repeat_count:max_delta_score followed by the type of the largest change (AG acceptor gain, "
                       "AL acceptor loss, DG donor gain, DL donor loss) when it is at least 0.01, "
                       "e.g. 18:0.000,25:0.030AG,40:0.310AG,95:0.880AL.",
        "displayName": "SpliceAI Delta Score By Repeat Count",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "SpliceAI_DeltaScoreByRepeatCountThatAffectsSplicing",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " The simulated alleles in "
                       "SpliceAI_DeltaScoreByRepeatCount whose delta score is at least 0.2, in the same form, "
                       "e.g. 40:0.310AG,95:0.880AL; empty if none.",
        "displayName": "SpliceAI Delta Score By Repeat Count That Affects Splicing",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "SpliceAI_AlleleSizesByRepeatCount",
        "description": SPLICEAI_SIMULATED_ALLELES_DESCRIPTION + " The simulated alleles in "
                       "SpliceAI_DeltaScoreByRepeatCount, in the same order, as repeat_count:allele_sizes, where "
                       "allele_sizes lists every simulated size that rounds to that repeat count, smallest first, "
                       "joined by /, e.g. 18:2.5pct,25:97.5pct/99.5pct,40:99.5pct+1xMotifRange.",
        "displayName": "SpliceAI Allele Sizes By Repeat Count",
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # sc-eTR fine-mapping and caQTL columns from Tanudisastro et al. 2026 (see the other Tanudisastro2024_* columns
    # above). They come last so that they're listed after the earlier additions in GROUP_COLUMNS_ADDED_2026_10's box in
    # the column dialogs.
    {
        "type": "FLOAT",
        "name": "Tanudisastro2024_FineMappingMaxPIP",
        "description": "Largest posterior inclusion probability (PIP) among this TR's fine-mapped sc-eTR associations in Tanudisastro et al. 2026 (Supplementary Table 6): the probability, from SuSiE fine-mapping, that this TR is the variant causing the expression change. The paper calls TRs with PIP ≥ 0.7 candidate causal. NULL for TRs without a PIP ≥ 0.7.",
        "displayName": "sc-eTRs: Fine-mapping Max PIP",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },
    {
        "type": "STRING",
        "name": "Tanudisastro2024_ChromatinAccessibilityCellTypes",
        "plotAxisType": PLOT_AXIS_TYPE_EMPTY_OR_NOT,
        "description": "Comma-separated list of the immune cell types in which this sc-eTR's length is also associated with chromatin accessibility at a scATAC-seq peak within 10 kb (a chromatin accessibility QTL, or caQTL, at FDR < 5%), most significant first, from Tanudisastro et al. 2026 (Supplementary Table 4, based on 922 individuals).",
        "displayName": "sc-eTRs: caQTL Cell Types",
        "allowCustomFilter": True,
        "allowExport": True,
        "group": GROUP_COLUMNS_ADDED_2026_10,
    },

    # Tissue expression columns, filled by add_or_update_gtex_v10_tissue_expression_columns_in_catalog_table.py from
    # the table written by ../data-prep/tissue_expression/compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py
    *build_tissue_expression_columns(
        "GTExV10", "GTEx v10", GROUP_TISSUE_EXPRESSION_GTEX_V10, GTEX_V10_TISSUE_EXPRESSION_METRIC_DESCRIPTION,
        GTEX_V10_TISSUES_BY_TISSUE_CATEGORY, "tissues"),
    # Filled by add_or_update_encode_total_rna_tissue_expression_columns_in_catalog_table.py from the table written by
    # ../data-prep/tissue_expression/compute_encode_tpm_of_transcripts_spanning_catalog_loci.py
    *build_tissue_expression_columns(
        "ENCODETotalRNA", "ENCODE", GROUP_TISSUE_EXPRESSION_ENCODE_TOTAL_RNA,
        ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_METRIC_DESCRIPTION,
        {category: [f"{group}: {n_experiments} experiment{'s' if n_experiments > 1 else ''}, {n_donors} "
                    f"donor{'s' if n_donors > 1 else ''}" for group, n_experiments, n_donors in groups]
         for category, groups in ENCODE_TOTAL_RNA_TISSUE_GROUPS_BY_TISSUE_CATEGORY.items()},
        "tissue groups"),
]

# The GTExV10 tissue expression columns, in the order of the table written by
# ../data-prep/tissue_expression/compute_gtex_tpm_of_transcripts_spanning_catalog_loci.py, which
# add_or_update_gtex_v10_tissue_expression_columns_in_catalog_table.py fills in an existing table
GTEX_V10_TISSUE_EXPRESSION_COLUMN_NAMES = [
    c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c.get("group") == GROUP_TISSUE_EXPRESSION_GTEX_V10]

# The ENCODETotalRNA tissue expression columns, in the order of the table written by
# ../data-prep/tissue_expression/compute_encode_tpm_of_transcripts_spanning_catalog_loci.py, which
# add_or_update_encode_total_rna_tissue_expression_columns_in_catalog_table.py fills in an existing table
ENCODE_TOTAL_RNA_TISSUE_EXPRESSION_COLUMN_NAMES = [
    c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c.get("group") == GROUP_TISSUE_EXPRESSION_ENCODE_TOTAL_RNA]

# The names of the SpliceAI_* columns, which add_spliceai_columns_to_catalog_table.py fills in an existing table
SPLICEAI_COLUMN_NAMES = [c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"].startswith("SpliceAI_")]

# The names of the Tanudisastro2024_* columns, which add_or_update_tanudisastro_2024_columns_in_catalog_table.py fills
# in an existing table
TANUDISASTRO_2024_COLUMN_NAMES = [
    c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"].startswith("Tanudisastro2024_")]

# The names of the Zhang2025_* columns, which add_or_update_zhang_2025_columns_in_catalog_table.py fills in an
# existing table
ZHANG_2025_COLUMN_NAMES = [c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"].startswith("Zhang2025_")]

# The Pfam and MobiDB-lite columns, in the order of the TSV written by
# ../data-prep/protein_domains/build_pfam_and_mobidblite_annotations_for_catalog_loci.py, which
# load_bigquery_main_table.py loads (--pfam-and-mobidblite-tsv) and
# add_or_update_pfam_and_mobidblite_columns_in_catalog_table.py fills in an existing table
PFAM_AND_MOBIDBLITE_COLUMN_NAMES = [
    "PfamDomains", "MobiDBLiteDisorderedRegions", "PfamAndMobiDBLiteProteinId", "PfamDomainDetails",
    "MobiDBLiteDisorderedRegionDetails"]

# The columns of the TSV written by ../data-prep/protein_domains/build_motif_amino_acids_for_catalog_loci.py, which
# load_bigquery_main_table.py loads (--motif-amino-acids-tsv) and
# add_or_update_motif_amino_acids_columns_in_catalog_table.py fills in an existing table
MOTIF_AMINO_ACIDS_COLUMN_NAMES = ["MotifAminoAcids", "AminoAcidPurity"]

# The column of the TSV written by
# ../data-prep/protein_domains/build_protein_structure_details_for_catalog_loci.py, which
# load_bigquery_main_table.py loads (--protein-structure-details-tsv) and
# add_or_update_protein_structure_details_column_in_catalog_table.py fills in an existing table
PROTEIN_STRUCTURE_DETAILS_COLUMN_NAMES = ["ProteinStructureDetails"]

# The column of the TSV written by ../data-prep/gnomad_lr_locus_matching/match_catalog_loci_to_gnomad_lr_loci.py,
# which load_bigquery_main_table.py loads (--gnomad-locus-id-tsv) and add_gnomad_locus_id_column_to_catalog_table.py
# fills in an existing table
GNOMAD_LOCUS_ID_COLUMN_NAMES = ["GnomADLocusId"]

# The names of the Garg2019_* and Garg2020_* columns, which add_or_update_garg_2019_and_2020_columns_in_catalog_table.py
# fills in an existing table
GARG_2019_AND_2020_COLUMN_NAMES = [
    c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"].startswith(("Garg2019_", "Garg2020_"))]

# The HPRC256 motif frequency columns, which bigquery_loader_utils.parse_hprc256_motif_frequencies_tsv reads from the
# TSV written by ../data-prep/hprc-lps/compute_HPRC256_motif_frequencies_by_locus_from_TRViz_decompositions.py, for
# load_bigquery_main_table.py and for add_or_update_hprc256_motif_frequencies_columns_in_catalog_table.py, which fills
# them in an existing table
HPRC256_MOTIF_FREQUENCIES_COLUMN_NAMES = [
    "HPRC256_MotifFrequencies", "HPRC256_NumUniqueMotifs", "HPRC256_NumHaplotypesCountedInMotifFrequencies"]

# The Asm305 motif frequency columns, which bigquery_loader_utils.parse_asm305_motif_frequencies_tsv reads from the TSV
# written by ../data-prep/assemblies/combine_assembly_genotypes_into_allele_sequences_and_motif_frequencies_by_locus.py,
# for load_bigquery_main_table.py and for add_or_update_asm305_columns_in_catalog_table.py, which fills them in an
# existing table
ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES = [
    "Asm305_MotifFrequencies", "Asm305_NumUniqueMotifs", "Asm305_NumHaplotypesCountedInMotifFrequencies"]

# The rank of each Asm305 standard deviation among the loci with the same motif, which the website needs to color a
# standard deviation and show its rank. The allele size histograms and statistics TSV doesn't have them:
# bigquery_loader_utils.parse_asm305_allele_size_histograms_and_statistics_tsv computes them from its Asm305_Stdev and
# Asm305TotalLength_Stdev values, the way load_bigquery_main_table.py ranks the HPRC256 ones.
ASM305_STDEV_RANK_COLUMN_NAMES = [
    "Asm305_StdevRankByMotif", "Asm305_StdevRankTotalNumberByMotif", "Asm305_StdevRankPercentile",
    "Asm305TotalLength_StdevRankByMotif", "Asm305TotalLength_StdevRankTotalNumberByMotif",
    "Asm305TotalLength_StdevRankPercentile"]

# The 48 Asm305 allele size statistics columns (24 for the LPS, then 24 for the total length, in the order of
# build_allele_size_statistics_and_stdev_rank_columns, which is also the TSV's), which
# bigquery_loader_utils.parse_asm305_allele_size_histograms_and_statistics_tsv reads from the allele size histograms
# and statistics TSV written by the same script, for load_bigquery_main_table.py and for
# add_or_update_asm305_columns_in_catalog_table.py, which fills them in an existing table
ASM305_ALLELE_SIZE_COLUMN_NAMES = [
    c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS
    if c["name"].startswith(("Asm305_", "Asm305TotalLength_"))
    and c["name"] not in ASM305_MOTIF_FREQUENCIES_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES]

# The HPRC256 columns that add_or_update_hprc256_reference_lps_and_methylation_interval_columns_in_catalog_table.py
# fills in an existing table
HPRC256_REFERENCE_LPS_AND_METHYLATION_INTERVAL_COLUMN_NAMES = [
    "HPRC256_ReferenceLPSRepeatCount", "HPRC256_MethylationInterval"]

# The HPRC256 longest pure segment (LPS) columns that load_bigquery_main_table.py loads from the per-locus HPRC256 LPS
# TSV and add_or_update_hprc256_lps_columns_in_catalog_table.py fills in an existing table: the 27 allele size
# statistics and standard deviation rank columns (those of build_allele_size_statistics_and_stdev_rank_columns, in
# their order), then the reference allele's LPS
HPRC256_LPS_COLUMN_NAMES = [
    "HPRC256_AlleleHistogram", "HPRC256_BiallelicHistogram", "HPRC256_MinAllele", "HPRC256_ModeAllele",
    "HPRC256_Stdev", "HPRC256_Median", "HPRC256_99thPercentile", "HPRC256_MaxAllele",
    "HPRC256_ShortAllele99thPercentile", "HPRC256_ShortAlleleMax", "HPRC256_HemiAllele99thPercentile",
    "HPRC256_HemiAlleleMax", "HPRC256_ShortAlleleMin", "HPRC256_ShortAlleleMode", "HPRC256_ShortAlleleStdev",
    "HPRC256_ShortAlleleMedian", "HPRC256_ShortAlleleNumCalledAlleles", "HPRC256_HemiAlleleMin",
    "HPRC256_HemiAlleleMode", "HPRC256_HemiAlleleStdev", "HPRC256_HemiAlleleMedian",
    "HPRC256_HemiAlleleNumCalledAlleles", "HPRC256_UniqueAlleleLengths", "HPRC256_NumCalledAlleles",
    "HPRC256_StdevRankByMotif", "HPRC256_StdevRankTotalNumberByMotif", "HPRC256_StdevRankPercentile",
    "HPRC256_ReferenceLPSRepeatCount"]


# The schemas below are those of the HPRC256 BigQuery tables the locus page read until 2026-12-03. The page now reads
# HPRC256 per-sample data from the hprc256-locus-lookup service, and the tables and their loaders were deleted; the
# schemas remain because data-prep/hprc-lps/check_HPRC256_per_sample_values_against_bigquery_tables.py uses them to tell
# which columns of their reference TSVs the site showed, and data-prep/hprc-lps/write_HPRC256_page_test_fixtures.py uses
# their column types.

# HPRC256 stratification labels — must match the labels emitted by the upstream scripts when
# running with `--stratify-by-population --stratify-by-sex`. The set is: 5 populations
# (AFR/AMR/EAS/EUR/SAS) + 2 sexes (female/male) + 10 Pop_Sex cells = 17 strata, sorted as the
# upstream scripts emit them.
HPRC256_STRATA_LABELS = sorted(
    ["female", "male"]
    + ["AFR", "AMR", "EAS", "EUR", "SAS"]
    + [f"{pop}_{sex}"
       for pop in ("AFR", "AMR", "EAS", "EUR", "SAS")
       for sex in ("female", "male")]
)

# Schema for the HPRC256 stratified LPS frequency table, also used for the HPRC256 stratified total allele length
# table.
# Source files: hprc-lps.per_locus_and_motif.by_population.by_sex.<N>_samples.tsv.gz and
# hprc-total-allele-length.per_locus_and_motif.by_population.by_sex.<N>_samples.tsv.gz
# Uses PascalCase column names to match the canonical convert_multisample_LPS_table_to_allele_frequency_histograms.py output.
HPRC256_LPS_STRATIFIED_BIGQUERY_TABLE_COLUMNS = (
    [{"type": "STRING", "name": "LocusId", "mode": "REQUIRED",
      "description": "Locus identifier matching LocusId in the main catalog table."},
     {"type": "STRING", "name": "Interval", "mode": "REQUIRED",
      "description": "TRGT interval {chrom}:{vcf_start_0based}-{vcf_end_1based} that produced this row. "
                     "A LocusId may have multiple rows when genotyped under multiple intervals (e.g. once "
                     "as a standalone TR and once or more as part of a variation cluster)."},
     {"type": "STRING", "name": "VC", "mode": "NULLABLE",
      "description": "Inner span of the variation cluster (<VC:...>) that contained this LocusId, "
                     "or empty for an isolated TR (<TR:...>) row."},
     {"type": "STRING", "name": "AlleleSizeHistogram",
      "description": "Allele size histogram across all 256 samples (the \"All\" view for this interval). "
                     "Format: 'sizex:count,sizex:count,...'."},
     {"type": "STRING", "name": "BiallelicHistogram",
      "description": "Biallelic genotype histogram across all 256 samples (the \"All\" view for this interval). "
                     "Format: 'short/long:count,...'."},
     # Per-(LocusId, Interval) summary stats that mirror the convert script's HEADER_FIELDS.
     # These let the locus page's summary stats table show one row per interval.
     {"type": "FLOAT64", "name": "Min", "description": "Minimum allele size at this (LocusId, Interval)."},
     {"type": "FLOAT64", "name": "Mode", "description": "Modal allele size."},
     {"type": "FLOAT64", "name": "Mean", "description": "Mean allele size."},
     {"type": "FLOAT64", "name": "Stdev", "description": "Standard deviation of allele sizes."},
     {"type": "FLOAT64", "name": "Median", "description": "Median allele size."},
     {"type": "FLOAT64", "name": "99thPercentile", "description": "99th-percentile allele size."},
     {"type": "FLOAT64", "name": "Max", "description": "Maximum allele size."},
     {"type": "FLOAT64", "name": "ShortAllele99thPercentile", "description": "99th-percentile shorter-of-paired allele sizes."},
     {"type": "FLOAT64", "name": "ShortAlleleMax", "description": "Maximum shorter-of-paired allele size."},
     {"type": "INT64",   "name": "UniqueAlleleLengths", "description": "Number of distinct allele sizes observed."},
     {"type": "INT64",   "name": "NumCalledAlleles", "description": "Total called allele count at this (LocusId, Interval)."}]
    + [{"type": "STRING", "name": f"AlleleSizeHistogram__{label}",
        "description": f"Allele size histogram for stratum '{label}'. Format: 'sizex:count,sizex:count,...'."}
       for label in HPRC256_STRATA_LABELS]
    + [{"type": "STRING", "name": f"BiallelicHistogram__{label}",
        "description": f"Biallelic genotype histogram for stratum '{label}'. Format: 'short/long:count,...'."}
       for label in HPRC256_STRATA_LABELS]
)

# Schema for the HPRC256 stratified allele-size-and-purity table.
# Source file: trgt-hprc.allele_size_purity.stratified.by_population.by_sex.<N>_samples.tsv.gz
# The unsuffixed AlleleSizeAndPurityDistribution column ("all 256 samples") was also loaded
# here, in addition to the per-stratum columns: the main catalog table only holds the
# narrowest-interval value of that column, so the locus page read this stratified row
# whenever the user selected a non-narrowest interval.
HPRC256_ALLELE_PURITY_BIGQUERY_TABLE_COLUMNS = (
    [{"type": "STRING", "name": "locus_id", "mode": "REQUIRED",
      "description": "Locus identifier matching LocusId in the main catalog table."},
     {"type": "STRING", "name": "interval", "mode": "REQUIRED",
      "description": "TRGT interval {chrom}:{vcf_start_0based}-{vcf_end_1based} that produced this row."},
     {"type": "STRING", "name": "vc", "mode": "NULLABLE",
      "description": "Inner span of the variation cluster (<VC:...>), or empty for an isolated TR."},
     {"type": "STRING", "name": "AlleleSizeAndPurityDistribution",
      "description": "Joint (repeat_count, allele purity) distribution across all 256 samples for this interval."}]
    + [{"type": "STRING", "name": f"AlleleSizeAndPurityDistribution__{label}",
        "description": (
            f"Joint distribution of (repeat_count, allele purity) for stratum '{label}'. "
            "Format: 'repeat_count/binned_purity:count,...'.")}
       for label in HPRC256_STRATA_LABELS]
)

# Schema for the HPRC256 stratified allele-size-and-methylation table.
# Source file: trgt-hprc.methylation.stratified.by_population.by_sex.<N>_samples.tsv.gz
# See note on HPRC256_ALLELE_PURITY_BIGQUERY_TABLE_COLUMNS — the unsuffixed
# AlleleSizeAndMethylationDistribution column was loaded here too, in addition to the
# per-stratum columns, so the locus page could read it for non-narrowest intervals.
HPRC256_METHYLATION_BIGQUERY_TABLE_COLUMNS = (
    [{"type": "STRING", "name": "locus_id", "mode": "REQUIRED",
      "description": "Locus identifier matching LocusId in the main catalog table."},
     {"type": "STRING", "name": "interval", "mode": "REQUIRED",
      "description": "TRGT interval {chrom}:{vcf_start_0based}-{vcf_end_1based} that produced this row."},
     {"type": "STRING", "name": "vc", "mode": "NULLABLE",
      "description": "Inner span of the variation cluster (<VC:...>), or empty for an isolated TR."},
     {"type": "STRING", "name": "AlleleSizeAndMethylationDistribution",
      "description": "Joint (repeat_count, allele methylation) distribution across all 256 samples for this interval."}]
    + [{"type": "STRING", "name": f"AlleleSizeAndMethylationDistribution__{label}",
        "description": (
            f"Joint distribution of (repeat_count, allele methylation) for stratum '{label}'. "
            "Format: 'repeat_count/binned_methylation:count,...'.")}
       for label in HPRC256_STRATA_LABELS]
)


def get_column_description_shown_on_website(col):
    """Returns the description of a column that the website shows: its "descriptionOnWebsite", for a column that the
    website shows differently from the table and the downloads (e.g. as a percentage), or else its "description"."""
    return col.get("descriptionOnWebsite", col.get("description", ""))


def get_column_descriptions():
    """Return a dictionary mapping column names to the descriptions that the website shows.

    Returns:
        dict: Mapping of column name to description string.
    """
    return {col["name"]: get_column_description_shown_on_website(col) for col in MAIN_BIGQUERY_TABLE_COLUMNS}


def get_custom_filter_columns():
    """Return a list of columns that can be used for custom filtering.

    Only columns that have 'allowCustomFilter' set to True are included.

    Returns:
        list: List of dicts with keys: name, displayName, group, description (the one the website shows), type,
            displayAsPercentage (whether the website shows and takes the column's 0 to 1 values as percentages)
    """
    filterable = []
    for col in MAIN_BIGQUERY_TABLE_COLUMNS:
        if col.get("allowCustomFilter", False):
            filterable.append({
                "name": col.get("name", ""),
                "displayName": col.get("displayName", col.get("name", "")),
                "group": col.get("group", ""),
                "description": get_column_description_shown_on_website(col),
                "type": col.get("type", ""),
                "displayAsPercentage": col.get("displayAsPercentage", False),
            })
    return filterable


def get_exportable_columns():
    """Return a list of columns that can be exported, with their display metadata.

    Only columns that have 'allowExport' set to True are included.

    Returns:
        list: List of dicts with keys: name, displayName, group, column, description
              where column is the SQL expression to use (defaults to name).
    """
    exportable = []
    for col in MAIN_BIGQUERY_TABLE_COLUMNS:
        if col.get("allowExport", False):
            exportable.append({
                "name": col.get("name", ""),
                "displayName": col.get("displayName", col.get("name", "")),
                "group": col.get("group", ""),
                "column": col.get("exportColumn", col.get("name", "")),
                "description": col.get("description", ""),
            })
    return exportable


def get_plot_columns(columns=None):
    """Return the columns that the search results plots can use, with how each can be used.

    A column qualifies if it can be used in custom filters, and its "plotAxisType" key (or the default for its type in
    DEFAULT_PLOT_AXIS_TYPE_BY_COLUMN_TYPE, when the key is absent) is not None.

    Args:
        columns (list): column dicts to choose from. Defaults to MAIN_BIGQUERY_TABLE_COLUMNS.

    Returns:
        list: List of dicts with keys: name, displayName, group, type, plotAxisType, displayAsPercentage (whether the
            plots show the column's 0 to 1 values as percentages)
    """
    plot_columns = []
    for col in MAIN_BIGQUERY_TABLE_COLUMNS if columns is None else columns:
        if not col.get("allowCustomFilter", False):
            continue
        plot_axis_type = col.get("plotAxisType", DEFAULT_PLOT_AXIS_TYPE_BY_COLUMN_TYPE.get(col["type"]))
        if plot_axis_type is None:
            continue
        plot_columns.append({
            "name": col["name"],
            "displayName": col.get("displayName", col["name"]),
            "group": col.get("group", ""),
            "type": col["type"],
            "plotAxisType": plot_axis_type,
            "displayAsPercentage": col.get("displayAsPercentage", False),
        })
    return plot_columns


# The HTML tags that the column descriptions shown on the website may use
HTML_TAGS_ALLOWED_IN_COLUMN_DESCRIPTIONS = {"a", "b", "br", "code", "i", "li", "ul"}


class HtmlTagNameCollector(HTMLParser):
    """Collects the names of the start and end tags in the HTML fed to it, lowercased."""

    def __init__(self):
        super().__init__()
        self.tag_names = set()

    def handle_starttag(self, tag, attrs):
        self.tag_names.add(tag)

    def handle_endtag(self, tag):
        self.tag_names.add(tag)


def find_problems_in_column_descriptions_shown_on_website(columns):
    """Returns a message for each problem in the column descriptions that the website shows in help text popups.

    The popups render a description as HTML, so a description must not contain a tag outside
    HTML_TAGS_ALLOWED_IN_COLUMN_DESCRIPTIONS. Literal text such as <VC:...> would be read as an unknown tag and
    disappear, so write it as &lt;VC:...&gt;. The website escapes the text it puts in a popup's double-quoted data-html
    attribute, but a description must also not contain a straight double quote (use “ and ” instead, and single quotes
    around tag attributes), so that it stays safe in any attribute that is not escaped.

    Args:
        columns (list): column definitions, each a dict with a "name" and optionally a "description" and a
            "descriptionOnWebsite" (see get_column_description_shown_on_website)

    Returns:
        list: one message per problem; empty if there are none
    """
    problems = []
    for column in columns:
        description = get_column_description_shown_on_website(column)
        if '"' in description:
            problems.append(f"{column['name']}: contains a straight double quote; use “ and ” instead")
        tag_name_collector = HtmlTagNameCollector()
        tag_name_collector.feed(description)
        tag_name_collector.close()
        for tag_name in sorted(tag_name_collector.tag_names - HTML_TAGS_ALLOWED_IN_COLUMN_DESCRIPTIONS):
            problems.append(f"{column['name']}: contains the tag <{tag_name}>, which is not in "
                            f"HTML_TAGS_ALLOWED_IN_COLUMN_DESCRIPTIONS; write a literal < as &lt;")
    return problems
