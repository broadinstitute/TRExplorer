import unittest

from global_constants import MAIN_BIGQUERY_TABLE_COLUMNS, GROUP_ROWS_IN_COLUMN_DIALOGS, PLOT_AXIS_TYPE_CATEGORICAL, \
    PLOT_AXIS_TYPE_CATEGORICAL_OR_NUMERICAL, PLOT_AXIS_TYPE_EMPTY_OR_NOT, PLOT_AXIS_TYPE_NUMERICAL, \
    find_problems_in_column_descriptions_shown_on_website, \
    get_column_descriptions, get_custom_filter_columns, get_exportable_columns, get_plot_columns, ASM305_ALLELE_SIZE_COLUMN_NAMES, ASM305_STDEV_RANK_COLUMN_NAMES, GROUP_POLYMORPHISM_ASM305, \
    GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH, GROUP_POLYMORPHISM_HPRC256, GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH, \
    HPRC256_LPS_COLUMN_NAMES


def column(description):
    return {"name": "TestColumn", "description": description}


class FindProblemsInColumnDescriptionsShownOnWebsiteTests(unittest.TestCase):

    def test_allowed_tags_and_a_less_than_sign_followed_by_a_space_pass(self):
        description = ("Values:<ul><li><b>“significant”</b>: FDR < 0.1</li></ul><br /><i>see</i> "
                       "<a href='https://example.org'>source</a>, <code>1:100-200</code>")
        self.assertEqual(find_problems_in_column_descriptions_shown_on_website([column(description)]), [])

    def test_literal_angle_bracket_text_is_reported_as_an_unknown_tag(self):
        problems = find_problems_in_column_descriptions_shown_on_website(
            [column("Inner span of the variation cluster (<VC:...>), or empty for an isolated TR (<TR:...>)")])
        self.assertEqual(len(problems), 2)
        self.assertIn("<tr:...>", problems[0])
        self.assertIn("<vc:...>", problems[1])

    def test_escaped_angle_brackets_pass(self):
        self.assertEqual(find_problems_in_column_descriptions_shown_on_website(
            [column("Inner span of the variation cluster (&lt;VC:...&gt;)")]), [])

    def test_straight_double_quote_is_reported(self):
        problems = find_problems_in_column_descriptions_shown_on_website([column('The "All" view')])
        self.assertEqual(problems, ["TestColumn: contains a straight double quote; use “ and ” instead"])

    def test_column_without_a_description_passes(self):
        self.assertEqual(find_problems_in_column_descriptions_shown_on_website([{"name": "TestColumn"}]), [])

    def test_main_table_column_descriptions_have_no_problems(self):
        self.assertEqual(find_problems_in_column_descriptions_shown_on_website(MAIN_BIGQUERY_TABLE_COLUMNS), [])


class Asm305AlleleSizeAndStdevRankColumnsTests(unittest.TestCase):

    def test_they_have_the_type_and_flags_of_the_hprc256_columns_of_the_same_names(self):
        columns_by_name = {c["name"]: c for c in MAIN_BIGQUERY_TABLE_COLUMNS}
        keys_that_differ = {"name", "description", "displayName", "group"}
        self.assertEqual(len(ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES), 54)
        for column_name in ASM305_ALLELE_SIZE_COLUMN_NAMES + ASM305_STDEV_RANK_COLUMN_NAMES:
            hprc256_column = columns_by_name[column_name.replace("Asm305", "HPRC256")]
            self.assertEqual(
                {key: value for key, value in columns_by_name[column_name].items() if key not in keys_that_differ},
                {key: value for key, value in hprc256_column.items() if key not in keys_that_differ}, column_name)
            self.assertEqual(columns_by_name[column_name]["group"],
                             GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH if column_name.startswith("Asm305TotalLength_")
                             else GROUP_POLYMORPHISM_ASM305, column_name)

    def test_each_asm305_box_lists_the_columns_of_its_hprc256_box_in_the_same_order(self):
        """Other than the HPRC256 columns about intervals, the reference allele and methylation, which Asm305 lacks."""
        for asm305_group, hprc256_group in [(GROUP_POLYMORPHISM_ASM305, GROUP_POLYMORPHISM_HPRC256),
                                            (GROUP_POLYMORPHISM_ASM305_TOTAL_LENGTH,
                                             GROUP_POLYMORPHISM_HPRC256_TOTAL_LENGTH)]:
            asm305_suffixes = [c["name"].split("_", 1)[1] for c in MAIN_BIGQUERY_TABLE_COLUMNS
                               if c.get("group") == asm305_group]
            hprc256_suffixes = [c["name"].split("_", 1)[1] for c in MAIN_BIGQUERY_TABLE_COLUMNS
                                if c.get("group") == hprc256_group and c["name"].split("_", 1)[1] in asm305_suffixes]
            self.assertEqual(len(asm305_suffixes), 27)
            self.assertEqual(asm305_suffixes, hprc256_suffixes)


class Hprc256LpsColumnNamesTests(unittest.TestCase):

    def test_they_are_28_hprc256_columns_in_the_order_of_the_table(self):
        self.assertEqual(len(HPRC256_LPS_COLUMN_NAMES), 28)
        self.assertEqual(HPRC256_LPS_COLUMN_NAMES, [c["name"] for c in MAIN_BIGQUERY_TABLE_COLUMNS
                                                    if c["name"] in set(HPRC256_LPS_COLUMN_NAMES)])
        self.assertEqual({c["group"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"] in HPRC256_LPS_COLUMN_NAMES},
                         {GROUP_POLYMORPHISM_HPRC256})

    def test_they_are_the_allele_size_statistics_and_stdev_ranks_of_the_asm305_lps_box_then_the_reference_lps(self):
        """The Asm305 LPS box has the 27 columns of build_allele_size_statistics_and_stdev_rank_columns."""
        asm305_suffixes = [c["name"].split("_", 1)[1] for c in MAIN_BIGQUERY_TABLE_COLUMNS
                           if c.get("group") == GROUP_POLYMORPHISM_ASM305]
        self.assertEqual([c.split("_", 1)[1] for c in HPRC256_LPS_COLUMN_NAMES],
                         asm305_suffixes + ["ReferenceLPSRepeatCount"])


class GroupRowsInColumnDialogsTests(unittest.TestCase):

    def test_every_column_group_appears_in_exactly_one_dialog_row(self):
        """A group missing from the rows would leave its columns out of the export and custom filter dialogs."""
        groups_in_rows = [group for row in GROUP_ROWS_IN_COLUMN_DIALOGS for group in row]
        self.assertEqual(len(groups_in_rows), len(set(groups_in_rows)))
        self.assertEqual({c["group"] for c in MAIN_BIGQUERY_TABLE_COLUMNS if c.get("group")}, set(groups_in_rows))


class GetPlotColumnsTests(unittest.TestCase):

    def test_axis_type_defaults_to_the_one_for_the_column_type(self):
        columns = [
            {"name": "S", "type": "STRING", "allowCustomFilter": True},
            {"name": "I", "type": "INTEGER", "allowCustomFilter": True},
            {"name": "F", "type": "FLOAT", "allowCustomFilter": True},
        ]
        self.assertEqual([c["plotAxisType"] for c in get_plot_columns(columns)],
                         [PLOT_AXIS_TYPE_CATEGORICAL, PLOT_AXIS_TYPE_CATEGORICAL_OR_NUMERICAL, PLOT_AXIS_TYPE_NUMERICAL])

    def test_plot_axis_type_key_overrides_the_default_and_none_leaves_the_column_out(self):
        columns = [
            {"name": "Start", "type": "INTEGER", "allowCustomFilter": True, "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL},
            {"name": "LocusId", "type": "STRING", "allowCustomFilter": True, "plotAxisType": None},
        ]
        self.assertEqual(get_plot_columns(columns), [
            {"name": "Start", "displayName": "Start", "group": "", "type": "INTEGER",
             "plotAxisType": PLOT_AXIS_TYPE_NUMERICAL, "displayAsPercentage": False},
        ])

    def test_columns_without_custom_filters_are_left_out(self):
        self.assertEqual(get_plot_columns([{"name": "id", "type": "INTEGER"}]), [])

    def test_main_table_identifiers_are_left_out_and_motif_size_can_be_either(self):
        axis_types = {c["name"]: c["plotAxisType"] for c in get_plot_columns()}
        self.assertNotIn("LocusId", axis_types)
        self.assertNotIn("ReferenceRepeatSequence", axis_types)
        self.assertEqual(axis_types["MotifSize"], PLOT_AXIS_TYPE_CATEGORICAL_OR_NUMERICAL)
        self.assertEqual(axis_types["GencodeGeneRegion"], PLOT_AXIS_TYPE_CATEGORICAL)
        self.assertEqual(axis_types["HPRC256_Stdev"], PLOT_AXIS_TYPE_NUMERICAL)

    def test_text_columns_with_too_many_values_can_be_plotted_as_empty_or_not(self):
        axis_types = {c["name"]: c["plotAxisType"] for c in get_plot_columns()}
        for column_name in ["PfamDomains", "MobiDBLiteDisorderedRegions", "RepeatMaskerIntervals", "VariationCluster"]:
            self.assertEqual(axis_types[column_name], PLOT_AXIS_TYPE_EMPTY_OR_NOT, column_name)
        self.assertEqual([c["name"] for c in get_plot_columns()
                          if c["plotAxisType"] == PLOT_AXIS_TYPE_EMPTY_OR_NOT and c["type"] != "STRING"], [])


class ColumnsShownAsPercentagesOnTheWebsiteTests(unittest.TestCase):

    def test_reference_repeat_purity_is_shown_and_filtered_as_a_percentage_and_described_in_percent(self):
        """The website shows ReferenceRepeatPurity as a percentage (in the custom filters and plots too) with a
        description in percent, while the description of the table and the downloads keeps the 0 to 1 range."""
        purity_filter_column = next(c for c in get_custom_filter_columns() if c["name"] == "ReferenceRepeatPurity")
        self.assertTrue(purity_filter_column["displayAsPercentage"])
        self.assertIn("0% to 100%", purity_filter_column["description"])
        self.assertIn("0% to 100%", get_column_descriptions()["ReferenceRepeatPurity"])
        self.assertTrue(next(c for c in get_plot_columns() if c["name"] == "ReferenceRepeatPurity")["displayAsPercentage"])
        purity_column = next(c for c in MAIN_BIGQUERY_TABLE_COLUMNS if c["name"] == "ReferenceRepeatPurity")
        self.assertIn("Range: 0 to 1", purity_column["description"])
        self.assertIn("Range: 0 to 1",
                      next(c for c in get_exportable_columns() if c["name"] == "ReferenceRepeatPurity")["description"])

    def test_other_columns_are_shown_as_they_are_stored(self):
        self.assertFalse(next(c for c in get_custom_filter_columns() if c["name"] == "MotifSize")["displayAsPercentage"])


if __name__ == "__main__":
    unittest.main()
