import unittest

from famdb_helper_methods import merge_species_thresholds


class TestMergeSpeciesThresholds(unittest.TestCase):
    def test_one_row_per_taxon_is_unchanged(self):
        rows = [(9606, 20.1, 30.2, 19.9, 0.002), (10090, 25.0, 31.0, 24.5, 0.001)]
        self.assertEqual(merge_species_thresholds(rows), rows)

    def test_two_assemblies_of_one_taxon_take_the_highest_of_each(self):
        # DF000000242 in Dfam 5.1: GRCh38, then T2T-CHM13 (GA, TC and NC as stored)
        rows = [(9606, 10.85, 94.7, 10.8, 0.002), (9606, 40.75, 107.2, 40.7, 0.0019)]
        self.assertEqual(merge_species_thresholds(rows), [(9606, 40.75, 107.2, 40.7, 0.0019)])

    def test_the_highest_values_can_come_from_different_rows(self):
        # DF000000187: GA and NC from T2T, TC from GRCh38; the FDR goes with the GA
        rows = [(9606, 24.25, 109.8, 24.2, 0.0015), (9606, 51.15, 73.6, 51.1, 0.002)]
        self.assertEqual(merge_species_thresholds(rows), [(9606, 51.15, 109.8, 51.1, 0.002)])

    def test_taxa_keep_the_order_of_their_first_row(self):
        rows = [(9606, 1.0, 3.0, 0.5, 0.1), (7227, 2.0, 4.0, 1.0, 0.2), (9606, 1.5, 2.5, 0.4, 0.3)]
        self.assertEqual(
            merge_species_thresholds(rows),
            [(9606, 1.5, 3.0, 0.5, 0.3), (7227, 2.0, 4.0, 1.0, 0.2)],
        )

    def test_missing_values_are_passed_over(self):
        rows = [(9606, None, None, None, None), (9606, 12.0, 30.0, 11.0, 0.002)]
        self.assertEqual(merge_species_thresholds(rows), [(9606, 12.0, 30.0, 11.0, 0.002)])
        rows = [(9606, None, None, None, None), (9606, None, None, None, None)]
        self.assertEqual(merge_species_thresholds(rows), [(9606, None, None, None, None)])

    def test_no_rows(self):
        self.assertEqual(merge_species_thresholds([]), [])


try:  # the loader needs SQLAlchemy and the Dfam ORMs (the Dfam admin environment)
    import famdb_data_loaders
except ImportError:
    famdb_data_loaders = None


@unittest.skipIf(famdb_data_loaders is None, "needs SQLAlchemy and the Dfam ORMs")
class TestLoaderWritesOneThresholdPerTaxon(unittest.TestCase):
    def test_two_human_assemblies_give_one_human_line(self):
        from collections import defaultdict
        from types import SimpleNamespace

        record = SimpleNamespace(
            id=1, name="L1M3e_5end", accession="DF000000242", title="t", version=1,
            consensus="ACGT", length=4, description="d", date_created=None,
            date_modified=None, refineable=0, target_site_cons=None,
            hmm_general_threshold=191.15, classification_id=None, hmm_maxl=None,
            model_mask=0,
        )
        bd = defaultdict(dict)
        bd["assembly"] = {1: [
            (9606, 10.85, 94.7, 10.8, 0.002),    # GRCh38
            (9544, 53.65, 102.8, 53.6, 0.002),   # another species
            (9606, 40.75, 107.2, 40.7, 0.002),   # T2T-CHM13
        ]}
        family = famdb_data_loaders._build_family(record, bd, {}, is_hmm=True)
        self.assertEqual(
            family.taxa_thresholds.split("\n"),
            ["9606, 40.75, 107.2, 40.7, 0.002", "9544, 53.65, 102.8, 53.6, 0.002"],
        )


if __name__ == "__main__":
    unittest.main()
