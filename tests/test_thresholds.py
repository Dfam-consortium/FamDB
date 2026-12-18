import unittest
from datetime import datetime

from famdb_helper_methods import current_assembly_per_taxon


class TestCurrentAssemblyPerTaxon(unittest.TestCase):
    """One TH line per taxon, from its most current assembly (the user, 2026-12-18)."""

    def test_human_in_dfam_5_1(self):
        # (id, tax_id, visible, release_date) as in dfam_build: two current, one retired
        rows = [
            (101, 9606, 1, datetime(2022, 2, 3)),    # GCF_000001405.40, GRCh38.p14
            (102, 9606, 1, datetime(2022, 1, 24)),   # GCF_009914755.1, T2T-CHM13v2.0
            (7, 9606, 0, datetime(2022, 1, 24)),     # hs1, retired
        ]
        self.assertEqual(current_assembly_per_taxon(rows), {9606: 101})

    def test_current_beats_a_newer_retired_assembly(self):
        rows = [(1, 7955, 0, datetime(2030, 1, 1)), (2, 7955, 1, datetime(2014, 9, 1))]
        self.assertEqual(current_assembly_per_taxon(rows), {7955: 2})

    def test_retired_only_taxon_keeps_its_newest(self):
        rows = [(3, 9544, 0, None), (4, 9544, 0, datetime(2019, 1, 1)), (5, 9544, 0, datetime(2015, 1, 1))]
        self.assertEqual(current_assembly_per_taxon(rows), {9544: 4})

    def test_no_dates_then_highest_id(self):
        rows = [(8, 9615, 0, None), (9, 9615, 0, None)]
        self.assertEqual(current_assembly_per_taxon(rows), {9615: 9})

    def test_each_taxon_on_its_own(self):
        rows = [(1, 9606, 1, datetime(2022, 2, 3)), (2, 10090, 1, None), (3, 10090, 0, datetime(2020, 1, 1))]
        self.assertEqual(current_assembly_per_taxon(rows), {9606: 1, 10090: 2})

    def test_no_assemblies(self):
        self.assertEqual(current_assembly_per_taxon([]), {})


try:  # the loader needs SQLAlchemy and the Dfam ORMs (the Dfam admin environment)
    import famdb_data_loaders
except ImportError:
    famdb_data_loaders = None


@unittest.skipIf(famdb_data_loaders is None, "needs SQLAlchemy and the Dfam ORMs")
class TestLoaderThresholds(unittest.TestCase):
    def record(self):
        from types import SimpleNamespace
        return SimpleNamespace(
            id=1, name="L1M3e_5end", accession="DF000000242", title="t", version=1,
            consensus="ACGT", length=4, description="d", date_created=None,
            date_modified=None, refineable=0, target_site_cons=None,
            hmm_general_threshold=191.15, classification_id=None, hmm_maxl=None,
            model_mask=0,
        )

    def test_rows_become_th_lines_in_order(self):
        from collections import defaultdict
        bd = defaultdict(dict)
        # the batch query keeps only each taxon's current assembly: GRCh38.p14 for human
        bd["assembly"] = {1: [(9606, 10.85, 94.7, 10.8, 0.002), (9544, 53.65, 102.8, 53.6, 0.002)]}
        family = famdb_data_loaders._build_family(self.record(), bd, {}, is_hmm=True)
        self.assertEqual(
            family.taxa_thresholds.split("\n"),
            ["9606, 10.85, 94.7, 10.8, 0.002", "9544, 53.65, 102.8, 53.6, 0.002"],
        )

    def test_current_assembly_ids_read_once_per_database(self):
        from unittest import mock
        session = mock.MagicMock()
        session.get_bind.return_value.url = "mysql://test/once"
        session.execute.return_value = [
            (101, 9606, 1, datetime(2022, 2, 3)), (102, 9606, 1, datetime(2022, 1, 24)),
            (7, 9606, 0, datetime(2022, 1, 24)), (40, 9544, 0, None),
        ]
        famdb_data_loaders._CURRENT_ASSEMBLY_IDS.pop("mysql://test/once", None)
        self.assertEqual(famdb_data_loaders._current_assembly_ids(session), [40, 101])
        self.assertEqual(famdb_data_loaders._current_assembly_ids(session), [40, 101])
        self.assertEqual(session.execute.call_count, 1)


if __name__ == "__main__":
    unittest.main()
