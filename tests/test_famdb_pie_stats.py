"""
utils/famdb_pie_stats.py: a pie group may name several taxa (e.g. Reptiles =
Lepidosauria + Testudines + Crocodylia, leaving out the birds in Sauria); the
group counts the union of their subtrees and "Other" leaves all of them out.

The database queries are replaced with small fakes, so no database is needed.
famdb_pie_stats imports the internal Dfam libraries; these tests run when the
FamDB checkout sits in the Dfam umbrella (../Dfam-Schema, ../Lib) and are
skipped otherwise.
"""
import os
import sys
import unittest
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
FAMDB = os.path.dirname(HERE)
UMBRELLA = os.path.dirname(FAMDB)
for p in (os.path.join(FAMDB, "utils"),
          os.path.join(UMBRELLA, "Dfam-Schema", "ORMs", "python"),
          os.path.join(UMBRELLA, "Lib")):
    if p not in sys.path:
        sys.path.append(p)

try:
    import famdb_pie_stats as ps
except (ImportError, SystemExit):
    ps = None

# taxon -> its subtree (itself included)
SUBTREES = {10: {10, 11}, 20: {20}, 30: {30, 31, 32}}
# family -> taxon it is assigned to
FAMILIES = {"A": 11, "B": 20, "C": 31, "D": 99, "E": 99, "F": 10}


def fake_subtree(conn, tid):
    return set(SUBTREES[tid])


def fake_count(conn, prefix, taxa):
    return sum(1 for t in FAMILIES.values() if t in taxa)


def fake_other(conn, prefix, named):
    return sum(1 for t in FAMILIES.values() if t not in named)


@unittest.skipIf(ps is None, "famdb_pie_stats needs the Dfam libraries")
class TestComputeStats(unittest.TestCase):
    def run_stats(self, groups):
        with mock.patch.object(ps, "subtree_taxa_db", fake_subtree), \
             mock.patch.object(ps, "count_families_in_group", fake_count), \
             mock.patch.object(ps, "count_other_families", fake_other), \
             mock.patch.object(ps, "_log_other_candidates", lambda *a, **k: None):
            return ps.compute_stats(None, {}, "DF", "curated", groups)

    def test_group_of_several_taxa_counts_their_union(self):
        out = self.run_stats([("Both", [10, 20]), ("Third", 30)])
        self.assertEqual(out, [
            {"group": "Both", "taxon": [10, 20], "count": 3},
            {"group": "Third", "taxon": 30, "count": 1},
            {"group": "Other", "taxon": 0, "count": 2},
        ])

    def test_dropping_a_group_moves_its_families_to_other(self):
        out = self.run_stats([("Both", [10, 20])])
        self.assertEqual(out[-1], {"group": "Other", "taxon": 0, "count": 3})


if __name__ == "__main__":
    unittest.main()
