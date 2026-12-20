"""
utils/partition_dfam.py: per-taxon sizes from the stored models; chunks are
whole clades, cut at the lowest clade reaching --chunk-size, with an optional
--max-chunk-size ceiling.

partition_dfam imports the internal Dfam libraries; these tests run when the
FamDB checkout sits in the Dfam umbrella (../Dfam-Schema, ../Lib) and are
skipped otherwise.
"""
import argparse
import os
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
FAMDB = os.path.dirname(HERE)
UMBRELLA = os.path.dirname(FAMDB)
for p in (os.path.join(FAMDB, "utils"),
          os.path.join(UMBRELLA, "Dfam-Schema", "ORMs", "python"),
          os.path.join(UMBRELLA, "Lib")):
    if p not in sys.path:
        sys.path.append(p)

try:
    import partition_dfam as pd
except SystemExit:          # partition_dfam exits when the Dfam libraries are missing
    pd = None


def topology(parents):
    """T as build_T_topology makes it, from {node: parent} (root 1: parent None)."""
    T = {n: {"parent": p, "children": [], "filesize": 0, "tot_weight": 0, "chunk": None}
         for n, p in parents.items()}
    for n, p in parents.items():
        if p is not None:
            T[p]["children"].append(n)
    return T


def args(root_def=None):
    return argparse.Namespace(root_def=root_def)


@unittest.skipIf(pd is None, "Dfam-Schema/Lib not next to FamDB")
class TestChunkAssignment(unittest.TestCase):
    # 1 -> 2 -> {3, 4, 5, 6};  1 -> 7 -> 8
    PARENTS = {1: None, 2: 1, 3: 2, 4: 2, 5: 2, 6: 2, 7: 1, 8: 7}

    def assign(self, sizes, S, root_def=None):
        T = pd.apply_weights(topology(self.PARENTS), sizes, {n: 1 for n in sizes})
        F = pd.run_chunk_assignment(T, S, args(root_def))
        return T, F

    def check_complete(self, T, F):
        nodes = sorted(n for c in F.values() for n in c["nodes"])
        self.assertEqual(nodes, sorted(T))               # every node, once
        for cid, c in F.items():
            self.assertEqual(c["bytes"], sum(T[n]["filesize"] for n in c["nodes"]))
            for n in c["nodes"]:
                self.assertEqual(T[n]["chunk"], cid)

    def test_small_database_is_one_chunk(self):
        T, F = self.assign({3: 10, 8: 10}, S=100)
        self.check_complete(T, F)
        self.assertEqual(list(F), [0])

    def test_clades_stay_whole(self):
        # Node 2's species reach 160 together: one chunk rooted at 2, not split
        # to keep under S.
        T, F = self.assign({3: 40, 4: 40, 5: 40, 6: 40, 8: 30}, S=100)
        self.check_complete(T, F)
        self.assertEqual(len(F), 2)
        whole = F[1]
        self.assertEqual((whole["T_root"], whole["F_roots"]), (2, [2]))
        self.assertEqual(sorted(whole["nodes"]), [2, 3, 4, 5, 6])
        self.assertEqual(whole["bytes"], 160)

    def test_cut_at_the_lowest_clade_reaching_the_size(self):
        T, F = self.assign({3: 120, 4: 10, 8: 10}, S=100)
        self.check_complete(T, F)
        self.assertEqual(F[1]["nodes"], [3])             # 3 alone, 2 stays with the root
        self.assertIn(2, F[0]["nodes"])

    def test_ceiling_cuts_the_largest_subclades_whole(self):
        # S 100, max 150: node 2 (160) loses its largest subclade (5: 70, with
        # its child 9), which becomes its own chunk; the rest of 2 (90) stays
        # open, then joins the root.
        parents = dict(self.PARENTS)
        parents[9] = 5
        T = pd.apply_weights(topology(parents), {3: 30, 4: 30, 5: 40, 9: 30, 6: 30}, {})
        F = pd.run_chunk_assignment(T, 100, argparse.Namespace(root_def=None, max_chunk_size=150))
        self.check_complete(T, F)
        self.assertEqual(len(F), 2)
        self.assertEqual(F[1]["F_roots"], [5])
        self.assertEqual(sorted(F[1]["nodes"]), [5, 9])
        self.assertTrue(all(c["bytes"] <= 150 for c in F.values()))

    def test_oversized_taxon_is_logged(self):
        with self.assertLogs(pd.LOGGER, level="WARNING"):
            T = pd.apply_weights(topology(self.PARENTS), {3: 250, 4: 10, 8: 10}, {})
            F = pd.run_chunk_assignment(T, 100, argparse.Namespace(root_def=None, max_chunk_size=150))
        self.check_complete(T, F)
        self.assertEqual([c["bytes"] for c in F.values() if c["F_roots"] == [3]], [250])

    def test_root_def_subtrees_stay_in_chunk_zero(self):
        with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
            fh.write("7\n")
        try:
            T, F = self.assign({3: 60, 4: 60, 8: 500}, S=100, root_def=fh.name)
        finally:
            os.unlink(fh.name)
        self.check_complete(T, F)
        self.assertIn(7, F[0]["nodes"])
        self.assertIn(8, F[0]["nodes"])


@unittest.skipIf(pd is None, "Dfam-Schema/Lib not next to FamDB")
class TestQueryFilesizes(unittest.TestCase):
    def setUp(self):
        from sqlalchemy import create_engine, text
        from sqlalchemy.orm import sessionmaker
        self.engine = create_engine("sqlite://")
        with self.engine.begin() as c:
            c.execute(text("CREATE TABLE family (id INTEGER PRIMARY KEY, accession TEXT,"
                           " length INTEGER, description TEXT, disabled INTEGER)"))
            c.execute(text("CREATE TABLE family_clade (family_id INTEGER, dfam_taxdb_tax_id INTEGER)"))
            c.execute(text("CREATE TABLE hmm_model_data (family_id INTEGER PRIMARY KEY, hmm BLOB)"))
            rows = [  # id, accession, length, disabled, taxon, model bytes
                (1, "DF000000001", 100, 0, 10, 1000),
                (2, "DF000000002", 200, 0, 10, 3000),
                (3, "DF000000003", 300, 1, 10, 5000),   # disabled: not counted
                (4, "DR000000001", 50, 0, 10, 700),
                (5, "DR000000002", 60, 0, 20, None),    # no model
            ]
            for fid, acc, length, disabled, taxon, nbytes in rows:
                c.execute(text("INSERT INTO family VALUES (:i, :a, :l, 'desc', :d)"),
                          dict(i=fid, a=acc, l=length, d=disabled))
                c.execute(text("INSERT INTO family_clade VALUES (:i, :t)"), dict(i=fid, t=taxon))
                if nbytes is not None:
                    c.execute(text("INSERT INTO hmm_model_data VALUES (:i, :h)"),
                              dict(i=fid, h=bytes(nbytes)))
        self.session = sessionmaker(self.engine)()
        self.tmp = tempfile.mkdtemp()
        self.saved = dict(pd.FAMILY_OVERHEAD)
        for k in pd.FAMILY_OVERHEAD:
            pd.FAMILY_OVERHEAD[k] = 7

    def tearDown(self):
        pd.FAMILY_OVERHEAD.update(self.saved)
        self.session.close()
        import shutil
        shutil.rmtree(self.tmp)

    def sizes(self, model, cur):
        return pd.query_filesizes(self.session, model, cur,
                                  os.path.join(self.tmp, f"nodes_{cur}_{model}.pkl"))

    def test_hmm_weight_is_the_stored_model_size(self):
        sizes, counts = self.sizes("hmm", "curated")
        self.assertEqual(sizes, {10: 1000 + 3000 + 2 * 7})
        self.assertEqual(counts, {10: 2})

    def test_consensus_weight_is_the_length(self):
        sizes, _ = self.sizes("consensus", "curated")
        self.assertEqual(sizes, {10: 100 + 200 + 2 * 7})

    def test_uncurated_and_missing_model(self):
        with self.assertLogs(pd.LOGGER, level="WARNING"):
            sizes, counts = self.sizes("hmm", "uncurated")
        self.assertEqual(sizes, {10: 700 + 7, 20: 7})
        self.assertEqual(counts, {10: 1, 20: 1})

    def test_overheads_are_set(self):
        for k, v in self.saved.items():
            self.assertIsInstance(v, int, k)
            self.assertGreater(v, 0, k)


if __name__ == "__main__":
    unittest.main()
