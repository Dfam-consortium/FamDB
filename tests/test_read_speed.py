"""
Reading speed-ups in 'famdb.py families': models read undecoded and decoded ahead of
the output in threads (--threads), and taxon names from the root file's names cache.
Each must give exactly the output of the plain path.
"""
import os
import random
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest

import famdb_model_codec as mc
from famdb_classes import FamDB, FamDBLeaf
from famdb_globals import COMPONENT_CH
from famdb_helper_methods import finish_model, ordered_prefetch, pending_model
from .doubles import init_db_file, make_family, FILE_INFO, DB_INFO

try:
    import pyhmmpack
except ImportError:
    pyhmmpack = None

HERE = os.path.dirname(os.path.abspath(__file__))
FAMDB = os.path.join(HERE, "..", "famdb.py")
with open(os.path.join(HERE, "model_dfam_human.hmm")) as fh:
    MODEL = fh.read()


class TestOrderedPrefetch(unittest.TestCase):
    def test_order_kept(self):
        rng = random.Random(1)
        delays = [rng.random() / 500 for _ in range(60)]

        def slow(i):
            time.sleep(delays[i])
            return i * i

        for threads in (1, 2, 4, 8):
            self.assertEqual(list(ordered_prefetch(slow, range(60), threads)),
                             [i * i for i in range(60)], f"threads={threads}")

    def test_window_bounds_work_in_flight(self):
        lock = threading.Lock()
        state = {"started": 0, "yielded": 0, "most_ahead": 0}

        def work(i):
            with lock:
                state["started"] += 1
                state["most_ahead"] = max(state["most_ahead"], state["started"] - state["yielded"])
            return i

        for _ in ordered_prefetch(work, range(200), threads=4, window=6):
            time.sleep(0.0005)
            with lock:
                state["yielded"] += 1
        self.assertLessEqual(state["most_ahead"], 6)

    def test_errors_reach_the_caller(self):
        def fail(i):
            if i == 3:
                raise ValueError("bad model")
            return i

        with self.assertRaisesRegex(ValueError, "bad model"):
            list(ordered_prefetch(fail, range(10), threads=4))


class TestDeferredDecode(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def leaf(self, codec):
        path = os.path.join(self.tmp, f"{codec}.curated.hmm.1.h5")
        with FamDBLeaf(path, "w", component_type=COMPONENT_CH, model_codec=codec) as db:
            db.set_metadata("ch.1", FILE_INFO, *DB_INFO)
            db.add_family(make_family("TEST0001", [1], "ACGT", MODEL))
            db.finalize()
        return path

    def check(self, codec):
        with FamDBLeaf(self.leaf(codec), "r") as db:
            fam = db.get_family_by_accession("TEST0001", decode=False)
            self.assertIsNone(fam.model)
            self.assertIsNotNone(pending_model(fam))
            self.assertIs(finish_model(fam), fam)
            self.assertEqual(fam.model, MODEL)
            self.assertIsNone(pending_model(fam))
            self.assertEqual(db.get_family_by_accession("TEST0001").model, MODEL)

    def test_gzip(self):
        self.check(mc.GZIP)

    @unittest.skipIf(pyhmmpack is None, "pyhmmpack not installed")
    def test_hmmpack(self):
        self.check(mc.HMMPACK)

    def test_finish_without_pending_is_a_no_op(self):
        fam = make_family("TEST0009", [1], "ACGT", "<model>")
        self.assertEqual(finish_model(fam).model, "<model>")


class TestFamiliesCommand(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="famdb-read-speed-")
        init_db_file(os.path.join(cls.dir, "unittest"))
        famdb = FamDB(cls.dir, "r+")
        famdb.build_pruned_tree()
        famdb.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir)

    def test_merged_getter_carries_the_pending_model(self):
        famdb = FamDB(self.dir, "r")
        try:
            fam = famdb.get_family_by_accession_merged("TEST0001", decode=False)
            self.assertEqual(fam.consensus, "ACGT")  # metadata from the consensus file
            self.assertIsNone(fam.model)
            self.assertEqual(finish_model(fam).model, "<model1>")
            self.assertEqual(famdb.get_family_by_accession_merged("TEST0001").model, "<model1>")
        finally:
            famdb.close()

    def test_threads_give_the_same_output(self):
        def run(*args):
            return subprocess.run([sys.executable, FAMDB, "-i", self.dir, "families", *args],
                                  capture_output=True, text=True, check=False)

        for fmt in ("hmm", "embl", "fasta_name", "summary"):
            plain = run("--threads", "1", "--format", fmt, "-ad", "4")
            self.assertEqual(plain.returncode, 0, plain.stderr)
            for threads in ("4", "16"):
                other = run("--threads", threads, "--format", fmt, "-ad", "4")
                self.assertEqual(other.stdout, plain.stdout, f"{fmt}, {threads} threads")
                self.assertEqual(other.stderr, plain.stderr, f"{fmt}, {threads} threads")
        self.assertIn("<model1>", run("--format", "hmm", "-ad", "4").stdout)

    def test_taxon_names_from_cache_match_the_file(self):
        famdb = FamDB(self.dir, "r")
        try:
            root = famdb.files[0]
            self.assertTrue(root.names_dump)
            ids = [int(t) for t in root.names_dump] + [999999]
            cached = [root.get_taxon_name(t, kind) for t in ids
                      for kind in ("scientific name", "sanitized scientific name", "no such kind")]
            root.names_dump = {}  # force the per-node read
            from_file = [root.get_taxon_name(t, kind) for t in ids
                         for kind in ("scientific name", "sanitized scientific name", "no such kind")]
            self.assertEqual([list(x) for x in cached], [list(x) for x in from_file])
            self.assertEqual(list(root.get_taxon_name(999999)), ["Not Found", "N/A"])
        finally:
            famdb.close()


if __name__ == "__main__":
    unittest.main()
