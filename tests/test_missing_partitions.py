"""
HMM output when a partition is not installed: families whose HMMs are in a missing
partition used to be left out without a word (5 of 1,401 human families came out of a
Dfam 3.9 export without its Bilateria partition, with no message and exit status 0).
"""
import glob
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

from famdb_classes import FamDB
from .doubles import init_db_file

FAMDB = os.path.join(os.path.dirname(__file__), "..", "famdb.py")


class TestMissingPartitions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="famdb-missing-")
        init_db_file(os.path.join(cls.dir, "unittest"))
        famdb = FamDB(cls.dir, "r+")
        famdb.build_pruned_tree()
        famdb.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir)

    def run_famdb(self, db_dir, *args):
        return subprocess.run([sys.executable, FAMDB, "-i", db_dir, *args],
                              capture_output=True, text=True, check=False)

    def without(self, pattern):
        """A copy of the test database without the files matching 'pattern'."""
        copy = tempfile.mkdtemp(prefix="famdb-missing-copy-")
        self.addCleanup(shutil.rmtree, copy)
        for path in glob.glob(os.path.join(self.dir, "*.h5")):
            if not glob.fnmatch.fnmatch(os.path.basename(path), pattern):
                shutil.copy(path, copy)
        return copy

    def test_all_installed_says_nothing(self):
        result = self.run_famdb(self.dir, "families", "--format", "hmm", "-ad", "4")
        self.assertEqual(result.returncode, 0)
        self.assertNotIn("left out", result.stderr)
        self.assertIn("<model1>", result.stdout)

    def test_missing_hmm_partition_is_reported(self):
        # Genus (4) needs HMM partitions 1 (root) and 2 (Genus); TEST0004 is in 2
        partial_dir = self.without("unittest.curated.hmm.2.h5")
        result = self.run_famdb(partial_dir, "families", "--format", "hmm", "-ad", "4")
        self.assertIn("<model1>", result.stdout)  # partition 1 still comes out
        self.assertIn("1 family for '4' was left out of the HMM output", result.stderr)
        self.assertIn("unittest.curated.hmm.2.h5 [Genus Node]", result.stderr)
        self.assertNotIn("unittest.curated.hmm.1.h5", result.stderr)
        # The answer is incomplete, so it is an error (the user, 2026-12-17)
        self.assertEqual(result.returncode, 3)

    def test_missing_hmm_partition_is_reported_for_one_family(self):
        partial_dir = self.without("unittest.curated.hmm.2.h5")
        result = self.run_famdb(partial_dir, "family", "--format", "hmm", "TEST0004")
        self.assertIn("unittest.curated.hmm.2.h5", result.stderr)
        self.assertEqual(result.returncode, 3)

    def test_a_family_with_no_hmm_partition_is_not_reported(self):
        # every partition installed: TEST0004 simply has no model
        result = self.run_famdb(self.dir, "family", "--format", "hmm", "TEST0004")
        self.assertNotIn("left out", result.stderr)
        self.assertEqual(result.returncode, 0)

    def test_a_missing_component_is_an_error(self):
        # uncurated files left out (-e uc), uncurated families asked for
        result = subprocess.run([sys.executable, FAMDB, "-e", "uc", "-i", self.dir, "families", "--format", "summary", "-ad", "7"], capture_output=True, text=True, check=False)
        self.assertIn("uncurated component is not present", result.stderr)
        self.assertEqual(result.returncode, 3)

    def test_a_command_that_fails_exits_non_zero(self):
        # it printed the traceback and exited 0, so callers took a crash for an answer
        code = ("import sys, famdb\n"
                "def boom(args): raise RuntimeError('boom')\n"
                "famdb.command_info = boom\n"
                f"sys.argv = ['famdb.py', '-i', {self.dir!r}, 'info']\n"
                "famdb.main()\n")
        result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True,
                                cwd=os.path.dirname(FAMDB), check=False)
        self.assertIn("RuntimeError: boom", result.stderr)
        self.assertEqual(result.returncode, 1)

    def test_a_whole_database_query_warns_but_is_not_an_error(self):
        # root with descendants reads whatever is installed (the user: a warning, not an error)
        partial_dir = self.without("unittest.curated.hmm.2.h5")
        for term in ("1", "root"):
            result = self.run_famdb(partial_dir, "families", "--format", "hmm", "-d", term)
            self.assertIn("<model1>", result.stdout)
            self.assertIn("WARNING", result.stderr)
            self.assertIn("unittest.curated.hmm.2.h5 [Genus Node]", result.stderr)
            self.assertNotIn("ERROR", result.stderr)
            self.assertEqual(result.returncode, 0)
        # the warning comes before the output
        merged = subprocess.run([sys.executable, FAMDB, "-i", partial_dir, "families", "--format", "hmm",
                                 "-d", "1"], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        self.assertLess(merged.index("unittest.curated.hmm.2.h5"), merged.index("<model1>"))

    def test_a_whole_database_query_with_everything_installed_says_nothing(self):
        result = self.run_famdb(self.dir, "families", "--format", "hmm", "-d", "1")
        self.assertEqual(result.stderr.strip(), "")
        self.assertEqual(result.returncode, 0)

    def test_a_component_excluded_on_purpose_is_not_warned_about(self):
        result = subprocess.run([sys.executable, FAMDB, "-e", "uc", "-i", self.dir, "families",
                                 "--format", "summary", "-d", "1"], capture_output=True, text=True, check=False)
        self.assertNotIn("not installed", result.stderr)
        self.assertEqual(result.returncode, 0)

    # 'family' with a name or accession that is not there (REVIEW-FOLLOWUPS item 20): any unknown name,
    # even a made-up one, was reported as "found in index but missing from all loaded component files
    # (possible data integrity issue)", though nothing had looked it up in any index.
    def test_an_unknown_family_is_reported_as_not_found(self):
        for term in ("NoSuchFamily", "DF999999999", "DR999999999"):
            result = self.run_famdb(self.dir, "family", "--format", "summary", term)
            self.assertIn(f"No family with accession or name '{term}'", result.stderr)
            self.assertNotIn("data integrity", result.stderr)
            self.assertEqual(result.stdout, "")
            self.assertEqual(result.returncode, 3)

    def test_an_unknown_family_names_the_partitions_that_are_not_installed(self):
        partial_dir = self.without("unittest.curated.hmm.2.h5")
        result = self.run_famdb(partial_dir, "family", "--format", "summary", "NoSuchFamily")
        self.assertIn("No family with accession or name 'NoSuchFamily' in the installed files", result.stderr)
        self.assertIn("unittest.curated.hmm.2.h5 [Genus Node]", result.stderr)
        self.assertNotIn("data integrity", result.stderr)
        self.assertEqual(result.returncode, 3)

    def test_an_unknown_family_of_a_missing_component_says_so(self):
        result = subprocess.run([sys.executable, FAMDB, "-e", "uc", "-i", self.dir, "family", "--format",
                                 "summary", "DR999999999"], capture_output=True, text=True, check=False)
        self.assertIn("uncurated component is not present", result.stderr)
        self.assertNotIn("data integrity", result.stderr)
        self.assertEqual(result.returncode, 3)

    def test_a_known_family_is_still_found(self):
        for term in ("TEST0001", "DR000000001"):
            result = self.run_famdb(self.dir, "family", "--format", "summary", term)
            self.assertIn(term, result.stdout)
            self.assertEqual(result.stderr.strip(), "")
            self.assertEqual(result.returncode, 0)

    def test_consensus_output_is_not_affected(self):
        partial_dir = self.without("unittest.curated.hmm.2.h5")
        result = self.run_famdb(partial_dir, "families", "--format", "fasta_name", "-ad", "4", "--curated")
        self.assertNotIn("left out", result.stderr)
        self.assertEqual(result.returncode, 0)
