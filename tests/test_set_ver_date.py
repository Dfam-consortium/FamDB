"""utils/set_ver_date.py changes the root file only."""
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

from famdb_classes import FamDB
from famdb_partitions import md5_file
from .doubles import init_db_file

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "utils", "set_ver_date.py")


class TestSetVerDate(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="famdb-ver-")
        self.addCleanup(shutil.rmtree, self.tmp)
        self.files = init_db_file(os.path.join(self.tmp, "unittest"))

    def run_script(self, *args):
        return subprocess.run([sys.executable, SCRIPT, *args, self.tmp], capture_output=True, text=True, check=False)

    def test_only_the_root_changes(self):
        before = {k: md5_file(f) for k, f in self.files.items()}
        result = self.run_script("--db-version", "5.1", "--db-date", "2027-01-15")
        self.assertEqual(result.returncode, 0, result.stderr)
        after = {k: md5_file(f) for k, f in self.files.items()}
        self.assertEqual([k for k in after if after[k] != before[k]], ["0"])
        db = FamDB(self.tmp, "r")
        meta = db.get_metadata()
        db.close()
        self.assertEqual((meta["db_version"], meta["date"]), ("5.1", "2027-01-15"))
        self.assertIn("Copyright (C) 2027", meta["copyright"])
        self.assertIn("Release: Dfam_5.1\nDate   : 2027-01-15", meta["copyright"])

    def test_dry_run_and_a_bad_date_change_nothing(self):
        before = md5_file(self.files["0"])
        self.assertEqual(self.run_script("-n", "--db-version", "5.1").returncode, 0)
        self.assertEqual(self.run_script("--db-date", "Jan 2027").returncode, 2)
        self.assertEqual(md5_file(self.files["0"]), before)


if __name__ == "__main__":
    unittest.main()
