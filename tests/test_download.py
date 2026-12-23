"""utils/download_dfam.py against a small release served over HTTP on this machine."""
import functools
import gzip
import http.server
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import unittest

from famdb_classes import FamDB, FamDBLeaf, FamDBRoot
from famdb_partitions import install_partitions, md5_file
from .doubles import init_db_file, make_family

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "utils", "download_dfam.py")


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *args):
        pass


class TestDownload(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="famdb-download-")
        self.addCleanup(shutil.rmtree, self.tmp)
        self.out = os.path.join(self.tmp, "installed")
        # release 5.1, and 5.2 in which only the curated consensus partition is new
        self.old = init_db_file(self.release_dir("5_1", "dfam51"))
        self.new = {key: shutil.copy(path, self.release_dir("5_2", os.path.basename(path)))
                    for key, path in self.old.items()}
        os.remove(self.new["cc.0"])
        building = self.release_dir("5_2", "new.building")
        with FamDBLeaf(building, "w", component_type="cc") as leaf:
            leaf.set_partition("cc.0", 1)
            leaf.add_family(make_family("TEST0009", [1], "ACGT", None))
            leaf.finalize()
        self.new["0"] = os.rename(self.new["0"], self.release_dir("5_2", "dfam52.0.h5")) \
            or self.release_dir("5_2", "dfam52.0.h5")
        with FamDBRoot(self.new["0"], "r+") as root:
            record = install_partitions([building], os.path.dirname(building), {1: "Root Node"}, "V2")
            self.new["cc.0"] = os.path.join(os.path.dirname(building), record["cc.0"]["filename"])
            root.write_partitions({**root.partitions, **record})
        for release, files in (("5_1", self.old), ("5_2", self.new)):
            open(os.path.join(self.tmp, "www", f"Dfam_{release}", f"RELEASE_DFAM_{release}"), "w").close()
            for path in files.values():
                with open(path, "rb") as src, gzip.open(path + ".gz", "wb") as dst:
                    shutil.copyfileobj(src, dst)
                with open(path + ".gz.md5", "w") as handle:
                    handle.write(f"{md5_file(path + '.gz')}  {os.path.basename(path)}.gz\n")
        handler = functools.partial(Quiet, directory=os.path.join(self.tmp, "www"))
        server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        self.addCleanup(server.server_close)
        self.addCleanup(server.shutdown)
        self.base = f"http://127.0.0.1:{server.server_port}"

    def release_dir(self, release, name):
        path = os.path.join(self.tmp, "www", f"Dfam_{release}", "families", "FamDB")
        os.makedirs(path, exist_ok=True)
        return os.path.join(path, name)

    def download(self, release, *args, answers=""):
        return subprocess.run(
            [sys.executable, SCRIPT, "-o", self.out, "-u",
             f"{self.base}/Dfam_{release}/families/FamDB/", *args],
            input=answers, capture_output=True, text=True, check=False)

    def installed(self):
        return sorted(os.listdir(self.out))

    @staticmethod
    def names(files, *keys):
        return sorted(os.path.basename(files[k]) for k in keys)

    def test_chosen_partitions_and_the_root(self):
        # components 1 (curated consensus) and 2 (curated HMMs), of those partition 2
        result = self.download("5_1", answers="1,2\n2\n")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Genus Node", result.stdout)
        self.assertEqual(self.installed(), self.names(self.old, "0", "cc.0", "ch.2"))
        FamDB(self.out, "r").close()

    def test_update_gets_only_what_changed(self):
        self.download("5_1", answers="1,3\n")
        os.utime(os.path.join(self.out, os.path.basename(self.old["uc.1"])), (1, 1))
        mine = os.path.join(self.out, "mine.h5")
        open(mine, "w").close()
        result = self.download("5_2", "--update")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(f"{os.path.basename(self.old['uc.1'])}: already present", result.stdout)
        self.assertEqual(self.installed(), sorted(self.names(self.new, "0", "cc.0", "uc.1") + ["mine.h5"]))
        self.assertEqual(os.stat(os.path.join(self.out, self.names(self.new, "uc.1")[0])).st_mtime, 1)
        os.remove(mine)
        db = FamDB(self.out, "r")
        self.assertIsNotNone(db.get_family_by_accession("TEST0009"))
        db.close()

    def test_a_failed_update_leaves_the_old_release(self):
        self.download("5_1", answers="1\n")
        before = self.installed()
        os.remove(self.new["cc.0"] + ".gz")
        result = self.download("5_2", "--update")
        self.assertEqual(result.returncode, 1)
        self.assertIn("The installed release was not changed", result.stdout)
        self.assertEqual([f for f in self.installed() if f.endswith(".h5")], before)
        FamDB(self.out, "r").close()

    def test_a_file_that_is_not_the_listed_one_is_refused(self):
        path = self.old["cc.0"] + ".gz"
        with gzip.open(path, "wb") as handle:
            handle.write(b"something else")
        with open(path + ".md5", "w") as handle:
            handle.write(md5_file(path))
        result = self.download("5_1", answers="1\n")
        self.assertIn("not the file the release lists", result.stdout)
        self.assertEqual(result.returncode, 1)
        self.assertNotIn(os.path.basename(self.old["cc.0"]), self.installed())

    def test_appended_families_stop_an_update(self):
        self.download("5_1", answers="1\n")
        db = FamDB(self.out, "r+")
        db.components["cc"][0].add_family(make_family("MINE0001", [1], "ACGT", None))
        db.finalize()
        db.close()
        before = self.installed()
        result = self.download("5_2", "--update")
        self.assertIn("families were added to", result.stdout)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(self.installed(), before)

    def test_dry_run_installs_nothing(self):
        result = self.download("5_1", "--dry-run", answers="1\n")
        self.assertIn("[dry-run] " + os.path.basename(self.old["cc.0"]), result.stdout)
        self.assertEqual(result.returncode, 0)
        self.assertFalse(os.path.exists(self.out))


if __name__ == "__main__":
    unittest.main()
