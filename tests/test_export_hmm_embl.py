"""utils/exportHMMAndEMBL.py: the files' header and the batches (no database)."""
import os
import sys
import tempfile
import unittest

sys.path.append(os.path.join(os.path.dirname(__file__), "..", "utils"))
try:
    import exportHMMAndEMBL
except SystemExit:      # no Dfam libraries
    exportHMMAndEMBL = None


@unittest.skipIf(exportHMMAndEMBL is None, "needs the Dfam libraries (Dfam-Schema ORMs, Lib)")
class TestExportHMMAndEMBL(unittest.TestCase):
    def test_copyright_year_is_the_releases(self):
        """Not the year the files are made in: a January release may be built in December."""
        with tempfile.TemporaryDirectory() as tmp:
            batch = os.path.join(tmp, "batch-1-2.hmm")
            with open(batch, "w") as fh:
                fh.write("HMMER3/f\nNAME a\n//\nHMMER3/f\nNAME b\n//\n")
            files = exportHMMAndEMBL.concatenate_files(
                [batch], os.path.join(tmp, "Dfam-curated_only"), "hmm", None, "5.1", "2031-02-03")
            self.assertEqual([os.path.basename(f) for f in files], ["Dfam-curated_only.hmm"])
            with open(files[0]) as fh:
                text = fh.read()
        self.assertIn("#   Copyright (C) 2031 The Dfam consortium.", text)
        self.assertIn("#   Release: Dfam_5.1\n#   Date   : 2031-02-03", text)
        self.assertEqual(text.count("//\n"), 2)

    def test_only_files_with_a_size_limit_are_numbered(self):
        """The curated families are one file whatever their size, so its name stays the same."""
        record = "HMMER3/f\nNAME a\n//\n"
        for limit, expected in ((1, ["Dfam-1.hmm", "Dfam-2.hmm", "Dfam-3.hmm"]), (None, ["Dfam.hmm"])):
            with tempfile.TemporaryDirectory() as tmp:
                batch = os.path.join(tmp, "batch-1-3.hmm")
                with open(batch, "w") as fh:
                    fh.write(record * 3)
                files = exportHMMAndEMBL.concatenate_files(
                    [batch], os.path.join(tmp, "Dfam"), "hmm", limit, "5.1", "2031-02-03")
                self.assertEqual([os.path.basename(f) for f in files], expected)
                count = 0
                for name in files:
                    with open(name) as fh:
                        count += fh.read().count("//\n")
                self.assertEqual(count, 3)

    def test_batches_cover_every_family_once(self):
        ids = [3, 4, 9, 10, 11, 50, 51]
        for count in (1, 2, 3, 7, 20):
            batches = exportHMMAndEMBL.make_batches(ids, count)
            self.assertLessEqual(len(batches), count)
            self.assertEqual([i for a, b in batches for i in ids if a <= i <= b], ids)
        self.assertEqual(exportHMMAndEMBL.make_batches([], 4), [])


if __name__ == "__main__":
    unittest.main()
