"""
utils/export_dfam.py: where the export puts its files, and which component
files get the --from-embl / --from-hmm (Supplemental.embl) families.

export_dfam imports the internal Dfam libraries; these tests run when the
FamDB checkout sits in the Dfam umbrella (../Dfam-Schema, ../Lib) and are
skipped otherwise.
"""
import argparse
import os
import shutil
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
    import export_dfam
except SystemExit:          # export_dfam exits when the Dfam libraries are missing
    export_dfam = None

import gzip

from famdb_classes import FamDBLeaf
from famdb_globals import COMPONENT_CC, COMPONENT_CH, COMPONENT_UC, COMPONENT_UH
from famdb_helper_methods import accession_bin
from .doubles import make_family, FILE_INFO, DB_INFO

EMBL = """ID   SUPP1; SV 1; linear; DNA; STD; UNC; 4 BP.
NM   SUPP1
XX
CC        Species: root
XX
SQ   Sequence 4 BP;
     acgt                                                               4
//
ID   SUPP2; SV 1; linear; DNA; STD; UNC; 4 BP.
NM   SUPP2
XX
CC        Species: Vertebrata
XX
SQ   Sequence 4 BP;
     ttga                                                               4
//
"""
LOOKUP = {"root": 1, "Vertebrata": 7742}


@unittest.skipIf(export_dfam is None, "Dfam-Schema/Lib not next to FamDB")
class TestImportedFamilies(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.embl = os.path.join(self.tmp, "supp.embl")
        with open(self.embl, "w") as fh:
            fh.write(EMBL)
        self.args = argparse.Namespace(from_embl=[self.embl], from_hmm=[])

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def accessions(self, component, nodes):
        return sorted(f.accession for f in
                      export_dfam.imported_families(self.args, component, nodes, LOOKUP))

    def test_embl_families_only_in_curated_consensus(self):
        nodes = [1, 7742]
        self.assertEqual(self.accessions(COMPONENT_CC, nodes), ["SUPP1", "SUPP2"])
        for comp in (COMPONENT_CH, COMPONENT_UC, COMPONENT_UH):
            self.assertEqual(self.accessions(comp, nodes), [], comp)

    def test_embl_families_only_in_partitions_with_their_clade(self):
        self.assertEqual(self.accessions(COMPONENT_CC, [1, 2]), ["SUPP1"])
        self.assertEqual(self.accessions(COMPONENT_CC, [7742, 7777]), ["SUPP2"])
        self.assertEqual(self.accessions(COMPONENT_CC, [9606]), [])


@unittest.skipIf(export_dfam is None, "Dfam-Schema/Lib not next to FamDB")
class TestMoveIntoFamdbDir(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.other = tempfile.mkdtemp()
        self.cwd = os.getcwd()
        os.chdir(self.other)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.tmp)
        shutil.rmtree(self.other)

    def touch(self, *names):
        for n in names:
            open(os.path.join(self.tmp, n), "w").close()

    def test_absolute_path_from_another_directory(self):
        self.touch("dfam51.0.h5", "dfam51.curated.hmm.1.h5", "dfam51x.0.h5", "notes.txt")
        out = os.path.join(self.tmp, "dfam51")
        self.assertEqual(export_dfam.move_into_famdb_dir(out), out)
        self.assertEqual(sorted(os.listdir(out)), ["dfam51.0.h5", "dfam51.curated.hmm.1.h5"])
        self.assertEqual(sorted(os.listdir(self.tmp)), ["dfam51", "dfam51x.0.h5", "notes.txt"])
        self.assertEqual(os.listdir(self.other), [])

    def test_relative_path(self):
        os.chdir(self.tmp)
        self.touch("dfam51.0.h5")
        self.assertEqual(export_dfam.move_into_famdb_dir("dfam51"), "dfam51")
        self.assertEqual(os.listdir(os.path.join(self.tmp, "dfam51")), ["dfam51.0.h5"])


class TestModelBlob(unittest.TestCase):
    """The export hands add_family the database's gzip bytes (model_blob)."""
    HMM = "HMMER3/f [3.1b2 | February 2015]\nNAME  TEST0001\nLENG  4\n//\n"

    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.path = os.path.join(self.tmp, "t.curated.hmm.1.h5")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def test_gzip_bytes_stored_once(self):
        blob = gzip.compress(self.HMM.encode())
        with FamDBLeaf(self.path, "w", component_type=COMPONENT_CH) as db:
            db.set_metadata("ch.1", FILE_INFO, *DB_INFO)
            db.add_family(make_family("TEST0001", [1], "ACGT", None), model_blob=blob)
            db.finalize()
        with FamDBLeaf(self.path, "r") as db:
            stored = db.file[accession_bin("TEST0001")]["TEST0001.model"][()].tobytes()
            self.assertEqual(stored, blob)
            self.assertEqual(db.get_family_by_accession("TEST0001").model, self.HMM)

    def test_text_model_still_compressed_here(self):
        with FamDBLeaf(self.path, "w", component_type=COMPONENT_CH) as db:
            db.set_metadata("ch.1", FILE_INFO, *DB_INFO)
            db.add_family(make_family("TEST0001", [1], "ACGT", self.HMM))
            db.finalize()
        with FamDBLeaf(self.path, "r") as db:
            stored = db.file[accession_bin("TEST0001")]["TEST0001.model"][()].tobytes()
            self.assertEqual(gzip.decompress(stored).decode(), self.HMM)


if __name__ == "__main__":
    unittest.main()
