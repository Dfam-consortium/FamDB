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
from .doubles import make_family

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
class TestTaxonMap(unittest.TestCase):
    def test_a_family_in_several_files_is_listed_once(self):
        maps = {"uh.10": {"5": ["DR1", "DR2"]}, "ch.0": {"1": ["DF1", "DF2"]},
                "cc.0": {"1": ["DF1", "SUPP"]}, "uc.2": {"5": ["DR1", "DR2"]}}
        self.assertEqual(export_dfam.merge_family_taxon_maps(maps),
                         {"1": ["DF1", "SUPP", "DF2"], "5": ["DR1", "DR2"]})


@unittest.skipIf(export_dfam is None, "Dfam-Schema/Lib not next to FamDB")
class TestCompletePartitionPlan(unittest.TestCase):
    """A plan made for an earlier release, with taxa added to the database since."""
    TREE = {1: 1, 2: 1, 3: 1, 4: 2, 40: 4, 41: 40, 9: 9}

    def setUp(self):
        from sqlalchemy import create_engine, text
        from sqlalchemy.orm import Session
        engine = create_engine("sqlite://")
        with engine.begin() as conn:
            conn.execute(text("CREATE TABLE family_clade (family_id INT, dfam_taxdb_tax_id INT)"))
            conn.execute(text("CREATE TABLE ncbi_taxdb_nodes (tax_id INT, parent_id INT)"))
            for t, parent in self.TREE.items():
                conn.execute(text(f"INSERT INTO ncbi_taxdb_nodes VALUES ({t}, {parent})"))
        self.session = Session(engine)
        self.addCleanup(self.session.close)
        self.nodes = {"cc": {0: [1, 2, 3, 4]}, "uh": {0: [1, 3], 7: [2, 4]}, "uc": None}

    def families_at(self, *taxa):
        from sqlalchemy import text
        for n, t in enumerate(taxa):
            self.session.execute(text(f"INSERT INTO family_clade VALUES ({n}, {t})"))

    def test_new_taxon_joins_its_nearest_ancestor(self):
        self.families_at(1, 4, 41)     # 41 and its parent 40 are new, below 4
        self.assertEqual(export_dfam.complete_partition_plan(self.session, self.nodes), {40, 41})
        self.assertEqual(sorted(self.nodes["uh"][7]), [2, 4, 40, 41])
        self.assertEqual(self.nodes["uh"][0], [1, 3])
        self.assertEqual(sorted(self.nodes["cc"][0]), [1, 2, 3, 4, 40, 41])

    def test_a_complete_plan_is_left_alone(self):
        self.families_at(1, 2, 4)
        self.assertEqual(export_dfam.complete_partition_plan(self.session, self.nodes), set())
        self.assertEqual(self.nodes["uh"], {0: [1, 3], 7: [2, 4]})

    def test_a_taxon_outside_the_tree_stops_the_export(self):
        self.families_at(9)
        with self.assertRaisesRegex(Exception, "rerun partition_dfam.py"):
            export_dfam.complete_partition_plan(self.session, self.nodes)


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
            db.set_partition("ch.1", 1)
            db.add_family(make_family("TEST0001", [1], "ACGT", None), model_blob=blob)
            db.finalize()
        with FamDBLeaf(self.path, "r") as db:
            stored = db.file[accession_bin("TEST0001")]["TEST0001.model"][()].tobytes()
            self.assertEqual(stored, blob)
            self.assertEqual(db.get_family_by_accession("TEST0001").model, self.HMM)

    def test_text_model_still_compressed_here(self):
        with FamDBLeaf(self.path, "w", component_type=COMPONENT_CH) as db:
            db.set_partition("ch.1", 1)
            db.add_family(make_family("TEST0001", [1], "ACGT", self.HMM))
            db.finalize()
        with FamDBLeaf(self.path, "r") as db:
            stored = db.file[accession_bin("TEST0001")]["TEST0001.model"][()].tobytes()
            self.assertEqual(gzip.decompress(stored).decode(), self.HMM)


if __name__ == "__main__":
    unittest.main()
