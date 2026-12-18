"""
famdb_model_codec: HMMs stored with gzip (default) or hmmpack, written and read
through FamDBLeaf; and export_dfam --model-codec hmmpack.

The hmmpack tests need the pyhmmpack module (hmmpack's python/ directory) and
are skipped without it.
"""
import argparse
import gzip
import os
import pickle
import shutil
import sys
import tempfile
import unittest
from unittest import mock

import famdb_model_codec as mc
from famdb_classes import FamDBLeaf
from famdb_globals import COMPONENT_CH, COMPONENT_UH
from famdb_helper_methods import accession_bin
from .doubles import make_family, FILE_INFO, DB_INFO

try:
    import pyhmmpack
except ImportError:
    pyhmmpack = None

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "model_dfam_human.hmm")) as fh:
    MODEL = fh.read()


def stored(path, acc):
    with FamDBLeaf(path, "r") as db:
        return db.file[accession_bin(acc)][acc + ".model"][()].tobytes()


class Base(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.path = os.path.join(self.tmp, "t.curated.hmm.1.h5")

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write(self, codec, model=None, blob=None):
        with FamDBLeaf(self.path, "w", component_type=COMPONENT_CH, model_codec=codec) as db:
            db.set_metadata("ch.1", FILE_INFO, *DB_INFO)
            db.add_family(make_family("TEST0001", [1], "ACGT", model), model_blob=blob)
            db.finalize()

    def read_model(self):
        with FamDBLeaf(self.path, "r") as db:
            return db.get_family_by_accession("TEST0001").model


class TestGzip(Base):
    def test_default_is_gzip_and_recorded(self):
        self.write(None, model=MODEL)
        with FamDBLeaf(self.path, "r") as db:
            self.assertEqual(mc.file_codec(db.file), mc.GZIP)
        self.assertEqual(gzip.decompress(stored(self.path, "TEST0001")).decode(), MODEL)
        self.assertEqual(self.read_model(), MODEL)

    def test_file_without_attribute_reads_as_gzip(self):
        self.write(mc.GZIP, model=MODEL)
        with FamDBLeaf(self.path, "r+") as db:
            del db.file.attrs[mc.CODEC_ATTR]
        self.assertEqual(self.read_model(), MODEL)

    def test_unknown_codec(self):
        with self.assertRaises(ValueError):
            self.write("bzip2", model=MODEL)
        self.write(mc.GZIP, model=MODEL)
        with FamDBLeaf(self.path, "r+") as db:
            db.file.attrs[mc.CODEC_ATTR] = "bzip2"
        with self.assertRaises(ValueError):
            self.read_model()


@unittest.skipIf(pyhmmpack is None, "pyhmmpack not installed")
class TestHmmpack(Base):
    def test_text_model_packed_on_write(self):
        self.write(mc.HMMPACK, model=MODEL)
        blob = stored(self.path, "TEST0001")
        self.assertEqual(blob, pyhmmpack.encode(MODEL.encode()))
        self.assertLess(len(blob), len(gzip.compress(MODEL.encode())))
        self.assertEqual(self.read_model(), MODEL)

    def test_blob_from_gzip(self):
        blob = mc.from_gzip(gzip.compress(MODEL.encode()), mc.HMMPACK)
        self.write(mc.HMMPACK, blob=blob)
        self.assertEqual(stored(self.path, "TEST0001"), blob)
        self.assertEqual(self.read_model(), MODEL)

    def test_reading_without_pyhmmpack_says_what_to_install(self):
        self.write(mc.HMMPACK, model=MODEL)
        with mock.patch.dict(sys.modules, {"pyhmmpack": None}):
            with self.assertRaisesRegex(RuntimeError, "pyhmmpack"):
                self.read_model()


# export_dfam needs the internal Dfam libraries (see test_export_dfam.py)
from .test_export_dfam import export_dfam  # noqa: E402


@unittest.skipIf(pyhmmpack is None or export_dfam is None, "pyhmmpack or Dfam libraries missing")
class TestExportCodec(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def build(self, codec):
        chunk = os.path.join(self.tmp, "chunk.pkl")
        with open(chunk, "wb") as pf:
            for i in range(300):     # more than one batch of 256
                fam = make_family(f"DR{i:09d}", [1], None, None)
                pickle.dump((fam, gzip.compress(MODEL.replace("NAME  ", f"NAME  x{i}").encode())), pf)
        args = argparse.Namespace(from_embl=[], from_hmm=[], model_codec=codec, codec_threads=4)
        metadata = {k: v for k, v in zip(
            [export_dfam.META_FILE_INFO, export_dfam.META_DB_NAME, export_dfam.META_DB_VERSION,
             export_dfam.META_DB_DATE, export_dfam.META_DB_COPYRIGHT], [FILE_INFO, *DB_INFO])}
        out = os.path.join(self.tmp, codec)
        stats = export_dfam.build_component_from_pickles(
            args, COMPONENT_UH, 1, [chunk], out, [1], metadata, {})
        return f"{out}.uncurated.hmm.1.h5", stats

    def test_hmmpack_export_reads_back_identical(self):
        path, stats = self.build(mc.HMMPACK)
        self.assertEqual(stats["families"], 300)
        self.assertEqual(stats["codec"], mc.HMMPACK)
        self.assertLess(stats["stored_model_bytes"], stats["hmm_compressed_bytes"])
        with FamDBLeaf(path, "r") as db:
            self.assertEqual(mc.file_codec(db.file), mc.HMMPACK)
            for i in (0, 255, 256, 299):
                self.assertEqual(db.get_family_by_accession(f"DR{i:09d}").model,
                                 MODEL.replace("NAME  ", f"NAME  x{i}"))

    def test_gzip_export_stores_database_bytes(self):
        path, stats = self.build(mc.GZIP)
        self.assertEqual(stats["stored_model_bytes"], stats["hmm_compressed_bytes"])
        with FamDBLeaf(path, "r") as db:
            self.assertEqual(db.get_family_by_accession("DR000000007").model,
                             MODEL.replace("NAME  ", "NAME  x7"))


if __name__ == "__main__":
    unittest.main()
