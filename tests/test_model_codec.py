"""
famdb_model_codec: HMMs stored with gzip (default) or hmmpack, written and read
through FamDBLeaf; database blobs of either format (gzip before Dfam 5.1, hmmpack
from 5.1) converted to the file's codec; and export_dfam --model-codec.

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

    def test_reading_without_pyhmmpack_says_what_to_install(self):
        self.write(mc.HMMPACK, model=MODEL)
        with mock.patch.dict(sys.modules, {"pyhmmpack": None}):
            with self.assertRaisesRegex(RuntimeError, "pyhmmpack"):
                self.read_model()


needs_pyhmmpack = unittest.skipIf(pyhmmpack is None, "pyhmmpack not installed")


class TestFromDatabase(Base):
    """from_db: a blob from hmm_model_data.hmm, in either format, into a file of either codec."""

    def store_from_db(self, db_blob, codec):
        self.write(codec, blob=mc.from_db(db_blob, codec))
        return stored(self.path, "TEST0001")

    def test_gzip_blob_to_gzip_file_unchanged(self):
        db_blob = gzip.compress(MODEL.encode())
        # no hmmpack involved: pyhmmpack is not needed
        with mock.patch.dict(sys.modules, {"pyhmmpack": None}):
            self.assertEqual(self.store_from_db(db_blob, mc.GZIP), db_blob)
            self.assertEqual(self.read_model(), MODEL)

    @needs_pyhmmpack
    def test_gzip_blob_to_hmmpack_file(self):
        stored_blob = self.store_from_db(gzip.compress(MODEL.encode()), mc.HMMPACK)
        self.assertEqual(stored_blob, pyhmmpack.encode(MODEL.encode()))
        self.assertEqual(self.read_model(), MODEL)

    @needs_pyhmmpack
    def test_hmmpack_blob_to_hmmpack_file_unchanged(self):
        db_blob = pyhmmpack.encode(MODEL.encode())
        self.assertEqual(self.store_from_db(db_blob, mc.HMMPACK), db_blob)
        self.assertEqual(self.read_model(), MODEL)

    @needs_pyhmmpack
    def test_hmmpack_blob_to_gzip_file(self):
        stored_blob = self.store_from_db(pyhmmpack.encode(MODEL.encode()), mc.GZIP)
        self.assertEqual(stored_blob[:2], mc.GZIP_MAGIC)
        self.assertEqual(gzip.decompress(stored_blob).decode(), MODEL)
        with FamDBLeaf(self.path, "r") as db:
            self.assertEqual(mc.file_codec(db.file), mc.GZIP)
        self.assertEqual(self.read_model(), MODEL)

    def test_db_format_and_text_of_gzip(self):
        db_blob = gzip.compress(MODEL.encode())
        self.assertEqual(mc.db_format(db_blob), mc.GZIP)
        self.assertEqual(mc.db_text(db_blob), MODEL)

    @needs_pyhmmpack
    def test_db_format_and_text_of_hmmpack(self):
        db_blob = pyhmmpack.encode(MODEL.encode())
        self.assertEqual(mc.db_format(db_blob), mc.HMMPACK)
        self.assertEqual(mc.db_text(db_blob), MODEL)

    def test_garbage_blob_is_not_stored(self):
        for garbage in (b"", MODEL.encode(), b"\x05\x00\x01\x02"):
            for codec in mc.CODECS:
                with self.subTest(garbage=garbage[:8], codec=codec):
                    with self.assertRaisesRegex(ValueError, "neither gzip .* nor hmmpack"):
                        mc.from_db(garbage, codec)
            with self.assertRaises(ValueError):
                mc.db_text(garbage)

    @needs_pyhmmpack
    def test_corrupt_hmmpack_blob_to_gzip_raises(self):
        with self.assertRaises(ValueError):    # pyhmmpack.HmmpackError
            mc.from_db(b"\x02truncated", mc.GZIP)

    def test_unknown_codec(self):
        with self.assertRaises(ValueError):
            mc.from_db(gzip.compress(MODEL.encode()), "bzip2")


try:  # the loader needs SQLAlchemy and the Dfam ORMs (the Dfam admin environment)
    import famdb_data_loaders
except ImportError:
    famdb_data_loaders = None


@unittest.skipIf(famdb_data_loaders is None, "needs SQLAlchemy and the Dfam ORMs")
class TestLoaderDecodesEitherFormat(unittest.TestCase):
    """_build_family without defer_model_decompress (exportHMMAndEMBL's path)."""

    def build(self, db_blob):
        from collections import defaultdict
        from types import SimpleNamespace
        record = SimpleNamespace(
            id=1, name="n", accession="DF000000001", title="t", version=1,
            consensus="ACGT", length=4, description="d", date_created=None,
            date_modified=None, refineable=0, target_site_cons=None,
            hmm_general_threshold=None, classification_id=None, hmm_maxl=None,
            model_mask=0,
        )
        bd = defaultdict(dict)
        bd["hmm"] = {1: db_blob}
        return famdb_data_loaders._build_family(record, bd, {}, is_hmm=True)

    def test_gzip_blob(self):
        self.assertEqual(self.build(gzip.compress(MODEL.encode())).model, MODEL)

    @needs_pyhmmpack
    def test_hmmpack_blob(self):
        self.assertEqual(self.build(pyhmmpack.encode(MODEL.encode())).model, MODEL)

    def test_deferred_blob_left_alone(self):
        from collections import defaultdict
        from types import SimpleNamespace
        family = famdb_data_loaders._build_family(
            SimpleNamespace(id=1, name="n", accession="DF000000001", title="t", version=1,
                            consensus="ACGT", length=4, description="d", date_created=None,
                            date_modified=None, refineable=0, target_site_cons=None,
                            hmm_general_threshold=None, classification_id=None,
                            hmm_maxl=None, model_mask=0),
            defaultdict(dict, hmm={1: b"garbage"}), {}, is_hmm=True,
            defer_model_decompress=True)
        self.assertIsNone(family.model)

    def test_garbage_blob(self):
        with self.assertRaises(ValueError):
            self.build(b"garbage")


# export_dfam needs the internal Dfam libraries (see test_export_dfam.py)
from .test_export_dfam import export_dfam  # noqa: E402


@unittest.skipIf(pyhmmpack is None or export_dfam is None, "pyhmmpack or Dfam libraries missing")
class TestExportCodec(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    @staticmethod
    def model(i):
        return MODEL.replace("NAME  ", f"NAME  x{i}")

    @classmethod
    def db_blob(cls, i, source):
        """Model i as the database holds it: gzip (before Dfam 5.1) or hmmpack."""
        text = cls.model(i).encode()
        return gzip.compress(text, mtime=0) if source == mc.GZIP else pyhmmpack.encode(text)

    def build(self, codec, source=mc.GZIP, garbage_at=None):
        chunk = os.path.join(self.tmp, "chunk.pkl")
        with open(chunk, "wb") as pf:
            for i in range(300):     # more than one batch of 256
                fam = make_family(f"DR{i:09d}", [1], None, None)
                blob = b"not a model" if i == garbage_at else self.db_blob(i, source)
                pickle.dump((fam, blob), pf)
        args = argparse.Namespace(from_embl=[], from_hmm=[], model_codec=codec, codec_threads=4)
        metadata = {k: v for k, v in zip(
            [export_dfam.META_FILE_INFO, export_dfam.META_DB_NAME, export_dfam.META_DB_VERSION,
             export_dfam.META_DB_DATE, export_dfam.META_DB_COPYRIGHT], [FILE_INFO, *DB_INFO])}
        out = os.path.join(self.tmp, f"{source}-to-{codec}")
        stats = export_dfam.build_component_from_pickles(
            args, COMPONENT_UH, 1, [chunk], out, [1], metadata, {})
        return f"{out}.uncurated.hmm.1.h5", stats

    def test_hmmpack_export_reads_back_identical(self):
        path, stats = self.build(mc.HMMPACK)
        self.assertEqual(stats["families"], 300)
        self.assertEqual(stats["codec"], mc.HMMPACK)
        self.assertEqual(stats["db_model_formats"], {mc.GZIP: 300})   # gzip -> hmmpack
        self.assertLess(stats["stored_model_bytes"], stats["hmm_compressed_bytes"])
        with FamDBLeaf(path, "r") as db:
            self.assertEqual(mc.file_codec(db.file), mc.HMMPACK)
            for i in (0, 255, 256, 299):
                self.assertEqual(db.get_family_by_accession(f"DR{i:09d}").model,
                                 MODEL.replace("NAME  ", f"NAME  x{i}"))

    def test_gzip_export_stores_database_bytes(self):
        path, stats = self.build(mc.GZIP)
        self.assertEqual(stats["stored_model_bytes"], stats["hmm_compressed_bytes"])
        self.assertEqual(stats["db_model_formats"], {mc.GZIP: 300})
        with FamDBLeaf(path, "r") as db:
            self.assertEqual(db.get_family_by_accession("DR000000007").model,
                             MODEL.replace("NAME  ", "NAME  x7"))

    def check_export(self, source, codec):
        path, stats = self.build(codec, source)
        self.assertEqual(stats["families"], 300)
        self.assertEqual(stats["db_model_formats"], {source: 300})
        with FamDBLeaf(path, "r") as db:
            self.assertEqual(mc.file_codec(db.file), codec)
        for i in (0, 255, 256, 299):
            acc = f"DR{i:09d}"
            blob = stored(path, acc)
            if source == codec:     # passed through: the database's own bytes
                self.assertEqual(blob, self.db_blob(i, source))
            self.assertEqual(mc.decompress(blob, codec), self.model(i))
            with FamDBLeaf(path, "r") as db:
                self.assertEqual(db.get_family_by_accession(acc).model, self.model(i))
        return stats

    def test_hmmpack_database_to_hmmpack_file_unchanged(self):
        stats = self.check_export(mc.HMMPACK, mc.HMMPACK)
        self.assertEqual(stats["stored_model_bytes"], stats["hmm_compressed_bytes"])

    def test_hmmpack_database_to_gzip_file(self):
        self.check_export(mc.HMMPACK, mc.GZIP)

    def test_gzip_database_to_gzip_file_unchanged(self):
        self.check_export(mc.GZIP, mc.GZIP)

    def test_garbage_blob_stops_the_export(self):
        for codec in mc.CODECS:
            with self.subTest(codec=codec):
                with self.assertRaisesRegex(ValueError, "neither gzip .* nor hmmpack"):
                    self.build(codec, garbage_at=100)


if __name__ == "__main__":
    unittest.main()
