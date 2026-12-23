"""
Partitions identified by content and shared between releases: docs/partition-identity-design.md
(content ids, the root's partition list, shared text, hidden families, append on a shared file).
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest import mock

import h5py

import famdb_partitions as fp
from famdb_classes import FamDB, FamDBLeaf, FamDBRoot
from famdb_model_codec import compress
from famdb_globals import COMPONENT_CC, COMPONENT_CH, COMPONENT_UC, FAMDB_VERSION
from .doubles import init_db_file, make_family

FAMDB = os.path.join(os.path.dirname(__file__), "..", "famdb.py")

LINE = "DFC:0000114"
SHARED = {
    "classes": {LINE: ["root;Interspersed_Repeat;LINE", "LINE", "L1"]},
    "contributors": {"735": "A. Author", "12": "B. Author"},
    "citations": {"10.1/x": {"title": "T", "authors": "A, B", "journal": "J"}},
}


class Tmp(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp(prefix="famdb-ids-")
        self.addCleanup(shutil.rmtree, self.tmp)


class TestContentId(Tmp):
    def build(self, families, name="a", component=COMPONENT_CC, taxon=1):
        path = os.path.join(self.tmp, f"{name}.h5")
        with FamDBLeaf(path, "w", component_type=component) as leaf:
            leaf.set_partition(f"{component}.0", taxon)
            for fam in families:
                leaf.add_family(fam)
            leaf.finalize()
        with FamDBLeaf(path, "r") as leaf:
            self.assertEqual(leaf.recompute_content_id(), leaf.content_id())
            return leaf.content_id()

    @staticmethod
    def families():
        fams = [make_family(f"DF00000000{i}", [1, 5], "ACGT" * i, f"<model{i}>") for i in range(1, 4)]
        fams[0].refineable = True
        fams[0].general_cutoff = 12.5
        fams[1].description = "café"
        return fams

    def test_same_data_same_id_in_any_order_at_any_time(self):
        first = self.build(self.families())
        self.assertEqual(self.build(reversed(self.families()), "b"), first)
        swapped = self.families()
        swapped[0].clades = [5, 1]
        self.assertEqual(self.build(swapped, "c"), first)
        self.assertRegex(first, "^[0-9a-f]{64}$")

    def test_any_change_gives_another_id(self):
        first = self.build(self.families())
        ids = {first}
        for n, (field, value) in enumerate((("description", "x"), ("refineable", None),
                                            ("title", "t"), ("clades", [1]),
                                            ("consensus", "ACGA"), ("version", 2))):
            fams = self.families()
            setattr(fams[0], field, value)
            ids.add(self.build(fams, f"v{n}"))
        self.assertEqual(len(ids), 7)
        self.assertNotIn(self.build(self.families()[:2], "fewer"), ids)
        self.assertNotIn(self.build(self.families(), "taxon", taxon=2), ids)

    def test_a_compressed_model_carries_no_time(self):
        with mock.patch("time.time", return_value=1.0):
            first = compress("<model>", "gzip")
        with mock.patch("time.time", return_value=1e9):
            self.assertEqual(compress("<model>", "gzip"), first)

    def test_models_count_only_in_hmm_files(self):
        changed = self.families()
        changed[0].model = "<other>"
        self.assertEqual(self.build(changed, "cc"), self.build(self.families()))
        self.assertNotEqual(self.build(changed, "ch", COMPONENT_CH),
                            self.build(self.families(), "ch2", COMPONENT_CH))

    def test_renaming_a_class_or_an_author_does_not_change_the_partition(self):
        def fams(path, author):
            result = self.families()
            result[0].classification_id, result[0].classification = LINE, path
            result[0].repeat_type, result[0].repeat_subtype = "LINE", "L1"
            result[0].author_ids, result[0].author = "735;12", author
            return result
        self.assertEqual(self.build(fams("root;Old;LINE", "A"), "old"),
                         self.build(fams("root;New;LINE", "A. Author"), "new"))
        with h5py.File(os.path.join(self.tmp, "old.h5")) as handle:
            attrs = handle["Families/DF/00/00/00/DF000000001"].attrs
            self.assertEqual(attrs["classification_id"], LINE)
            for text in ("classification", "repeat_type", "repeat_subtype", "author"):
                self.assertNotIn(text, attrs)


class WithDatabase(Tmp):
    def setUp(self):
        super().setUp()
        self.files = init_db_file(os.path.join(self.tmp, "unittest"))
        self.root = self.files["0"]
        self.edit_root(lambda root: None)

    def edit_root(self, change):
        with FamDBRoot(self.root, "r+") as root:
            change(root)
        db = FamDB(self.tmp, "r+", writable=())
        db.build_pruned_tree()
        db.close()

    def run_famdb(self, *args):
        return subprocess.run([sys.executable, FAMDB, "-i", self.tmp, *args],
                              capture_output=True, text=True, check=False)


class TestOpening(WithDatabase):
    def test_file_names_and_records(self):
        with FamDBRoot(self.root, "r") as root:
            for key, record in root.partitions.items():
                self.assertIn("-" + record["content_id"][:8] + ".h5", record["filename"])
                self.assertEqual(record["md5"], fp.md5_file(self.files[key]))
                self.assertEqual(record["first_release"], "V1")

    def test_another_partition_under_a_listed_name_is_refused(self):
        shutil.copy(self.files["ch.2"], self.files["ch.1"])
        result = self.run_famdb("info")
        self.assertIn("not the partitions that unittest.0.h5", result.stderr)
        self.assertEqual(result.returncode, 1)

    def test_an_unlisted_file_is_ignored_with_a_warning(self):
        other = os.path.join(self.tmp, "uncurated.hmm.5-01234567.h5")
        shutil.copy(self.files["ch.1"], other)
        result = self.run_famdb("info")
        self.assertIn("Ignoring files that are not part of Dfam V1: uncurated.hmm.5-01234567.h5",
                      result.stderr)
        self.assertEqual(result.returncode, 0)

    def test_a_version_3_file_is_refused(self):
        with h5py.File(self.root, "r+") as handle:
            handle.attrs["famdb_version"] = "3.0.0"
        result = self.run_famdb("info")
        self.assertIn("cannot be read by this version of famdb.py", result.stderr)
        self.assertEqual(result.returncode, 1)
        self.assertEqual(FAMDB_VERSION.split(".")[0], "4")

    def test_building_the_tree_does_not_touch_the_partitions(self):
        with FamDBRoot(self.root, "r") as root:
            records = root.partitions
        for key, record in records.items():     # setUp has built the tree since
            self.assertEqual(fp.md5_file(self.files[key]), record["md5"])

    def test_verify(self):
        result = self.run_famdb("check", "--verify")
        self.assertEqual(result.stdout.count("  OK"), 4)
        self.assertEqual(result.returncode, 0)
        with open(self.files["uc.1"], "ab") as handle:
            handle.write(b"x")
        result = self.run_famdb("check", "--verify")
        self.assertIn(os.path.basename(self.files["uc.1"]) + "  DAMAGED", result.stdout)
        self.assertEqual(result.returncode, 3)
        self.assertEqual(self.run_famdb("check").returncode, 2)


class TestSharedText(WithDatabase):
    """Every record is complete with the root and any one component."""

    def setUp(self):
        super().setUp()
        families = []
        for acc, clade in (("DF000000001", 1), ("DR000000009", 7)):
            fam = make_family(acc, [clade], "ACGT", "<model>")
            fam.name = None
            fam.classification_id, fam.author_ids = LINE, "735;12"
            fam.citation_ids = json.dumps([["10.1/x", 1]])
            families.append(fam)
        self.families = families
        for path in self.files.values():
            os.remove(path)
        self.files = init_db_file(os.path.join(self.tmp, "unittest"))
        self.root = self.files["0"]
        leaves = []
        for key, fam in (("cc.0", families[0]), ("ch.1", families[0]),
                         ("uc.1", families[1]), ("uh.0", families[1])):
            leaves.append(os.path.join(self.tmp, key + ".building.h5"))
            with FamDBLeaf(leaves[-1], "w", component_type=key[:2]) as leaf:
                leaf.set_partition(key, 1)
                leaf.add_family(fam)
                leaf.finalize()
        for path in list(self.files.values())[1:]:
            os.remove(path)
        records = fp.install_partitions(leaves, self.tmp, {1: "Root Node"}, "V2")

        def change(root):
            root.write_partitions(records)
            root.write_shared_text(SHARED)
        self.edit_root(change)

    def test_any_component_alone_gives_complete_records(self):
        for component in ("cc", "ch", "uc", "uh"):
            others = [c for c in ("cc", "ch", "uc", "uh") if c != component]
            db = FamDB(self.tmp, "r", exclude=others)
            fam = db.get_family_by_accession(self.families[component[0] == "u"].accession)
            self.assertEqual(fam.classification, "root;Interspersed_Repeat;LINE", component)
            self.assertEqual((fam.repeat_type, fam.repeat_subtype), ("LINE", "L1"))
            self.assertEqual(fam.author, "A. Author; B. Author")
            self.assertEqual(json.loads(fam.citations), [
                {"title": "T", "authors": "A, B", "journal": "J", "order_added": 1}])
            db.close()

    def test_filtering_by_repeat_type(self):
        db = FamDB(self.tmp, "r")
        self.assertEqual(list(db.get_accessions_filtered(repeat_type="LINE/L1")),
                         ["DF000000001", "DR000000009"])
        self.assertEqual(list(db.get_accessions_filtered(repeat_type="SINE")), [])
        db.close()

    def test_an_id_the_root_does_not_have_is_an_error(self):
        self.edit_root(lambda root: root.write_shared_text({**SHARED, "contributors": {}}))
        result = self.run_famdb("family", "--format", "summary", "DF000000001")
        self.assertIn("does not describe contributor 735", result.stderr)
        self.assertEqual(result.returncode, 1)


class TestHiddenFamilies(WithDatabase):
    ACC = "DR000000001"      # in uc.1, at taxon 7

    def setUp(self):
        super().setUp()

        def change(root):
            root.write_hidden_families({"uc.1": [self.ACC]})
            del root.file["Lookup/ByTaxon/7"]
        self.edit_root(change)

    def test_it_cannot_be_found_and_is_not_counted(self):
        db = FamDB(self.tmp, "r")
        self.assertIsNone(db.get_family_by_accession(self.ACC))
        self.assertIsNone(db.get_family_by_accession(self.ACC, component=COMPONENT_UC))
        self.assertIsNone(db.get_family_by_name("Test family " + self.ACC))
        self.assertNotIn(self.ACC, list(db.get_accessions_filtered()))
        self.assertNotIn(self.ACC, list(db.get_accessions_filtered(tax_id=7, ancestors=True)))
        self.assertNotIn(self.ACC, [f.accession for f in db.fasta_all("/DR")])
        self.assertEqual(db.get_counts()["consensus"], 4)     # 5 without hiding
        self.assertIsNotNone(db.get_family_by_name("Test family DR_Repeat1"))
        db.close()
        result = self.run_famdb("family", "--format", "summary", self.ACC)
        self.assertIn("No family with accession or name", result.stderr)
        self.assertEqual(result.returncode, 3)


class TestAppend(WithDatabase):
    EMBL = ("ID   NEW1; SV 1; linear; DNA; STD; UNC; 4 BP.\nNM   NEW1\nXX\nCC        Species: Order\n"
            "XX\nSQ   Sequence 4 BP;\n     acgt                                                 4\n//\n")

    def setUp(self):
        super().setUp()
        self.embl = os.path.join(self.tmp, "new.embl")
        with open(self.embl, "w") as handle:
            handle.write(self.EMBL)
        # another release that shares the files: one by a hard link, one by a symbolic link
        self.other = tempfile.mkdtemp(prefix="famdb-other-")
        self.addCleanup(shutil.rmtree, self.other)
        self.original = os.path.join(self.other, os.path.basename(self.files["cc.0"]))
        # doubles have no sanitized names, which append looks species up by
        with FamDBRoot(self.root, "r+") as root:
            names = {t: n + [["sanitized scientific name", n[0][1]]] for t, n in root.names_dump.items()}
            del root.file["NamesCache"]
            root.file.create_dataset("NamesCache", data=json.dumps(names).encode())

    def append(self):
        exclude = os.path.join(self.other, "names.txt")
        open(exclude, "w").close()
        result = self.run_famdb("append", self.embl, exclude)
        self.assertEqual(result.returncode, 0, result.stderr)

    def check(self, before):
        self.assertEqual(fp.md5_file(self.original), before)
        self.assertNotEqual(fp.md5_file(self.files["cc.0"]), before)
        self.assertFalse(os.path.islink(self.files["cc.0"]))
        result = self.run_famdb("family", "--format", "fasta_name", "NEW1")
        self.assertIn(">NEW1", result.stdout)
        self.assertIn("(modified locally)", self.run_famdb("info").stdout)
        verify = self.run_famdb("check", "--verify")
        self.assertIn("modified locally", verify.stdout)
        self.assertEqual(verify.stdout.count("  OK"), 3)     # the others are as released
        self.assertEqual(verify.returncode, 0)

    def test_a_hard_linked_partition_is_copied_first(self):
        os.link(self.files["cc.0"], self.original)
        before = fp.md5_file(self.original)
        self.append()
        self.check(before)

    def test_a_symbolic_link_is_replaced_by_a_copy(self):
        shutil.move(self.files["cc.0"], self.original)
        os.symlink(self.original, self.files["cc.0"])
        before = fp.md5_file(self.original)
        self.append()
        self.check(before)

    def test_edit_description_writes_only_the_root(self):
        before = {k: fp.md5_file(f) for k, f in self.files.items() if k != "0"}
        self.assertEqual(self.run_famdb("edit_description", "My Dfam").returncode, 0)
        self.assertIn("My Dfam", self.run_famdb("info").stdout)
        self.assertEqual({k: fp.md5_file(f) for k, f in self.files.items() if k != "0"}, before)


if __name__ == "__main__":
    unittest.main()
