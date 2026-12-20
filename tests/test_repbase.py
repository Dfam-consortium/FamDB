"""
The Repbase EMBL layout (famdb_repbase.py; `famdb.py families -f repbase`;
utils/export_repbase.py).  The record layout is that of the RepBase*.embl releases;
the format decisions are in famdb_repbase.py.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

import famdb_repbase as rb
from famdb_classes import FamDB
from famdb_helper_classes import Family
from .doubles import init_db_file

FAMDB = os.path.join(os.path.dirname(__file__), "..", "famdb.py")
EXPORT = os.path.join(os.path.dirname(__file__), "..", "utils", "export_repbase.py")

# A small taxonomy (NCBI ids): root > Eukaryota > Metazoa > Mammalia > Primates > Homo sapiens,
# Mammalia > Rodentia, Eukaryota > Viridiplantae
PARENT = {2759: 1, 33208: 2759, 40674: 33208, 9443: 40674, 9606: 9443, 9989: 40674, 33090: 2759}
NAMES = {1: "root", 2759: "Eukaryota", 33208: "Metazoa", 40674: "Mammalia", 9443: "Primates",
         9606: "Homo sapiens", 9989: "Rodentia", 33090: "Viridiplantae"}


class StubFamDB:
    """The two taxonomy calls famdb_repbase makes."""

    def get_lineage(self, tax_id, ancestors=True, complete=True):
        if tax_id not in NAMES:
            raise KeyError(tax_id)
        tree = [tax_id]
        while tax_id in PARENT:
            tax_id = PARENT[tax_id]
            tree = [tax_id, tree]
        return tree

    def get_lineage_path(self, tax_id, partition=False, complete=True):
        return [NAMES[t] for t in rb._flatten(self.get_lineage(tax_id))]


def family(**fields):
    fam = Family()
    fam.accession = "DF000000002"
    fam.version = 4
    fam.name = "AluY"
    fam.title = "AluY subfamily"
    fam.consensus = "ACGT" * 20 + "NN"
    fam.clades = [9443]
    fam.classification = "root;Interspersed_Repeat;Transposable_Element;SINE;Alu"
    fam.date_created = "2012-08-06 22:24:34"
    fam.date_modified = "2015-09-09 16:07:40"
    fam.author = "Smit A, Hubley R"
    fam.description = "First paragraph.\n\nSecond paragraph."
    fam.aliases = "Repbase: AluY"
    fam.citations = json.dumps([{"order_added": 1, "authors": "Jurka J, Smith T",
                                 "title": "A fundamental division in the Alu family.",
                                 "journal": "Proc Natl Acad Sci U S A 1988;85:4775-8"}])
    for k, v in fields.items():
        setattr(fam, k, v)
    return fam


class TestRecord(unittest.TestCase):
    def record(self, **fields):
        return rb.to_repbase(family(**fields), StubFamDB(), "PRI").splitlines()

    def test_id_line_is_repbase_style(self):
        lines = self.record()
        self.assertEqual(lines[0], "ID   AluY        dfam;    DNA;    PRI; 82 BP.")
        # a name of 12 or more characters is followed by one space, as in Repbase
        self.assertTrue(self.record(name="ATCOPIA13LTR")[0].startswith("ID   ATCOPIA13LTR dfam;"))

    def test_a_family_without_a_name_is_named_by_its_accession(self):
        lines = self.record(name=None)
        self.assertTrue(lines[0].startswith("ID   DF000000002 dfam;"))
        self.assertIn('RT   "DF000000002.";', lines)

    def test_accession_dates_and_keywords(self):
        lines = self.record()
        self.assertIn("AC   DF000000002.4;", lines)
        self.assertIn("DT   06-AUG-2012 (Created)", lines)
        self.assertIn("DT   09-SEP-2015 (Last updated, Version 4)", lines)
        self.assertIn("KW   Alu; SINE; Transposable Element; Interspersed Repeat; AluY.", lines)

    def test_organism_lineage_without_root(self):
        lines = self.record()
        self.assertIn("OS   Primates", lines)
        self.assertIn("OC   Eukaryota; Metazoa; Mammalia.", lines)

    def test_references_end_with_the_direct_submission(self):
        lines = self.record()
        self.assertIn("RN   [1]", lines)
        self.assertIn('RT   "A fundamental division in the Alu family.";', lines)
        self.assertIn("RL   Proc Natl Acad Sci U S A 1988;85:4775-8.", lines)
        i = lines.index("RN   [2]")
        self.assertEqual(lines[i + 1:i + 5], ["RP   1-82", "RA   Smit A, Hubley R;", 'RT   "AluY.";',
                                              "RL   Direct Submission to Dfam (06-AUG-2012)."])
        self.assertIn("DR   [2] (Consensus)", lines)
        self.assertIn("DR   Repbase; AluY.", lines)

    def test_comment_paragraphs(self):
        lines = self.record()
        i = lines.index("CC   First paragraph.")
        self.assertEqual(lines[i + 1:i + 3], ["CC", "CC   Second paragraph."])

    def test_sequence_block(self):
        lines = self.record()
        self.assertIn("SQ   Sequence 82 BP; 20 A; 20 C; 20 G; 20 T; 2 other;", lines)
        seq = [l for l in lines if l.startswith("     ")]
        self.assertEqual(seq[0], "     acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt acgtacgtac gtacgtacgt        60")
        self.assertEqual(len(seq[0]), 80)
        self.assertEqual(seq[1], "     acgtacgtac gtacgtacgt nn".ljust(70) + "        82")
        self.assertEqual(len(seq[1]), 80)
        self.assertEqual(lines[-1], "//")

    def test_no_consensus_no_record(self):
        self.assertIsNone(rb.to_repbase(family(consensus=None), StubFamDB(), "PRI"))

    def test_lines_fit_in_80_columns(self):
        long = family(description="word " * 200, title="title " * 40)
        for line in rb.to_repbase(long, StubFamDB(), "PRI").splitlines():
            self.assertLessEqual(len(line), 80, line)


class TestCodingSequences(unittest.TestCase):
    """CDS features in Repbase's own layout (as in RepBase31.11.embl): FH header, keys at
    column 6, locations and qualifiers at column 20, lines of at most 70 characters,
    minus-strand spans written descending, never complement()."""

    PLUS = {"product": "L1-26_XT_2p", "description": "APE and RT domains.",
            "translation": "MSTVKIISWNVRGLNDKIKRALVFNYLKSYNPHILLLQETHLTGXKVLALRRPWVTYTHHT",
            "exon_starts": "1795", "exon_ends": "5533", "reverse": 0}
    MINUS = {"product": "ARNOLD2_2p", "translation": "RAEPF",
             "exon_starts": "14951,13814,13680,13173,12696,12579,12374,12176",
             "exon_ends": "14610,13763,13268,12806,12662,12458,12268,12121", "reverse": 1}

    def record(self, cds):
        return rb.to_repbase(family(coding_sequences=json.dumps(cds) if cds is not None else None),
                             StubFamDB(), "PRI").splitlines()

    def test_plus_strand_cds_as_in_repbase(self):
        lines = self.record([{**self.PLUS, "exon_starts": "1795", "exon_ends": "5533"}])
        i = lines.index("FH   Key           Location/Qualifiers")
        self.assertEqual(lines[i - 1], "XX")
        self.assertEqual(lines[i + 1:i + 6], [
            "FT   CDS           1796..5533",
            'FT                 /product="L1-26_XT_2p"',
            'FT                 /note="APE and RT domains."',
            'FT                 /translation="MSTVKIISWNVRGLNDKIKRALVFNYLKSYNPHILLL',
            'FT                 QETHLTGXKVLALRRPWVTYTHHT"'])
        self.assertEqual(lines[i + 6], "XX")
        self.assertTrue(lines[i + 7].startswith("SQ   "))

    def test_minus_strand_join_descending_and_wrapped(self):
        lines = self.record([self.MINUS])
        i = lines.index("FH   Key           Location/Qualifiers")
        self.assertEqual(lines[i + 1:i + 5], [
            "FT   CDS           join(14952..14610,13815..13763,13681..13268,",
            # 71 columns with the comma, as in Repbase
            "FT                 13174..12806,12697..12662,12580..12458,12375..12268,",
            "FT                 12177..12121)",
            'FT                 /product="ARNOLD2_2p"'])
        self.assertNotIn("complement", "\n".join(lines))

    def test_old_famdb_exon_lists_are_read(self):
        # FamDB files up to 5.1 hold str(bytes): "b'1795'"
        lines = self.record([{**self.PLUS, "exon_starts": "b'1795'", "exon_ends": "b'5533'"}])
        self.assertIn("FT   CDS           1796..5533", lines)

    def test_no_coding_sequences_no_feature_table(self):
        for cds in (None, [], [{"product": "x", "exon_starts": None, "exon_ends": None}]):
            lines = self.record(cds)
            self.assertFalse(any(l.startswith(("FH", "FT")) for l in lines), cds)

    def test_feature_lines_fit_in_70_columns(self):
        # 71 for a location line ending in a comma
        long = {**self.PLUS, "exon_starts": "1795", "exon_ends": "5533",
                "description": "retropepsin, reverse transcriptase, ribonuclease H, and integrase. " * 3,
                "translation": "M" * 500}
        for line in self.record([long]):
            if line.startswith(("FH", "FT")):
                self.assertLessEqual(len(line), 71 if line.endswith(",") else 70, line)


class TestDivisions(unittest.TestCase):
    def setUp(self):
        self.div = rb.RepbaseDivisions(StubFamDB())

    def test_a_species_goes_in_its_own_division(self):
        self.assertEqual(self.div.files(9606), ["humrep"])
        self.assertEqual(self.div.files(9989), ["rodrep"])

    def test_a_clade_above_divisions_is_copied_into_each_beneath_it(self):
        self.assertEqual(self.div.files(40674), ["humrep", "prirep", "rodrep", "mamrep"])
        self.assertEqual(self.div.files(9443), ["humrep", "prirep"])

    def test_protists_and_other_animals_go_in_invrep(self):
        self.assertEqual(self.div.files(33208)[-1], "invrep")

    def test_a_family_with_several_clades_gets_each_clades_divisions_once(self):
        fam = family(clades=[9606, 9989, 9443])
        self.assertEqual(self.div.files_for_family(fam), ["humrep", "prirep", "rodrep"])


class TestCommandLine(unittest.TestCase):
    """The test database's tax id 2 ("Order") is NCBI's Bacteria, so its records are BCT."""

    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="famdb-repbase-")
        init_db_file(os.path.join(cls.dir, "unittest"))
        db = FamDB(cls.dir, "r+")
        db.build_pruned_tree()
        db.close()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir)

    def test_families_format(self):
        result = subprocess.run([sys.executable, FAMDB, "-i", self.dir, "families", "-f", "repbase",
                                 "--curated", "-ad", "4"], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(result.stdout.startswith("ID   "))   # no copyright header
        self.assertIn("ID   Test family TEST0001 dfam;    DNA;    BCT; 4 BP.", result.stdout)
        self.assertEqual(result.stdout.count("\n//\n"), result.stdout.count("ID   "))

    def test_export_writes_the_version_file_and_a_summary(self):
        # the test families are not DF accessions, so no division file is written
        out = os.path.join(self.dir, "out")
        result = subprocess.run([sys.executable, EXPORT, "-i", self.dir, "-o", out],
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("0 families written as 0 records", result.stderr)
        self.assertEqual(open(os.path.join(out, "version")).read(), "Version Test Dfam V1\n")
        # it will not write into an existing directory
        again = subprocess.run([sys.executable, EXPORT, "-i", self.dir, "-o", out],
                               capture_output=True, text=True)
        self.assertNotEqual(again.returncode, 0)
