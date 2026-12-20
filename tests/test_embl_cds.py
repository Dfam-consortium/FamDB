"""
CDS features of the EMBL export (Family.to_embl and utils/exportHMMAndEMBL.py, through
famdb_helper_classes.embl_cds_features), the same output as the Dfam API's
utils/embl.js (whose test/embl.js these cases follow).

The coding_sequence rows below are as dfam_build stores them (Dfam 5.1): each span "a..b"
of the source location (1-based inclusive, high..low on the minus strand) is kept as
exon_starts = a - 1, exon_ends = b.
"""
import json
import os
import sys
import types
import unittest

from famdb_helper_classes import Family, cds_location, embl_cds_features, exon_list_text

HERE = os.path.dirname(os.path.abspath(__file__))
UMBRELLA = os.path.dirname(os.path.dirname(HERE))
_orm = os.path.join(UMBRELLA, "Dfam-Schema", "ORMs", "python")
if _orm not in sys.path:
    sys.path.append(_orm)
for _p in (_orm, os.path.join(UMBRELLA, "Lib"), os.path.join(os.path.dirname(HERE), "utils")):
    if _p not in sys.path:
        sys.path.append(_p)
try:
    import famdb_data_loaders
except ImportError:  # the Dfam ORMs (or SQLAlchemy) are not installed
    famdb_data_loaders = None
try:
    import exportHMMAndEMBL
except (ImportError, SystemExit):  # it exits when the Dfam libraries are missing
    exportHMMAndEMBL = None


def cds(starts_text, ends_text, reverse, **extra):
    """A CDS as famdb_data_loaders stores it (exon lists as text); 'extra' overrides."""
    starts = [int(v) for v in starts_text.split(",")]
    ends = [int(v) for v in ends_text.split(",")]
    row = {
        "product": "TEST_1p", "translation": "MKL", "description": None,
        "exon_count": len(starts), "cds_start": starts[0], "cds_end": ends[-1],
        "exon_starts": starts_text, "exon_ends": ends_text, "reverse": bool(reverse),
    }
    row.update(extra)
    return row


def ft_lines(text):
    return [l for l in text.split("\n") if l.startswith("FT")]


def locations(text):
    """The locations of the CDS features (continuation lines joined)."""
    locs = []
    in_loc = False
    for l in ft_lines(text):
        if l.startswith("FT   CDS             "):
            locs.append(l[21:])
            in_loc = True
        elif in_loc and not l[21:].startswith("/"):
            locs[-1] += l[21:]
        else:
            in_loc = False
    return locs


ARNOLD2_2P = (
    "14952,13815,13681,13174,12697,12580,12375,12177,12014,11863,11550,10989,10651,"
    "10460,9292,8562,7452,6751,6458,5747,5520,5293,5127,4935,4665",
    "14611,13764,13269,12807,12663,12459,12269,12122,11953,11629,11443,10819,10564,"
    "10319,9257,7658,7010,6633,6340,5602,5375,5204,5109,4805,4619",
)
ARNOLD2_2P_LOCATION = (
    "complement(join(4619..4666,4805..4936,5109..5128,5204..5294,5375..5521,5602..5748,"
    "6340..6459,6633..6752,7010..7453,7658..8563,9257..9293,10319..10461,10564..10652,"
    "10819..10990,11443..11551,11629..11864,11953..12015,12122..12178,12269..12376,"
    "12459..12581,12663..12698,12807..13175,13269..13682,13764..13816,14611..14953))"
)


class TestCdsLocation(unittest.TestCase):
    def test_single_span_is_one_based(self):
        # ATLANTYS_LC_I (DF007630963) CDS 117..3746
        self.assertEqual(cds_location(cds("116", "3746", 0)), "117..3746")

    def test_plus_strand_spans_are_a_join(self):
        # ARNOLD2 (DF007630580)
        self.assertEqual(
            cds_location(cds("1105,1483,1685,1857,3549", "1402,1534,1736,3431,3796", 0)),
            "join(1106..1402,1484..1534,1686..1736,1858..3431,3550..3796)")

    def test_minus_strand_is_complement_low_high(self):
        # ATLANTYS_LC_I CDS 9752..8397
        self.assertEqual(cds_location(cds("9751", "8397", 1)), "complement(8397..9752)")

    def test_minus_strand_spans_are_complement_join_ascending(self):
        # ARNOLD2 CDS join(14953..14611,13816..13764,...,4666..4619)
        self.assertEqual(cds_location(cds(*ARNOLD2_2P, 1)), ARNOLD2_2P_LOCATION)

    def test_minus_strand_without_reverse_flag(self):
        # every span high..low: minus strand even if reverse is missing
        row = cds("9751", "8397", 0)
        del row["reverse"]
        self.assertEqual(cds_location(row), "complement(8397..9752)")

    def test_plus_strand_join_keeps_its_order(self):
        # L1-29_XT (DF007711933): a CDS running past the end of the consensus
        self.assertEqual(cds_location(cds("1615,369,984", "5275,564,1032", 0)),
                         "join(1616..5275,370..564,985..1032)")

    def test_without_exon_lists_cds_start_plus_one(self):
        row = cds("116", "3746", 0, exon_starts=None, exon_ends=None)
        self.assertEqual(cds_location(row), "117..3746")
        # as FamDB exports up to 5.1 stored a NULL exon list: str(None)
        row = cds("116", "3746", 0, exon_starts="None", exon_ends="None")
        self.assertEqual(cds_location(row), "117..3746")

    def test_no_coordinates(self):
        row = cds("116", "3746", 0, exon_starts=None, exon_ends=None,
                  cds_start=None, cds_end=None)
        self.assertIsNone(cds_location(row))

    def test_exon_lists_written_as_bytes_repr(self):
        # FamDB files exported up to Dfam 5.1 hold str() of the LONGBLOB bytes
        row = cds("1105,1483,1685,1857,3549", "1402,1534,1736,3431,3796", 0,
                  exon_starts="b'1105,1483,1685,1857,3549'",
                  exon_ends="b'1402,1534,1736,3431,3796'")
        self.assertEqual(cds_location(row),
                         "join(1106..1402,1484..1534,1686..1736,1858..3431,3550..3796)")
        row = cds(*ARNOLD2_2P, 1, exon_starts="b'%s'" % ARNOLD2_2P[0],
                  exon_ends="b'%s'" % ARNOLD2_2P[1])
        self.assertEqual(cds_location(row), ARNOLD2_2P_LOCATION)

    def test_exon_lists_as_bytes(self):
        row = cds("9751", "8397", 1, exon_starts=b"9751", exon_ends=b"8397")
        self.assertEqual(cds_location(row), "complement(8397..9752)")


class TestCdsFeatures(unittest.TestCase):
    def test_no_number_note_only_with_description(self):
        ft = embl_cds_features(json.dumps([
            cds("116", "3746", 0),
            cds("3681", "7314", 0, product="TEST_2p", description="Reverse transcriptase."),
        ]))
        self.assertNotIn("/number", ft)
        self.assertNotIn('/note="None"', ft)
        self.assertEqual(ft.count("/note="), 1)
        self.assertIn('FT                   /note="Reverse transcriptase."\n', ft)
        self.assertIn('FT                   /product="TEST_2p"\n', ft)

    def test_cds_without_coordinates_left_out(self):
        ft = embl_cds_features([
            cds("116", "3746", 0, exon_starts=None, exon_ends=None,
                cds_start=None, cds_end=None),
            cds("9751", "8397", 1, product="TEST_2p"),
        ])
        self.assertEqual(locations(ft), ["complement(8397..9752)"])
        self.assertNotIn("TEST_1p", ft)

    def test_wrapping_within_80_columns_and_quotes_doubled(self):
        translation = "M" + "ACDEFGHIKLMNPQRSTVWY" * 20
        note = ('A long note about this protein, with "quotes", that has to go on '
                "more than one line of the feature table because it is long.")
        starts = [1000 + i * 100 for i in range(30)]
        ends = [1050 + i * 100 for i in range(30)]
        ft = embl_cds_features([cds(",".join(map(str, starts)), ",".join(map(str, ends)), 0,
                                    translation=translation, description=note)])
        lines = ft_lines(ft)
        for l in lines:
            self.assertLessEqual(len(l), 80, l)
        for l in lines[1:]:
            self.assertTrue(l.startswith("FT                   "), l)

        # the location is broken after commas and comes back whole
        loc = "join(" + ",".join("%d..%d" % (s + 1, e) for s, e in zip(starts, ends)) + ")"
        self.assertEqual(locations(ft), [loc])
        loc_lines = [l for l in lines if not l[21:].startswith("/") and any(c.isdigit() for c in l)]
        self.assertGreater(len(loc_lines), 1)
        for l in loc_lines:
            self.assertIn(l[-1], ",)", l)

        # the qualifiers come back whole
        body = [l[21:] for l in lines]

        def qual(name):
            i = next(i for i, l in enumerate(body) if l.startswith("/%s=" % name))
            value = body[i]
            for l in body[i + 1:]:
                if l.startswith("/"):
                    break
                value += ("" if name == "translation" else " ") + l
            return value

        self.assertEqual(qual("translation"), '/translation="%s"' % translation)
        self.assertEqual(qual("note"), '/note="%s"' % note.replace('"', '""'))

    def test_to_embl_writes_the_features(self):
        fam = Family()
        fam.name = "TEST"
        fam.accession = "DF000000000"
        fam.version = 1
        fam.clades = []
        fam.consensus = "acgt" * 4000
        fam.length = len(fam.consensus)
        fam.repeat_type = "LINE"
        fam.repeat_subtype = "L1"
        fam.coding_sequences = json.dumps([
            cds("1105,1483,1685,1857,3549", "1402,1534,1736,3431,3796", 0,
                exon_starts="b'1105,1483,1685,1857,3549'",
                exon_ends="b'1402,1534,1736,3431,3796'"),
            cds(*ARNOLD2_2P, 1, product="TEST_2p"),
        ])
        embl = fam.to_embl(None, include_seq=False)
        self.assertEqual(locations(embl), [
            "join(1106..1402,1484..1534,1686..1736,1858..3431,3550..3796)",
            ARNOLD2_2P_LOCATION,
        ])
        self.assertIn(
            "FH   Key             Location/Qualifiers\nFH\n"
            "FT   CDS             join(1106..1402,1484..1534,1686..1736,1858..3431,\n"
            "FT                   3550..3796)\n"
            'FT                   /product="TEST_1p"\n'
            'FT                   /translation="MKL"\n'
            "FT   CDS             complement(join(4619..4666,4805..4936,5109..5128,\n",
            embl)
        for l in embl.split("\n"):
            if l.startswith("FT"):
                self.assertLessEqual(len(l), 80, l)


class TestLineage(unittest.TestCase):
    """OS/OC as the API writes them: no "root" above the other taxa, and no NCBI
    disambiguators ("Craniata <chordates>").  Before, a string was compared with a
    list, so "root" was always kept, and the disambiguators went out as written."""

    class FakeDB:
        def get_lineage_path(self, tax_id, partition=True, complete=False):
            return {7: ["root", "cellular organisms", "Craniata <chordates>", "Homo sapiens"],
                    1: ["root"]}[tax_id]

        def get_sanitized_name(self, tax_id):
            return "name"

    def embl(self, clades):
        fam = Family()
        fam.name, fam.accession, fam.version = "TEST", "DF000000000", 1
        fam.clades, fam.consensus, fam.length = clades, "acgt", 4
        fam.repeat_type, fam.repeat_subtype = "LINE", "L1"
        return fam.to_embl(self.FakeDB(), include_seq=False)

    def test_root_and_disambiguators_dropped(self):
        out = self.embl([7])
        self.assertIn("OS   Homo sapiens\nOC   cellular organisms; Craniata.\n", out)

    def test_family_at_the_root(self):
        self.assertIn("OS   root\nOC   .\n", self.embl([1]))


@unittest.skipIf(exportHMMAndEMBL is None, "needs the Dfam libraries (Dfam-Schema ORMs, Lib)")
class TestExportHMMAndEMBL(unittest.TestCase):
    """utils/exportHMMAndEMBL.py writes the same CDS features."""

    def test_to_embl(self):
        fam = Family()
        fam.name = "TEST"
        fam.accession = "DF000000000"
        fam.version = 1
        fam.clades = []
        fam.consensus = "acgt" * 4000
        fam.length = len(fam.consensus)
        fam.repeat_type = "LINE"
        fam.repeat_subtype = "L1"
        fam.coding_sequences = json.dumps([
            cds("9751", "8397", 1, exon_starts="b'9751'", exon_ends="b'8397'",
                description='A "quoted" note.'),
        ])
        embl = exportHMMAndEMBL.to_embl(fam, {}, include_seq=False)
        self.assertIn(
            "FT   CDS             complement(8397..9752)\n"
            'FT                   /product="TEST_1p"\n'
            'FT                   /note="A ""quoted"" note."\n'
            'FT                   /translation="MKL"\n', embl)
        self.assertNotIn("/number", embl)


class TestExonListText(unittest.TestCase):
    def test_forms(self):
        self.assertEqual(exon_list_text(b"1105,1483"), "1105,1483")
        self.assertEqual(exon_list_text("b'1105,1483'"), "1105,1483")
        self.assertEqual(exon_list_text("1105,1483"), "1105,1483")
        self.assertIsNone(exon_list_text(None))
        self.assertIsNone(exon_list_text("None"))
        self.assertIsNone(exon_list_text(b""))


@unittest.skipIf(famdb_data_loaders is None, "needs the Dfam ORMs (Dfam-Schema/ORMs/python)")
class TestCdsRecord(unittest.TestCase):
    """famdb_data_loaders stores a coding_sequence row's exon lists as text."""

    def row(self, **over):
        values = dict(
            product="ARNOLD2_1p", translation="MKL", cds_start=1105, cds_end=3796,
            exon_count=5, exon_starts=b"1105,1483,1685,1857,3549",
            exon_ends=b"1402,1534,1736,3431,3796", external_reference=None, reverse=0,
            stop_codons=None, frameshifts=None, gaps=None, percent_identity=None,
            left_unaligned=None, right_unaligned=None, description=None, protein_type=None)
        values.update(over)
        return types.SimpleNamespace(**values)

    def test_exon_lists_decoded(self):
        rec = famdb_data_loaders.cds_record(self.row())
        self.assertEqual(rec["exon_starts"], "1105,1483,1685,1857,3549")
        self.assertEqual(rec["exon_ends"], "1402,1534,1736,3431,3796")
        self.assertIs(rec["reverse"], False)
        # and it survives the JSON the Family field holds
        self.assertEqual(
            cds_location(json.loads(json.dumps(rec))),
            "join(1106..1402,1484..1534,1686..1736,1858..3431,3550..3796)")

    def test_null_exon_lists(self):
        rec = famdb_data_loaders.cds_record(self.row(exon_starts=None, exon_ends=None, reverse=1))
        self.assertIsNone(rec["exon_starts"])
        self.assertIsNone(rec["exon_ends"])
        self.assertIs(rec["reverse"], True)


if __name__ == "__main__":
    unittest.main()
