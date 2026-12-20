"""
Curated families in the Repbase EMBL format: the layout of the RepBase*.embl releases
(one *.ref file per taxonomic division), for users of Repbase-format libraries.

Decisions (Dfam 5.1, 2026-12-17):
  - AC holds the Dfam accession (with version); the ID line names the family (or its
    accession, if it has no name) and says "dfam;" where Repbase said "repbase;".
  - DT lines carry Dfam's own created and modified dates.
  - KW lists the Dfam classification, most specific term first, then the family name.
  - A family goes in the division file of its clade and, when its clade is above
    division level, in every division file beneath that clade (as Repbase copied its
    Mammalia families into humrep, mamrep and rodrep).

The division rules reproduce Repbase 31.11's own filing for 99.0% of its records,
judged from each record's OS taxon.
"""
import datetime
import json
import textwrap

from famdb_helper_classes import repbase_cds_features

# (file, division code, NCBI tax id, name).  A clade's own division is that of its
# nearest listed ancestor (itself included).
DIVISIONS = [
    ("humrep", "HUM", 9606, "Homo sapiens"),
    ("prirep", "PRI", 9443, "Primates"),
    ("rodrep", "ROD", 9989, "Rodentia"),
    ("mamrep", "MAM", 40674, "Mammalia"),
    ("zebrep", "ZEB", 7955, "Danio rerio"),
    ("fugrep", "FUG", 31032, "Takifugu"),
    ("vrtrep", "VRT", 7742, "Vertebrata"),
    ("cinrep", "CIN", 7719, "Ciona intestinalis"),
    ("spurep", "SPU", 7625, "Echinoidea"),
    ("drorep", "DRO", 7227, "Drosophila melanogaster"),
    ("angrep", "ANG", 7164, "Anopheles"),
    ("celrep", "CEL", 6239, "Caenorhabditis elegans"),
    ("cbrrep", "CBR", 6238, "Caenorhabditis briggsae"),
    ("nemrep", "NEM", 45351, "Nematostella vectensis"),
    # other animals, and the protists Repbase filed with them
    ("invrep", "INV", 2759, "Eukaryota"),
    ("athrep", "ATH", 3702, "Arabidopsis thaliana"),
    ("oryrep", "ORY", 4527, "Oryza"),
    ("grasrep", "GRAS", 4479, "Poaceae"),
    ("mcotrep", "MCOT", 4447, "Liliopsida"),
    ("edcotrep", "EDCOT", 71240, "eudicotyledons"),
    ("chlrep", "CHL", 3055, "Chlamydomonas reinhardtii"),
    ("diarep", "DIA", 35128, "Thalassiosira pseudonana"),
    ("fngrep", "FNG", 4751, "Fungi"),
    # other plants, and the algae and oomycetes Repbase filed with them
    ("plnrep", "PLN", 33090, "Viridiplantae"),
    ("plnrep", "PLN", 2763, "Rhodophyta"),
    ("plnrep", "PLN", 33634, "Stramenopiles"),
    ("plnrep", "PLN", 2608109, "Haptista"),
    ("vrlrep", "VRL", 10239, "Viruses"),
    ("bctrep", "BCT", 2, "Bacteria"),
]
FILE_ORDER = list(dict.fromkeys(d[0] for d in DIVISIONS))
CODES = {d[0]: d[1] for d in DIVISIONS}

MONTHS = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN", "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]


def _flatten(tree):
    """IDs in a get_lineage() tree ([1, [2, [3]]]) in order."""
    out = []
    while tree:
        out.append(int(tree[0]))
        tree = next((t for t in tree[1:] if isinstance(t, list)), None)
    return out


class RepbaseDivisions:
    """Which Repbase division files a clade's families belong in."""

    def __init__(self, famdb):
        self.famdb = famdb
        self.rule = {}        # tax id -> file
        self.ancestors = {}   # rule tax id -> its ancestors (itself included)
        for file, _code, tax_id, _name in DIVISIONS:
            try:
                lineage = self.lineage(tax_id)
            except KeyError:  # not in this FamDB's taxonomy: nothing can be filed under it
                continue
            self.rule[tax_id] = file
            self.ancestors[tax_id] = set(lineage)
        self._cache = {}

    def lineage(self, tax_id):
        return _flatten(self.famdb.get_lineage(int(tax_id), ancestors=True, complete=True))

    def files(self, tax_id):
        """Division files for a clade: its own, and every division beneath it, in file order."""
        tax_id = int(tax_id)
        if tax_id not in self._cache:
            files = set()
            for t in reversed(self.lineage(tax_id)):   # nearest ancestor first
                if t in self.rule:
                    files.add(self.rule[t])
                    break
            for t, ancestors in self.ancestors.items():
                if tax_id in ancestors and t != tax_id:
                    files.add(self.rule[t])
            self._cache[tax_id] = [f for f in FILE_ORDER if f in files]
        return self._cache[tax_id]

    def files_for_family(self, family):
        files = set()
        for clade in family.clades or []:
            files.update(self.files(clade))
        return [f for f in FILE_ORDER if f in files]


def embl_date(value):
    """'2012-08-09 19:22:17' (or a datetime) -> '09-AUG-2012'."""
    if value is None:
        return None
    if not isinstance(value, (datetime.date, datetime.datetime)):
        value = datetime.datetime.strptime(str(value)[:10], "%Y-%m-%d")
    return f"{value.day:02d}-{MONTHS[value.month - 1]}-{value.year}"


def keywords(family):
    """The Dfam classification, most specific term first, then the family's name."""
    terms = []
    if family.classification:
        terms = [t.replace("_", " ") for t in family.classification.split(";") if t and t != "root"]
        terms.reverse()
    if family.name:
        terms.append(family.name)
    return terms


def to_repbase(family, famdb, division_code):
    """One family as a Repbase EMBL record, filed under 'division_code' (e.g. HUM)."""
    if family.consensus is None:
        return None
    sequence = family.consensus.lower()
    name = family.name or family.accession
    accession = family.accession + (f".{family.version}" if family.version is not None else "")
    lines = []

    def add(tag, text, wrap=True):
        if not text:
            return
        text = str(text)
        chunks = textwrap.wrap(text, width=70, break_long_words=False, break_on_hyphens=False) \
            if wrap else text.splitlines()
        for chunk in chunks or [""]:
            lines.append(f"{tag:<5}{chunk}".rstrip())

    def add_paragraphs(tag, text):
        # keeps a description's blank lines as empty tag lines
        for i, para in enumerate(str(text).split("\n\n")):
            if i:
                lines.append(tag)
            add(tag, " ".join(para.split()))

    lines.append(f"ID   {(name + ' ').ljust(12)}dfam;    DNA;    {division_code}; {len(sequence)} BP.")
    lines.append("XX")
    lines.append(f"AC   {accession};")
    lines.append("XX")
    created, modified = embl_date(family.date_created), embl_date(family.date_modified)
    if created or modified:
        if created:
            lines.append(f"DT   {created} (Created)")
        if modified:
            version = f", Version {family.version}" if family.version is not None else ""
            lines.append(f"DT   {modified} (Last updated{version})")
        lines.append("XX")
    if family.title:
        add("DE", family.title)
        lines.append("XX")
    kw = keywords(family)
    if kw:
        add("KW", "; ".join(kw) + ".")
        lines.append("XX")
    for clade in family.clades or []:
        lineage = famdb.get_lineage_path(int(clade), partition=False, complete=True)
        lineage = [n.split(" <")[0] for n in lineage if n not in ("root", "cellular organisms")]
        if lineage:
            add("OS", lineage[-1])
            if len(lineage) > 1:
                add("OC", "; ".join(lineage[:-1]) + ".")
    if family.clades:
        lines.append("XX")

    citations = sorted(json.loads(family.citations), key=lambda c: c.get("order_added") or 0) \
        if family.citations else []
    number = 0
    for cit in citations:
        number += 1
        lines.append(f"RN   [{number}]")
        if cit.get("authors"):
            add("RA", cit["authors"] + ";")
        if cit.get("title"):
            add("RT", f'"{cit["title"]}";')
        if cit.get("journal"):
            add("RL", cit["journal"] + ("." if not cit["journal"].endswith(".") else ""))
        lines.append("XX")
    # the consensus itself, as Repbase's "Direct Submission" reference
    number += 1
    lines.append(f"RN   [{number}]")
    lines.append(f"RP   1-{len(sequence)}")
    if family.author:
        add("RA", family.author + ";")
    add("RT", f'"{name}.";')
    lines.append(f"RL   Direct Submission to Dfam ({created or 'date unknown'}).")
    lines.append("XX")
    lines.append(f"DR   [{number}] (Consensus)")
    for alias in (family.aliases or "").splitlines():
        if ":" in alias:
            db_id, db_link = (s.strip() for s in alias.split(":", 1))
            if db_id and db_link:
                lines.append(f"DR   {db_id}; {db_link}.")
    lines.append("XX")
    if family.description:
        add_paragraphs("CC", family.description)
        lines.append("XX")
    features = repbase_cds_features(family.coding_sequences) \
        if getattr(family, "coding_sequences", None) else ""
    if features:
        lines.extend(features.splitlines())
        lines.append("XX")

    counts = {"a": 0, "c": 0, "g": 0, "t": 0}
    other = 0
    for base in sequence:
        if base in counts:
            counts[base] += 1
        else:
            other += 1
    lines.append(f"SQ   Sequence {len(sequence)} BP; {counts['a']} A; {counts['c']} C; "
                 f"{counts['g']} G; {counts['t']} T; {other} other;")
    for i in range(0, len(sequence), 60):
        chunk = sequence[i:i + 60]
        blocks = " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10))
        lines.append(f"     {blocks:<65}{min(i + 60, len(sequence)):>10}")
    lines.append("//")
    return "\n".join(lines) + "\n"
