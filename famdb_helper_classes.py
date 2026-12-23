# coding: utf-8
import collections
import textwrap
import json
import sys


import logging
import re
LOGGER = logging.getLogger(__name__)


# --- CDS features of the EMBL export ------------------------------------------------
# The same output as the Dfam API's utils/embl.js.
#
# How Dfam's coding_sequence rows store a CDS: each span "a..b" of its source location
# (1-based inclusive, written high..low on the minus strand, spans in the order they are
# translated) is kept as exon_starts = a - 1 and exon_ends = b (comma lists);
# cds_start/cds_end are the first exon's start and the last exon's end, and reverse is
# true on the minus strand.  So a span is (start + 1)..end, whichever way round it is.

# Feature table lines: "FT" and the location/qualifier column (21 characters), then at
# most 59 characters, so no line is longer than 80.
FT_INDENT = "FT                   "
FT_WIDTH = 80 - len(FT_INDENT)

# str() of a bytes value, as FamDB exports up to Dfam 5.1 stored the exon lists
_BYTES_REPR = re.compile(r"""^b(['"])(.*)\1$""", re.S)


def exon_list_text(value):
    """An exon_starts/exon_ends value as text: "1105,1483"; None if there is none.

    Accepts what MySQL gives for the LONGBLOB columns (bytes) and what older FamDB
    files hold: plain text, the str() of bytes ("b'1105,1483'") or of None ("None").
    """
    if value is None:
        return None
    if isinstance(value, (bytes, bytearray)):
        value = bytes(value).decode("ascii", errors="replace")
    elif isinstance(value, (list, tuple)):
        value = ",".join(str(v) for v in value)
    value = str(value).strip()
    match = _BYTES_REPR.match(value)
    if match:
        value = match.group(2).strip()
    if value == "" or value == "None":
        return None
    return value


def _exon_list(value):
    """An exon list as ints; None if missing or not all numbers."""
    text = exon_list_text(value)
    if text is None:
        return None
    try:
        return [int(v) for v in text.split(",")]
    except ValueError:
        return None


def cds_location(cds):
    """The INSDC location of a CDS (a dict as stored in Family.coding_sequences), e.g.
    "123..456", "join(1..10,20..30)", "complement(4619..14953)" or
    "complement(join(4619..4666,4805..4936))"; None if it has no coordinates."""
    starts = _exon_list(cds.get("exon_starts"))
    ends = _exon_list(cds.get("exon_ends"))
    if not starts or not ends or len(starts) != len(ends):
        if cds.get("cds_start") is None or cds.get("cds_end") is None:
            return None
        starts = [int(cds["cds_start"])]
        ends = [int(cds["cds_end"])]

    spans = [(s + 1, e) for s, e in zip(starts, ends)]
    minus = bool(cds.get("reverse")) or all(a > b for a, b in spans)

    # Each span low..high.  On the minus strand complement(join(...)) lists the spans
    # in the opposite order to translation (ascending, for a CDS whose spans run down
    # the consensus); on the plus strand the order is kept as it is: some CDSs run off
    # the end of the consensus and on at its start (e.g. "join(1616..5275,370..564)"),
    # and sorting them would change the protein.
    spans = [(min(a, b), max(a, b)) for a, b in spans]
    if minus:
        spans.reverse()
    loc = ",".join(str(lo) if lo == hi else "%d..%d" % (lo, hi) for lo, hi in spans)
    if len(spans) > 1:
        loc = "join(%s)" % loc
    return "complement(%s)" % loc if minus else loc


def _wrap_location(location, width=FT_WIDTH):
    """A location split after commas into lines of at most 'width' characters."""
    lines = []
    line = ""
    for part in re.split(r"(?<=,)", location):
        if line and len(line) + len(part) > width:
            lines.append(line)
            line = ""
        line += part
    lines.append(line)
    return lines


def _quote_qualifier(value):
    """A qualifier value in double quotes, with any double quote in it doubled (INSDC)
    and runs of white space (line breaks included) made one space."""
    return '"' + re.sub(r"\s+", " ", str(value)).strip().replace('"', '""') + '"'


def _wrap_feature_text(text, width=FT_WIDTH):
    """Qualifier text in lines of at most 'width' characters: broken at spaces, and a
    word longer than a line (a translation) cut into pieces."""
    lines = []
    line = ""
    for word in text.split(" "):
        if line and len(line) + 1 + len(word) <= width:
            line += " " + word
            continue
        if line:
            lines.append(line)
        while len(word) > width:
            lines.append(word[:width])
            word = word[width:]
        line = word
    if line:
        lines.append(line)
    return lines


def repbase_cds_location(cds):
    """The location of a CDS as Repbase writes it: spans in translation order, each
    written in the direction of translation, so a minus-strand CDS is descending
    ("join(14952..14610,13815..13763)") and there is never a complement().  None if
    the CDS has no coordinates."""
    starts = _exon_list(cds.get("exon_starts"))
    ends = _exon_list(cds.get("exon_ends"))
    if not starts or not ends or len(starts) != len(ends):
        if cds.get("cds_start") is None or cds.get("cds_end") is None:
            return None
        starts = [int(cds["cds_start"])]
        ends = [int(cds["cds_end"])]
    spans = [(s + 1, e) for s, e in zip(starts, ends)]
    minus = bool(cds.get("reverse")) or all(a > b for a, b in spans)
    spans = [(max(a, b), min(a, b)) if minus else (min(a, b), max(a, b)) for a, b in spans]
    loc = ",".join("%d..%d" % span for span in spans)
    return "join(%s)" % loc if len(spans) > 1 else loc


# Repbase's feature table: qualifiers at column 20, lines of at most 70 characters
REPBASE_FT_INDENT = "FT" + " " * 17
REPBASE_FT_WIDTH = 70 - len(REPBASE_FT_INDENT)


def repbase_cds_features(coding_sequences):
    """The feature table of a family in Repbase's layout (FH header line, then FT
    lines, each ending in a newline), or "" when no CDS has coordinates."""
    if isinstance(coding_sequences, (str, bytes)):
        coding_sequences = json.loads(coding_sequences)
    out = ""
    for cds in coding_sequences or []:
        location = repbase_cds_location(cds)
        if not location:
            continue
        # Repbase lets a location line run one column longer for its closing comma
        for i, line in enumerate(_wrap_location(location, REPBASE_FT_WIDTH + 1)):
            out += ("FT   CDS           " if i == 0 else REPBASE_FT_INDENT) + line + "\n"
        for name in ("product", "description", "translation"):
            if cds.get(name):
                qualifier = "note" if name == "description" else name
                text = "/%s=%s" % (qualifier, _quote_qualifier(cds[name]))
                out += "".join(REPBASE_FT_INDENT + l + "\n"
                               for l in _wrap_feature_text(text, REPBASE_FT_WIDTH))
    return "FH   Key           Location/Qualifiers\n" + out if out else ""


def embl_cds_features(coding_sequences):
    """The FT lines (each ending in a newline) of the CDS features of a family;
    'coding_sequences' is the JSON text stored in Family.coding_sequences or its list.
    CDSs with no coordinates are left out."""
    if isinstance(coding_sequences, (str, bytes)):
        coding_sequences = json.loads(coding_sequences)
    out = ""
    for cds in coding_sequences or []:
        location = cds_location(cds)
        if not location:
            continue
        for i, line in enumerate(_wrap_location(location)):
            out += ("FT   CDS             " if i == 0 else FT_INDENT) + line + "\n"
        for name in ("product", "description", "translation"):
            if cds.get(name):
                qualifier = "note" if name == "description" else name
                text = "/%s=%s" % (qualifier, _quote_qualifier(cds[name]))
                out += "".join(FT_INDENT + l + "\n" for l in _wrap_feature_text(text))
    return out


class TaxNode:  # pylint: disable=too-few-public-methods
    """An NCBI Taxonomy node linked to its parent and children."""

    def __init__(self, tax_id, parent_id):
        self.tax_id = tax_id
        self.parent_id = parent_id
        self.names = []

        self.parent_node = None
        self.families = []
        self.children = []
        self.ancestral = 0

        self.val = False
        self.val_children = []
        self.val_parent = None


class ClassificationNode:  # pylint: disable=too-few-public-methods
    """A Dfam Classification node linked to its parent and children."""

    def __init__(
        self, class_id, parent_id, name, type_name, subtype_name
    ):  # pylint: disable=too-many-arguments
        self.class_id = class_id
        self.parent_id = parent_id
        self.name = name
        self.type_name = type_name
        self.subtype_name = subtype_name

        self.parent_node = None
        self.children = []

    def full_name(self):
        """
        Returns the full name of this classification node, with the name of each
        classification level delimited by a semicolon.
        """
        name = self.name
        node = self.parent_node

        while node is not None:
            name = node.name + ";" + name
            node = node.parent_node

        return name


class Family:  # pylint: disable=too-many-instance-attributes
    """A Transposable Element family, made up of metadata and a model."""

    FamilyField = collections.namedtuple("FamilyField", ["name", "type"])

    # Known metadata fields
    META_FIELDS = [
        # Core required family metadata
        FamilyField("name", str),
        FamilyField("accession", str),
        FamilyField("version", int),
        FamilyField("consensus", str),
        FamilyField("length", int),
        # Optional family metadata
        FamilyField("title", str),
        FamilyField("author", str),
        FamilyField("description", str),
        FamilyField("classification", str),
        FamilyField("classification_note", str),
        FamilyField("search_stages", str),
        FamilyField("buffer_stages", str),
        FamilyField("clades", list),
        FamilyField("date_created", str),
        FamilyField("date_modified", str),
        FamilyField("repeat_type", str),
        FamilyField("repeat_subtype", str),
        FamilyField("features", str),
        FamilyField("coding_sequences", str),
        FamilyField("aliases", str),
        FamilyField("citations", str),
        FamilyField("refineable", bool),
        FamilyField("target_site_cons", str),
        # Stored in place of the class, author and citation text when known; the text is
        # in the root file (famdb_partitions.SharedText)
        FamilyField("classification_id", str),
        FamilyField("author_ids", str),
        FamilyField("citation_ids", str),
        # TODO: add source_assembly, source_method?
        # Metadata available when a model is present
        FamilyField("model", str),
        FamilyField("max_length", int),
        FamilyField("is_model_masked", bool),
        FamilyField("seed_count", int),
        FamilyField("build_method", str),
        FamilyField("search_method", str),
        FamilyField("taxa_thresholds", str),
        FamilyField("general_cutoff", float),
    ]

    # Metadata lookup by field name
    META_LOOKUP = {field.name: field for field in META_FIELDS}

    @staticmethod
    def type_for(name):
        """Returns the expected data type for the attribute 'name'."""
        return Family.META_LOOKUP[name].type

    def __getattr__(self, name):
        if name not in Family.META_LOOKUP:
            raise AttributeError(f"Unknown Family metadata attribute '{name}'")

    # Data is converted on setting, so that consumers can rely on the correct types
    def __setattr__(self, name, value):
        if name not in Family.META_LOOKUP:
            raise AttributeError(f"Unknown Family metadata attribute '{name}'")

        expected_type = self.type_for(name)
        if value is not None and not isinstance(value, expected_type):
            try:
                value = expected_type(value)
            except Exception as exc:
                raise TypeError(
                    f"Incompatible type for '{name}'. Expected '{expected_type}', got '{type(value)}'"
                ) from exc
        super().__setattr__(name, value)

    def accession_with_optional_version(self):
        """
        Returns the accession of 'self', with '.version' appended if the version is known.
        """

        acc = self.accession
        if self.version is not None:
            acc += "." + str(self.version)
        return acc

    # A useful string representation for debugging, but not much else
    def __str__(self):
        return "%s.%s '%s': %s len=%d" % (
            self.accession,
            self.version,
            self.name,
            self.classification,
            self.length or -1,
        )

    def to_dfam_hmm(
        self,
        famdb,
        species=None,
        include_class_in_name=False,
        require_general_threshold=False,
    ):  # pylint: disable=too-many-locals,too-many-branches
        """
        Converts 'self' to Dfam-style HMM format.
        'famdb' is used for lookups in the taxonomy database (id -> name).

        If 'species' (a taxonomy id) is given, the assembly-specific GA/TC/NC
        thresholds will be used instead of the threshold that was in the HMM
        (usually a generic or strictest threshold).
        """
        if self.model is None:
            return None

        out = ""

        # Appends to 'out':
        # "TAG   Text"
        #
        # Or if wrap=True and 'text' has multiple lines:
        # "TAG   Line 1"
        # "TAG   Line 2"
        def append(tag, text, wrap=False):
            nonlocal out
            if not text:
                return

            prefix = "%-6s" % tag
            text = str(text)
            if wrap:
                text = textwrap.fill(text, width=72)
            out += textwrap.indent(text, prefix)
            out += "\n"

        # TODO: Compare to e.g. finditer(). This does a lot of unnecessary
        # allocation since most of model_lines are appended verbatim.
        model_lines = self.model.split("\n")

        i = 0
        for i, line in enumerate(model_lines):
            if line.startswith("HMMER3"):
                out += line + "\n"

                name = self.name or self.accession
                if include_class_in_name:
                    rm_class = self.repeat_type
                    if self.repeat_subtype:
                        rm_class += "/" + self.repeat_subtype
                    name = name + "#" + rm_class

                append("NAME", name)
                append("ACC", self.accession_with_optional_version())
                append("DESC", self.title)
            elif any(map(line.startswith, ["NAME", "ACC", "DESC"])):
                # Correct version of this line was output already
                pass
            elif line.startswith("CKSUM"):
                out += line + "\n"
                break
            else:
                out += line + "\n"

        th_lines = []
        species_hmm_ga = None
        species_hmm_tc = None
        species_hmm_nc = None
        if self.taxa_thresholds:
            for threshold in self.taxa_thresholds.split("\n"):
                parts = threshold.split(",")
                tax_id = int(parts[0])
                try:
                    (hmm_ga, hmm_tc, hmm_nc, hmm_fdr) = map(float, parts[1:])
                except Exception as err:
                    hmm_ga = 0.0
                    hmm_tc = 0.0
                    hmm_nc = 0.0
                    hmm_fdr = 0.0
                    print(
                        f"Error in thresholds for accession={self.accession_with_optional_version()} and taxid={tax_id}",
                        file=sys.stderr,
                    )

                # only recover name, do need for partition number
                tax_name = famdb.get_taxon_name(tax_id, "scientific name")[0]
                if tax_id == species:
                    species_hmm_ga, species_hmm_tc, species_hmm_nc = (
                        hmm_ga,
                        hmm_tc,
                        hmm_nc,
                    )
                th_lines += [
                    "TaxId:%d; TaxName:%s; GA:%.2f; TC:%.2f; NC:%.2f; fdr:%.3f;"
                    % (tax_id, tax_name, hmm_ga, hmm_tc, hmm_nc, hmm_fdr)
                ]

        if species is None:
            if self.general_cutoff:
                species_hmm_ga = species_hmm_tc = species_hmm_nc = self.general_cutoff

        if species_hmm_ga:
            append("GA", "%.2f;" % species_hmm_ga)
            append("TC", "%.2f;" % species_hmm_tc)
            append("NC", "%.2f;" % species_hmm_nc)
        elif require_general_threshold:
            LOGGER.debug("missing general threshold for " + self.accession)
            return None

        for th_line in th_lines:
            append("TH", th_line)

        if self.build_method:
            append("BM", self.build_method)
        if self.search_method:
            append("SM", self.search_method)

        append("CT", (self.classification and self.classification.replace("root;", "")))

        for clade_id in self.clades:
            tax_name = famdb.get_sanitized_name(clade_id)
            append("MS", "TaxId:%d TaxName:%s" % (clade_id, tax_name))

        append("CC", self.description, True)
        append("CC", "RepeatMasker Annotations:")
        append("CC", "     Type: %s" % (self.repeat_type or ""))
        append("CC", "     SubType: %s" % (self.repeat_subtype or ""))

        species_names = [famdb.get_sanitized_name(c) for c in self.clades]
        append("CC", "     Species: %s" % ", ".join(species_names))

        append("CC", "     SearchStages: %s" % (self.search_stages or ""))
        append("CC", "     BufferStages: %s" % (self.buffer_stages or ""))

        if self.refineable:
            append("CC", "     Refineable")

        # Append all remaining lines unchanged
        out += "\n".join(model_lines[i + 1 :])

        return out

    __COMPLEMENT_TABLE = str.maketrans("ACGTRYWSKMNXBDHV", "TGCAYRSWMKNXVHDB")

    def to_fasta(
        self,
        famdb,
        use_accession=False,
        include_class_in_name=False,
        do_reverse_complement=False,
        buffer=None,
    ):
        """Converts 'self' to FASTA format."""
        sequence = self.consensus
        if sequence is None:
            return None
        sequence = sequence.upper()

        if use_accession:
            identifier = self.accession_with_optional_version()
        else:
            identifier = self.name or self.accession

        if buffer:
            if buffer is True:
                # range-less specification: leave identifier unchanged, and use
                # the whole sequence as the buffer
                buffer = [1, len(sequence)]
            else:
                # range specification: append _START_END to the identifier
                identifier += "_%d_%d" % (buffer[0], buffer[1])

            sequence = sequence[buffer[0] - 1 : buffer[1]]
            identifier = f"{identifier}#buffer"

        if do_reverse_complement:
            sequence = sequence.translate(self.__COMPLEMENT_TABLE)
            sequence = sequence[::-1]

        if include_class_in_name and not buffer:
            rm_class = self.repeat_type
            if self.repeat_subtype:
                rm_class += "/" + self.repeat_subtype
            identifier = f"{identifier}#{rm_class}"

        header = ">" + identifier

        if do_reverse_complement:
            header += " (anti)"

        if use_accession and self.name:
            header += " name=" + self.name

        for clade_id in self.clades:
            clade_name = famdb.get_sanitized_name(clade_id)
            header += " @" + clade_name

        if self.search_stages:
            header += " [S:%s]" % self.search_stages

        out = header + "\n"

        i = 0
        while i < len(sequence):
            out += sequence[i : i + 60] + "\n"
            i += 60

        return out

    def to_embl(
        self, famdb, include_meta=True, include_seq=True
    ):  # pylint: disable=too-many-locals,too-many-branches,too-many-statements
        """Converts 'self' to EMBL format."""

        if include_seq and self.consensus is None:
            # Skip families without consensus sequences, if sequences were required.
            # metadata-only formats will still include families without a consensus sequence.
            return None

        sequence = self.consensus or ""

        out = ""

        # Appends to 'out':
        # "TAG  Text"
        #
        # Or if wrap=True and 'text' has multiple lines:
        # "TAG  Line 1"
        # "TAG  Line 2"
        def append(tag, text, wrap=False):
            nonlocal out
            if not text:
                return

            prefix = "%-5s" % tag
            if wrap:
                text = textwrap.fill(str(text), width=72)
            out += textwrap.indent(str(text), prefix)
            out += "\n"

        id_line = self.accession
        if self.version is not None:
            id_line += "; SV " + str(self.version)

        append("ID", "%s; linear; DNA; STD; UNC; %d BP." % (id_line, len(sequence)))
        append("NM", self.name)
        out += "XX\n"
        append("AC", self.accession + ";")
        out += "XX\n"
        append("DE", self.title, True)
        out += "XX\n"

        if include_meta:
            if self.aliases:
                for alias_line in self.aliases.splitlines():
                    [db_id, db_link] = map(str.strip, alias_line.split(":"))
                    if db_id == "Repbase":
                        append("DR", "Repbase; %s." % db_link)
                        out += "XX\n"

            if self.repeat_type == "LTR":
                append(
                    "KW",
                    "Long terminal repeat of retrovirus-like element; %s." % self.name,
                )
            else:
                append(
                    "KW", "%s/%s." % (self.repeat_type or "", self.repeat_subtype or "")
                )
            out += "XX\n"

            for clade_id in self.clades:
                lineage = famdb.get_lineage_path(
                    clade_id, partition=False, complete=True
                )
                # As the API writes them: no "root", and no NCBI disambiguators
                # ("Craniata <chordates>" -> "Craniata").
                lineage = [n.split(" <")[0] for n in lineage]
                if len(lineage) > 1 and lineage[0] == "root":
                    lineage = lineage[1:]
                if len(lineage) > 0:
                    append("OS", lineage[-1])
                    append("OC", "; ".join(lineage[:-1]) + ".", True)
            out += "XX\n"

            if self.citations:
                citations = json.loads(self.citations)
                citations.sort(key=lambda c: c["order_added"])
                for cit in citations:
                    append(
                        "RN", "[%d] (bases 1 to %d)" % (cit["order_added"], self.length)
                    )
                    append("RA", cit["authors"], True)
                    append("RT", cit["title"], True)
                    append("RL", cit["journal"])
                    out += "XX\n"

            append("CC", self.description, True)
            out += "CC\n"
            append("CC", "RepeatMasker Annotations:")
            append("CC", "     Type: %s" % (self.repeat_type or ""))
            append("CC", "     SubType: %s" % (self.repeat_subtype or ""))

            species_names = [famdb.get_sanitized_name(c) for c in self.clades]
            append("CC", "     Species: %s" % ", ".join(species_names))

            append("CC", "     SearchStages: %s" % (self.search_stages or ""))
            append("CC", "     BufferStages: %s" % (self.buffer_stages or ""))
            if self.refineable:
                append("CC", "     Refineable")

            if self.coding_sequences:
                out += "XX\n"
                append("FH", "Key             Location/Qualifiers")
                out += "FH\n"
                out += embl_cds_features(self.coding_sequences)

            out += "XX\n"

        if include_seq:
            sequence = sequence.lower()
            i = 0
            counts = {"a": 0, "c": 0, "g": 0, "t": 0, "other": 0}
            for char in sequence:
                if char not in counts:
                    char = "other"
                counts[char] += 1

            append(
                "SQ",
                "Sequence %d BP; %d A; %d C; %d G; %d T; %d other;"
                % (
                    len(sequence),
                    counts["a"],
                    counts["c"],
                    counts["g"],
                    counts["t"],
                    counts["other"],
                ),
            )

            while i < len(sequence):
                chunk = sequence[i : i + 60]
                i += 60

                j = 0
                line = ""
                while j < len(chunk):
                    line += chunk[j : j + 10] + " "
                    j += 10

                out += "     %-66s %d\n" % (line, min(i, len(sequence)))

        out += "//\n"

        return out
