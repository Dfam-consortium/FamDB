"""
Which partition files make up a FamDB release (format 4; docs/partition-identity-design.md).

A partition file is identified by its contents, not by the release it came with, so an
unchanged file can belong to several releases:

  content id   SHA-256 over the families it holds (family_digest, content_id), stored in
               the file. The same data gives the same id whenever it is exported.
  root file    lists the release's partitions ("Partitions": id, file name, size, md5, ...),
               holds the text shared by many families ("SharedText": classes, authors,
               citations, which families refer to by id) and the families to hide
               ("HiddenFamilies": in a reused partition but no longer in Dfam).

FamDB compares ids when it opens a directory; the md5s are for downloads and for
`famdb.py check --verify`, since they need the whole file to be read.
"""
import hashlib
import json
import os
import shutil
import struct
from concurrent.futures import ThreadPoolExecutor

import numpy

from famdb_globals import (
    COMPONENT_CH,
    COMPONENT_FILE_PARTS,
    COMPONENT_TYPES,
    COMPONENT_UH,
    FAMDB_VERSION,
)

# How ids are computed; change it if family_digest or content_id change
ID_SCHEME = 1

ATTR_CONTENT_ID = "content_id"
ATTR_ROOT_TAXON = "root_taxon"
ATTR_MODIFIED = "modified_locally"   # set when families are appended to a released file

DATA_PARTITIONS = "Partitions"
DATA_SHARED_TEXT = "SharedText"
DATA_HIDDEN = "HiddenFamilies"

# Fields a family stores as ids into the root's SharedText, and the text each stands for
REFERENCES = {
    "classification_id": ("classification", "repeat_type", "repeat_subtype"),
    "author_ids": ("author",),
    "citation_ids": ("citations",),
}

# Lists whose order carries no meaning
_UNORDERED = {"clades"}


# Content ids -------------------------------------------------------------------------------
def _encode(name, value):
    """One attribute as bytes: a type letter, the length, the value. The same for a Python
    value about to be written and for what h5py reads back."""
    if isinstance(value, (bool, numpy.bool_)):
        kind, data = b"b", b"1" if value else b"0"
    elif isinstance(value, (int, numpy.integer)):
        kind, data = b"i", str(int(value)).encode()
    elif isinstance(value, (float, numpy.floating)):
        kind, data = b"f", struct.pack(">d", float(value))
    elif isinstance(value, str):
        kind, data = b"s", value.encode("utf-8")
    elif isinstance(value, (list, tuple, numpy.ndarray)):
        items = [int(v) for v in value]
        if name in _UNORDERED:
            items.sort()
        kind, data = b"l", ",".join(map(str, items)).encode()
    else:
        raise TypeError(f"Family attribute '{name}' has unsupported type {type(value)}")
    key = name.encode()
    return b"%d:%s%s%d:%s" % (len(key), key, kind, len(data), data)


def family_digest(attributes, model=None):
    """Digest of one stored family: its attributes ({name: value}) and stored model bytes."""
    digest = hashlib.sha256()
    for name in sorted(attributes):
        digest.update(_encode(name, attributes[name]))
    if model is not None:
        digest.update(b"model%d:" % len(model))
        digest.update(model)
    return digest.hexdigest()


def content_id(component, root_taxon, codec, digests):
    """The id of a partition holding the families {accession: family_digest}."""
    major = FAMDB_VERSION.split(".")[0]
    if component not in (COMPONENT_CH, COMPONENT_UH):
        codec = "none"   # no models in the file, whatever it says
    digest = hashlib.sha256(
        f"famdb-partition {ID_SCHEME} {major} {component} {root_taxon} {codec}\n".encode())
    for accession in sorted(digests):
        digest.update(f"{accession} {digests[accession]}\n".encode())
    return digest.hexdigest()


def partition_filename(component, number, partition_id):
    """e.g. uncurated.hmm.5-d65a6b3a.h5"""
    return "%s.%s.%d-%s.h5" % (*COMPONENT_FILE_PARTS[component], int(number), partition_id[:8])


def md5_file(path):
    digest = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(4 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def partition_sort_key(key):
    """Sort 'cc.0', 'uh.10' by component, then number."""
    component, number = key.split(".")
    return COMPONENT_TYPES.index(component), int(number)


# Building a release ------------------------------------------------------------------------
def install_partitions(leaf_files, db_dir, taxon_names, release, threads=8):
    """
    Give finished partition files their final names in db_dir and describe them.

    leaf_files: paths written by FamDBLeaf(..., "w") and closed. taxon_names: {tax_id: name}
    of their root taxa. Returns the records for FamDBRoot.write_partitions. Nothing may write
    to the files afterwards: the records hold their md5s.
    """
    from famdb_classes import FamDBLeaf   # it imports this module

    def install(path):
        with FamDBLeaf(path, "r") as leaf:
            key = leaf.get_partition_num()
            component, number = key.split(".")
            attrs = leaf.file.attrs
            taxon = int(attrs[ATTR_ROOT_TAXON])
            record = {
                "content_id": attrs[ATTR_CONTENT_ID],
                "filename": partition_filename(component, number, attrs[ATTR_CONTENT_ID]),
                "T_root": taxon,
                "T_root_name": taxon_names.get(taxon, str(taxon)),
                "famdb_version": attrs["famdb_version"],
                "model_codec": leaf.model_codec,
                "first_release": release,
                **{kind: int(n) for kind, n in leaf.get_counts().items()},
            }
        final = os.path.join(db_dir, record["filename"])
        if os.path.abspath(path) != os.path.abspath(final):
            shutil.move(path, final)
        record["size"] = os.path.getsize(final)
        record["md5"] = md5_file(final)
        return key, record

    with ThreadPoolExecutor(threads) as pool:   # hashlib releases the GIL
        records = dict(pool.map(install, leaf_files))
    return {key: records[key] for key in sorted(records, key=partition_sort_key)}


def unshare(path):
    """Before writing to a file: replace a link by a copy of its own, so that another
    release that uses the same file is not changed. Returns True if it copied."""
    if not os.path.islink(path) and os.stat(path).st_nlink == 1:
        return False
    copy = path + ".copy"
    try:
        shutil.copy2(path, copy)   # follows a symbolic link
        os.replace(copy, path)
    except BaseException:
        if os.path.exists(copy):
            os.remove(copy)
        raise
    return True


# JSON datasets in the root (an HDF5 attribute is limited to 64 kB) ---------------------------
def write_json(h5file, name, value):
    if name in h5file:
        del h5file[name]
    data = numpy.frombuffer(json.dumps(value).encode("utf-8"), dtype=numpy.uint8)
    h5file.create_dataset(name, data=data, compression="gzip")


def read_json(h5file, name, default):
    dataset = h5file.get(name)
    return default if dataset is None else json.loads(dataset[()].tobytes().decode("utf-8"))


class SharedText:
    """
    Text that many families have in common, kept once in the root file:

      classes       {id: [path, RepeatMasker type, subtype]}
      contributors  {id: name}
      citations     {DOI: {"title", "authors", "journal"}}

    A family's author_ids are contributor ids in order ("735;12"); its citation_ids are a
    JSON list of [DOI, order_added].
    """

    def __init__(self, data=None):
        data = data or {}
        self.classes = data.get("classes", {})
        self.contributors = data.get("contributors", {})
        self.citations = data.get("citations", {})

    def class_of(self, class_id):
        """[path, type, subtype] of a class id."""
        return self._get(self.classes, class_id, "class")

    @staticmethod
    def _get(table, key, what):
        if key not in table:
            raise KeyError(f"The root file does not describe {what} {key}: it does not belong "
                           "with this partition")
        return table[key]

    def resolve(self, family):
        """Fill in the text of the ids a family was stored with."""
        if family.classification_id:
            family.classification, family.repeat_type, family.repeat_subtype = \
                self.class_of(family.classification_id)
        if family.author_ids:
            family.author = "; ".join(
                self._get(self.contributors, i, "contributor") for i in family.author_ids.split(";"))
        if family.citation_ids:
            family.citations = json.dumps([
                {**self._get(self.citations, doi, "citation"), "order_added": order}
                for doi, order in json.loads(family.citation_ids)])
        return family
