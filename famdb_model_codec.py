"""
How a FamDB file stores its HMMs: each model is a uint8 dataset <accession>.model,
compressed with the file's codec, named in the file attribute "model_codec":

  gzip     (default; files without the attribute)  gzip of the HMMER3 text
  hmmpack  one hmmpack blob per model (https://github.com/Dfam-consortium/hmmpack);
           reading needs the pyhmmpack module (hmmpack's python/ directory)

The Dfam database (hmm_model_data.hmm) holds each model in one of two formats:
gzip before Dfam 5.1 (freezes dfam_4_0 .. dfam_4_2), an hmmpack blob from Dfam 5.1
(schema migration 011). from_db() turns a database blob of either format into the
bytes a file of a given codec stores, and db_text() gives its HMMER3 text.
pyhmmpack is imported only when an hmmpack blob or codec is involved.
"""
import gzip
import importlib.util

CODEC_ATTR = "model_codec"
GZIP = "gzip"
HMMPACK = "hmmpack"
CODECS = (GZIP, HMMPACK)


def can_read(codec):
    """Whether this installation can decode models stored with 'codec'."""
    return codec != HMMPACK or importlib.util.find_spec("pyhmmpack") is not None


def _pyhmmpack():
    try:
        import pyhmmpack
    except ImportError as exc:
        raise RuntimeError(
            "This FamDB file stores its HMMs with hmmpack: install the pyhmmpack module "
            "(hmmpack's python/ directory: maturin develop --release)"
        ) from exc
    return pyhmmpack


def file_codec(h5file):
    """The codec of an open h5py file."""
    codec = h5file.attrs.get(CODEC_ATTR, GZIP)
    if isinstance(codec, bytes):
        codec = codec.decode()
    if codec not in CODECS:
        raise ValueError(f"Unknown model codec '{codec}' in {h5file.filename}")
    return codec


def compress(text, codec):
    """Stored bytes for HMMER3 text (str or bytes)."""
    if isinstance(text, str):
        text = text.encode()
    if codec == GZIP:
        return gzip.compress(text, mtime=0)   # no time stamp: the same text, the same bytes
    if codec == HMMPACK:
        return _pyhmmpack().encode(text)
    raise ValueError(f"Unknown model codec '{codec}'")


GZIP_MAGIC = b"\x1f\x8b"
# Byte 0 of an hmmpack blob: 0 for plain .xz, else the structured format version
# (2; see hmmpack's README). Add new format versions here.
HMMPACK_FIRST_BYTES = (0, 2)


def db_format(blob):
    """The format of an HMM blob from the database: GZIP or HMMPACK.

    Raises ValueError for a blob that is neither (empty, or an unknown first byte).
    """
    if blob[:2] == GZIP_MAGIC:
        return GZIP
    if len(blob) > 0 and blob[0] in HMMPACK_FIRST_BYTES:
        return HMMPACK
    raise ValueError(
        f"Unrecognised HMM blob from the database ({len(blob)} bytes, starting "
        f"{bytes(blob[:4])!r}): neither gzip (1f 8b) nor hmmpack (first byte 0 or 2)"
    )


def db_text(blob):
    """HMMER3 text (str) of an HMM blob from the database, in either format."""
    return decompress(blob, db_format(blob))


def from_db(blob, codec):
    """The bytes a file of codec 'codec' stores for an HMM blob from the database.

    A blob already in the file's codec is stored unchanged (gzip -> gzip,
    hmmpack -> hmmpack); otherwise it is decoded and re-encoded (hmmpack -> gzip,
    gzip -> hmmpack). Raises ValueError for a blob of neither format.
    """
    if codec not in CODECS:
        raise ValueError(f"Unknown model codec '{codec}'")
    source = db_format(blob)
    if source == codec:
        return bytes(blob)
    return compress(decompress(blob, source), codec)


def decompress(blob, codec):
    """HMMER3 text (str) of stored bytes."""
    if codec == GZIP:
        return gzip.decompress(blob).decode()
    if codec == HMMPACK:
        return _pyhmmpack().decode(bytes(blob)).decode()
    raise ValueError(f"Unknown model codec '{codec}'")
