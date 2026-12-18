"""
How a FamDB file stores its HMMs: each model is a uint8 dataset <accession>.model,
compressed with the file's codec, named in the file attribute "model_codec":

  gzip     (default; files without the attribute)  gzip of the HMMER3 text
  hmmpack  one hmmpack blob per model (https://github.com/Dfam-consortium/hmmpack);
           reading needs the pyhmmpack module (hmmpack's python/ directory)
"""
import gzip

CODEC_ATTR = "model_codec"
GZIP = "gzip"
HMMPACK = "hmmpack"
CODECS = (GZIP, HMMPACK)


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
        return gzip.compress(text)
    if codec == HMMPACK:
        return _pyhmmpack().encode(text)
    raise ValueError(f"Unknown model codec '{codec}'")


def from_gzip(blob, codec):
    """Stored bytes for a model the database holds gzip-compressed."""
    if codec == GZIP:
        return bytes(blob)
    return compress(gzip.decompress(blob), codec)


def decompress(blob, codec):
    """HMMER3 text (str) of stored bytes."""
    if codec == GZIP:
        return gzip.decompress(blob).decode()
    if codec == HMMPACK:
        return _pyhmmpack().decode(bytes(blob)).decode()
    raise ValueError(f"Unknown model codec '{codec}'")
