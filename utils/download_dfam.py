#!/usr/bin/env python3
"""
download_dfam.py - Downloader for FamDB files from Dfam.

Gets the release's root file, which lists the release's partition files, lets you choose
which components and partitions to download, checks MD5 checksums, and decompresses the
files into Libraries/famdb/ (or a user-specified directory).

A partition file that did not change since an earlier release keeps its name (the name ends
in an id of its contents), so a file that is already there is not downloaded again. After
the download, partition files that the new release does not use can be removed.

  --update   no questions: bring the installed partitions up to the current release

Recoverable: files already decompressed are skipped; partially-downloaded .gz files are
re-verified before re-downloading. The new root file is put in place last, so an
interrupted update leaves the old release working.

Usage: download_dfam.py [-h] [-o OUTPUT_DIR] [-u URL] [--update] [--dry-run]
"""

import argparse
import configparser
import gzip
import hashlib
import os
import re
import sys
import tempfile
import urllib.error
import urllib.request
from collections import defaultdict
from html.parser import HTMLParser

sys.path.append(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import h5py
from famdb_globals import COMPONENT_FILE_PARTS, FAMDB_ROOT_FILE_RE, FAMDB_V3_COMPONENT_FILE_RE
from famdb_partitions import ATTR_MODIFIED, DATA_PARTITIONS, partition_sort_key, read_json

DEFAULT_URL = "https://www.dfam.org/releases/current/families/FamDB/"
#DEFAULT_URL = "https://www.dfam.org/releases/Dfam_4.0/families/FamDB/"
# This script lives in <install_dir>/utils/, so go up one level.
_INSTALL_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def _resolve_output_dir(cli_arg):
    """Return (abspath, source_label) for the output directory."""
    if cli_arg is not None:
        return os.path.abspath(cli_arg), "command-line (-o)"

    config_path = os.path.join(_INSTALL_DIR, "famdb.conf")
    if os.path.isfile(config_path):
        cp = configparser.ConfigParser()
        cp.read(config_path)
        if cp.has_option("famdb", "FAMDB_DATA_DIR"):
            candidate = cp.get("famdb", "FAMDB_DATA_DIR").strip()
            if candidate and os.path.isdir(candidate):
                return os.path.abspath(candidate), "famdb.conf"

    default = os.path.join(_INSTALL_DIR, "Libraries", "famdb")
    return os.path.abspath(default), "default"


def find_root_file(out_dir):
    """The root file installed in out_dir, or None."""
    names = os.listdir(out_dir) if os.path.isdir(out_dir) else []
    roots = [n for n in sorted(names)
             if FAMDB_ROOT_FILE_RE.match(n) and not FAMDB_V3_COMPONENT_FILE_RE.match(n)]
    return os.path.join(out_dir, roots[0]) if roots else None


def read_partitions(root_path):
    """A root file's partition list, {"uh.5": record}: {} for a format 3 file, which has none."""
    with h5py.File(root_path, "r") as root:
        return read_json(root, DATA_PARTITIONS, {})


# Component display order and friendly names
COMPONENT_ORDER = ["curated.consensus", "curated.hmm", "uncurated.consensus", "uncurated.hmm"]
COMPONENT_LABELS = {
    "curated.consensus":    "Curated consensus sequences",
    "curated.hmm":          "Curated profile HMMs",
    "uncurated.consensus":  "Uncurated consensus sequences",
    "uncurated.hmm":        "Uncurated profile HMMs",
}


class _LinkParser(HTMLParser):
    def __init__(self):
        super().__init__()
        self.links = []

    def handle_starttag(self, tag, attrs):
        if tag == "a":
            for attr, val in attrs:
                if attr == "href" and val and not val.startswith(("?", "/", "http")):
                    self.links.append(val.rstrip("/"))

    def error(self, message):
        pass


def _fetch_html(url):
    try:
        with urllib.request.urlopen(url, timeout=30) as resp:
            return resp.read().decode("utf-8")
    except urllib.error.URLError as e:
        raise RuntimeError(f"Could not reach {url}: {e}") from e


def fetch_release_tag(release_root_url):
    """
    Look for a RELEASE_DFAM_X_Y tag file in the release root directory listing.
    Returns (tag, major, minor) or raises RuntimeError.
    """
    html = _fetch_html(release_root_url)

    parser = _LinkParser()
    parser.feed(html)

    release_pat = re.compile(r"^RELEASE_DFAM_(\d+)_(\d+)$")
    for link in parser.links:
        m = release_pat.match(link)
        if m:
            return link, int(m.group(1)), int(m.group(2))

    # Fallback: scan raw HTML text (handles non-linked entries)
    m = re.search(r"RELEASE_DFAM_(\d+)_(\d+)", html)
    if m:
        return m.group(0), int(m.group(1)), int(m.group(2))

    raise RuntimeError(f"No RELEASE_DFAM tag found at {release_root_url}")


def fetch_root_name(base_url):
    """The name of the root file (dfam51.0.h5.gz) in the release's directory listing."""
    parser = _LinkParser()
    parser.feed(_fetch_html(base_url))
    names = [f for f in parser.links if re.match(r"^\w+\.0\.h5\.gz$", f)]
    if len(names) != 1:
        raise RuntimeError(f"Expected one FamDB root file (*.0.h5.gz) at {base_url}, found {len(names)}")
    return names[0]


def by_component(partitions):
    """{"curated.hmm": {number: record}} from a root file's partition list."""
    components = defaultdict(dict)
    for key in sorted(partitions, key=partition_sort_key):
        component, number = key.split(".")
        components[".".join(COMPONENT_FILE_PARTS[component])][int(number)] = partitions[key]
    return dict(components)


def _parse_range_selection(text, available_set):
    """Parse 'all', '0', '0-5', '0,2,5-10' against a set of available ints."""
    text = text.strip().lower()
    if text == "all":
        return sorted(available_set)

    result = set()
    for token in text.split(","):
        token = token.strip()
        if not token:
            continue
        if "-" in token:
            parts = token.split("-", 1)
            try:
                lo, hi = int(parts[0]), int(parts[1])
            except ValueError:
                continue
            result.update(p for p in available_set if lo <= p <= hi)
        else:
            try:
                p = int(token)
            except ValueError:
                continue
            if p in available_set:
                result.add(p)
            else:
                print(f"    Warning: partition {p} not available, skipping")
    return sorted(result)


def _prompt_components(components, sizes=None, release=None):
    """Interactive component selection; returns list of chosen component names."""
    ordered = [c for c in COMPONENT_ORDER if c in components]
    ordered += [c for c in sorted(components) if c not in ordered]

    print("\nAvailable components:")
    for i, comp in enumerate(ordered, 1):
        parts = list(components[comp])
        label = COMPONENT_LABELS.get(comp, comp)
        n = len(parts)
        part_range = f"partition {parts[0]}" if n == 1 else f"partitions 0-{parts[-1]} ({n} total)"
        hint = _size_hint(sizes.get(comp) if sizes else None)
        print(f"  {i:2}. {label}")
        print(f"        [{comp}] -- {part_range}{hint}")

    if sizes:
        label = f"Dfam {release}" if release else "complete"
        print(f"\n  Complete {label} download would be ~{_fmt_size(sum(sum(v) for v in sizes.values()))} "
              "compressed.")

    print("\nEnter numbers to download (e.g. '1,3' or 'all'):")
    print("  (Components with multiple partitions will prompt for partition selection.)")
    while True:
        raw = input("> ").strip().lower()
        if raw == "all":
            return ordered
        try:
            chosen = []
            for tok in raw.split(","):
                idx = int(tok.strip()) - 1
                if 0 <= idx < len(ordered):
                    chosen.append(ordered[idx])
            if chosen:
                return chosen
        except (ValueError, IndexError):
            pass
        print("Invalid selection, try again.")


def _prompt_partitions(comp, records, sizes=None):
    """Interactive partition selection for a single component."""
    label = COMPONENT_LABELS.get(comp, comp)
    available = list(records)
    n = len(available)
    hint = _size_hint(sizes)

    if n == 1:
        print(f"\n  {label}: only 1 partition ({available[0]}), selecting it.")
        return available

    print(f"\n  {label} has {n} partitions (0-{available[-1]}).{hint}")
    for number, record in records.items():
        print(f"    {number:3d}  {record['T_root_name']}")
    print("  Enter partitions to download: 'all', '0', '0-5', '0,2,5-10', etc.")
    avail_set = set(available)
    while True:
        raw = input("  > ").strip()
        if not raw:
            continue
        result = _parse_range_selection(raw, avail_set)
        if result:
            return result
        print("  No valid partitions selected, try again.")


def _md5sum(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _download(url, dest, label):
    """Download url -> dest with a simple progress line. Uses a .part temp file."""
    tmp = dest + ".part"
    try:
        with urllib.request.urlopen(url, timeout=60) as resp:
            total = int(resp.headers.get("Content-Length", 0))
            done = 0
            with open(tmp, "wb") as out:
                while True:
                    chunk = resp.read(65536)
                    if not chunk:
                        break
                    out.write(chunk)
                    done += len(chunk)
                    if total:
                        pct = done * 100 // total
                        mb = done / 1_048_576
                        print(f"\r    {label}: {pct:3d}%  {mb:.1f} MB", end="", flush=True)
                    else:
                        print(f"\r    {label}: {done / 1_048_576:.1f} MB", end="", flush=True)
        print()
        os.replace(tmp, dest)
    except Exception:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise


def _head_size(url):
    """Return Content-Length for url via HEAD, or None on failure."""
    try:
        req = urllib.request.Request(url, method="HEAD")
        with urllib.request.urlopen(req, timeout=10) as resp:
            val = resp.headers.get("Content-Length")
            return int(val) if val else None
    except Exception:
        return None


def _fmt_size(n):
    """Format bytes as a human-readable string."""
    if n >= 1_073_741_824:
        return f"{n / 1_073_741_824:.1f} GB"
    if n >= 1_048_576:
        return f"{n / 1_048_576:.0f} MB"
    return f"{n / 1024:.0f} KB"


def fetch_component_sizes(base_url, components):
    """
    {component: [compressed size of each partition]} using HEAD requests; a component
    whose sizes are not all known is left out.
    """
    print("Fetching partition sizes...", flush=True)
    sizes = {}
    for comp, records in components.items():
        found = [_head_size(base_url + r["filename"] + ".gz") for r in records.values()]
        if None not in found:
            sizes[comp] = found
    return sizes


def _size_hint(sizes):
    """Format a size hint string from a list of partition sizes."""
    if not sizes:
        return ""
    if len(sizes) == 1:
        return f"  ({_fmt_size(sizes[0])} compressed)"
    return (f"  ({_fmt_size(sum(sizes))} compressed; {_fmt_size(min(sizes))} to "
            f"{_fmt_size(max(sizes))} per partition)")


def _read_md5_file(path):
    """Read the first whitespace-delimited token from an md5 file."""
    with open(path) as f:
        return f.read().split()[0].lower()


def process_one(base_url, out_dir, stem, md5=None, dry_run=False):
    """
    Download, validate, and decompress one file, 'stem' (without .gz). md5: that of the
    decompressed file, from the root file's list.
    Returns True on success (or already done), False on error.
    """
    gz_name  = stem + ".gz"
    md5_name = gz_name + ".md5"

    final = os.path.join(out_dir, stem)
    gz    = os.path.join(out_dir, gz_name)
    md5f  = os.path.join(out_dir, md5_name)

    # Already fully decompressed?
    if os.path.exists(final):
        print(f"  {stem}: already present, skipping.")
        return True

    if dry_run:
        print(f"  [dry-run] {gz_name}")
        return True

    # Fetch md5 sidecar
    if not os.path.exists(md5f):
        try:
            _download(base_url + md5_name, md5f, md5_name)
        except Exception as e:
            print(f"  ERROR fetching {md5_name}: {e}")
            return False

    try:
        expected = _read_md5_file(md5f)
    except Exception as e:
        print(f"  ERROR reading {md5f}: {e}")
        return False

    # Download gz if missing or corrupt
    need_dl = True
    if os.path.exists(gz):
        print(f"    Verifying existing {gz_name}...", end=" ", flush=True)
        if _md5sum(gz) == expected:
            print("OK")
            need_dl = False
        else:
            print("MISMATCH - re-downloading")
            os.remove(gz)

    if need_dl:
        try:
            _download(base_url + gz_name, gz, gz_name)
        except Exception as e:
            print(f"  ERROR downloading {gz_name}: {e}")
            return False

        actual = _md5sum(gz)
        if actual != expected:
            print(f"  ERROR: MD5 mismatch for {gz_name}")
            print(f"    expected: {expected}")
            print(f"    actual:   {actual}")
            os.remove(gz)
            return False
        print(f"    MD5 OK: {gz_name}")

    # Decompress
    print(f"    Decompressing {gz_name} ...", end=" ", flush=True)
    tmp_final = final + ".part"
    try:
        digest = hashlib.md5()
        with gzip.open(gz, "rb") as f_in, open(tmp_final, "wb") as f_out:
            for chunk in iter(lambda: f_in.read(1 << 20), b""):
                digest.update(chunk)
                f_out.write(chunk)
        if md5 and digest.hexdigest() != md5:
            os.remove(gz)
            raise RuntimeError("it is not the file the release lists (MD5 mismatch)")
        os.replace(tmp_final, final)
        os.remove(gz)
        os.remove(md5f)
        print(f"done -> {stem}")
    except Exception as e:
        print(f"ERROR: {e}")
        for p in (tmp_final,):
            if os.path.exists(p):
                os.remove(p)
        return False

    return True


def installed_partitions(root_path):
    """The keys ("uh.5") of the partitions installed beside a root file."""
    out_dir = os.path.dirname(root_path)
    return [key for key, record in read_partitions(root_path).items()
            if os.path.exists(os.path.join(out_dir, record["filename"]))]


def modified_partitions(root_path):
    """The installed partition files that families were appended to (famdb.py append)."""
    out_dir, records = os.path.dirname(root_path), read_partitions(root_path)
    modified = []
    for key in installed_partitions(root_path):
        with h5py.File(os.path.join(out_dir, records[key]["filename"]), "r") as leaf:
            if leaf.attrs.get(ATTR_MODIFIED, False):
                modified.append(records[key]["filename"])
    return modified


def unused_files(out_dir, partitions, root_name):
    """FamDB files in out_dir that do not belong to the release just installed."""
    listed = {record["filename"] for record in partitions.values()} | {root_name}
    return [f for f in sorted(os.listdir(out_dir)) if f.endswith(".h5") and f not in listed]


def choose(components, sizes, release):
    """Asks which partitions to download; returns their records."""
    chosen = []
    for comp in _prompt_components(components, sizes, release=release):
        numbers = _prompt_partitions(comp, components[comp], sizes.get(comp))
        chosen += [components[comp][n] for n in numbers]
    return chosen


def main():
    ap = argparse.ArgumentParser(
        description="Download, verify, and decompress FamDB files from Dfam."
    )
    ap.add_argument(
        "-o", "--output-dir",
        default=None,
        metavar="DIR",
        help="Destination directory (default: Libraries/famdb or famdb.conf setting)",
    )
    ap.add_argument(
        "-u", "--url",
        default=DEFAULT_URL,
        metavar="URL",
        help=f"Base URL of FamDB release directory (default: {DEFAULT_URL})",
    )
    ap.add_argument(
        "--update",
        action="store_true",
        help="Bring the partitions that are installed up to the current release, without "
             "asking: get the ones that changed and remove the files they replace",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Show what would be downloaded; only the root file is fetched, to a temporary place",
    )
    args = ap.parse_args()

    base_url = args.url.rstrip("/") + "/"
    print("#")
    print("# download_dfam.py")
    print("#")
    print("# To see which partitions a species or taxon needs, download any partition (the root")
    print("# file comes with it), and then run:")
    print("#    ./famdb.py check <species or taxon>")
    print("#")

    out_dir, out_src = _resolve_output_dir(args.output_dir)
    print(f"Output directory: {out_dir}  [{out_src}]")

    # Navigate 2 directory levels up from the FamDB URL to find the release root
    release_root = base_url.rstrip("/").rsplit("/", 2)[0] + "/"
    try:
        tag, major, minor = fetch_release_tag(release_root)
        print(f"Release: {tag}")
        if (major, minor) < (5, 1):
            raise RuntimeError(
                f"release {tag} is in an older FamDB format; use the FamDB version it came with")
        root_gz = fetch_root_name(base_url)
    except RuntimeError as e:
        print(f"ERROR: {e}")
        sys.exit(1)
    root_name = root_gz[:-len(".gz")]

    old_root = find_root_file(out_dir)
    if args.update and not old_root:
        print(f"ERROR: --update: no FamDB root file in {out_dir}")
        sys.exit(1)

    modified = modified_partitions(old_root) if old_root else []
    if modified:
        print(f"ERROR: families were added to {', '.join(modified)} with 'famdb.py append'.")
        print("  A new release does not keep them. Move the FamDB files to another directory,")
        print("  download again, and then append your families to the new files.")
        sys.exit(1)
    old_files = {r["filename"] for r in read_partitions(old_root).values()} if old_root else set()

    if not args.dry_run:
        os.makedirs(out_dir, exist_ok=True)
    # On the same disk as the final place, except for a dry run
    with tempfile.TemporaryDirectory(prefix=".download-",
                                     dir=None if args.dry_run else out_dir) as tmp:
        new_root = os.path.join(tmp, root_name)
        if not process_one(base_url, tmp, root_name):
            sys.exit(1)
        partitions = read_partitions(new_root)

        if args.update:
            installed = installed_partitions(old_root)
            work = [partitions[key] for key in installed if key in partitions]
            for key in installed:
                if key not in partitions:
                    print(f"Note: partition {key} is not in this release. Run "
                          "'./famdb.py check' for your species to see what it needs now.")
        else:
            components = by_component(partitions)
            work = choose(components, fetch_component_sizes(base_url, components), f"{major}.{minor}")
        if not work and not args.update:
            print("Nothing selected.")
            sys.exit(0)

        print(f"\n{'[dry-run] ' if args.dry_run else ''}{len(work)} partition file(s) for: {out_dir}\n")
        errors = []
        for i, record in enumerate(work, 1):
            print(f"[{i}/{len(work)}] {record['filename']} ({record['T_root_name']})")
            if not process_one(base_url, out_dir, record["filename"], record["md5"], args.dry_run):
                errors.append(record["filename"])

        print("\n--- Summary ---")
        print(f"  {len(work) - len(errors)}/{len(work)} completed successfully")
        if errors:
            print("  Failed:")
            for name in errors:
                print(f"    {name}")
            print("  Run this again to finish." + (" The installed release was not changed." if old_root else ""))
            sys.exit(1)
        if args.dry_run:
            return

        # The new release takes over here
        if old_root and os.path.basename(old_root) != root_name:
            os.remove(old_root)
        os.replace(new_root, os.path.join(out_dir, root_name))

    unused = unused_files(out_dir, partitions, root_name)
    if args.update:      # nobody to ask: only what the old release put there
        unused = [name for name in unused if name in old_files]
    if unused:
        print(f"\nFiles that Dfam {major}.{minor} does not use:")
        for name in unused:
            print(f"    {name}")
        if args.update or input("Remove them? [y/N] ").strip().lower() in ("y", "yes"):
            for name in unused:
                os.remove(os.path.join(out_dir, name))
            print("  Removed.")


if __name__ == "__main__":
    main()
