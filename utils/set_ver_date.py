#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
    Patch the version/date metadata of a pre-built FamDB export without
    re-running the full 6-hour export pipeline.

    Usage:
        set_ver_date.py [options] <input>

    Positional argument:
        input               A FamDB directory, or its root file (<name>.0.h5)

    Options:
        --db-version VER    New database version string (e.g. "5.1")
        --db-date DATE      New database date in YYYY-MM-DD format
        --db-name NAME      New database name
        --db-description D  New database description
        -n, --dry-run       Print what would change without writing anything
        -l, --log-level     Logging verbosity (default: INFO)

    Only the root file is changed: it alone says which Dfam release the directory
    holds, and the partition files can belong to several. --db-version and --db-date
    also regenerate the copyright text.
"""

import sys
import argparse
import datetime
import logging
import os
import re
import h5py

sys.path.append(os.path.join(os.path.dirname(__file__), ".."))
from famdb_globals import (
    FAMDB_ROOT_FILE_RE,
    FAMDB_V3_COMPONENT_FILE_RE,
    META_DB_DESCRIPTION,
    META_DB_NAME,
    META_DB_COPYRIGHT,
    META_DB_VERSION,
    META_DB_DATE,
    META_CREATED,
    COPYRIGHT_TEXT,
)
from famdb_partitions import unshare

LOGGER = logging.getLogger(__name__)


def _print_current(file_path, h5f):
    db_version = h5f.attrs.get(META_DB_VERSION, "<missing>")
    db_date = h5f.attrs.get(META_DB_DATE, "<missing>")
    meta_created = h5f.attrs.get(META_CREATED, "<missing>")
    db_name = h5f.attrs.get(META_DB_NAME, "<missing>")
    db_description = h5f.attrs.get(META_DB_DESCRIPTION, "<missing>")
    db_copyright = h5f.attrs.get(META_DB_COPYRIGHT, "<missing>")
    print(f"{file_path}:")
    print(f"  db_version  : {db_version}")
    print(f"  db_date     : {db_date}")
    print(f"  created     : {meta_created}")
    print(f"  db_name     : {db_name}")
    print(f"  description : {db_description[:60]}{'...' if len(str(db_description)) > 60 else ''}")
    print(f"  copyright   : {str(db_copyright)[:60]}...")


def update_file(file_path, new_creation_time, args, dry_run=False):
    """Open one .h5 file and apply the requested metadata patches."""
    open_mode = "r" if dry_run else "r+"
    with h5py.File(file_path, mode=open_mode) as h5f:
        _print_current(file_path, h5f)

        if dry_run:
            _print_pending(args)
            return

        # --- db_version ---
        if args.db_version:
            h5f.attrs[META_DB_VERSION] = args.db_version
            print(f"    ** new db_version  : {args.db_version}")

        # --- db_name ---
        if args.db_name:
            h5f.attrs[META_DB_NAME] = args.db_name
            print(f"    ** new db_name     : {args.db_name}")

        # --- db_description ---
        if args.db_description:
            h5f.attrs[META_DB_DESCRIPTION] = args.db_description
            print(f"    ** new description : {args.db_description[:60]}")

        # --- db_date ---
        if args.db_date:
            h5f.attrs[META_DB_DATE] = args.db_date
            print(f"    ** new db_date     : {args.db_date}")

        # --- copyright text, which names the version and date ---
        if args.db_version or args.db_date:
            version, date = h5f.attrs[META_DB_VERSION], h5f.attrs[META_DB_DATE]
            h5f.attrs[META_DB_COPYRIGHT] = COPYRIGHT_TEXT % (date[:4], version, date)
            h5f.attrs[META_CREATED] = new_creation_time
            print(f"    ** new created     : {new_creation_time}")
            print("    ** new copyright text")


def _print_pending(args):
    """Print what would be changed in dry-run mode."""
    changes = []
    if args.db_version:
        changes.append(f"  would set db_version  -> {args.db_version}")
    if args.db_date:
        changes.append(f"  would set db_date     -> {args.db_date}")
    if args.db_name:
        changes.append(f"  would set db_name     -> {args.db_name}")
    if args.db_description:
        changes.append(f"  would set description -> {args.db_description[:60]}")
    if args.db_version or args.db_date:
        changes.append("  would set created     -> <now>")
        changes.append("  would regenerate copyright")
    if changes:
        print("  [DRY RUN] pending changes:")
        for c in changes:
            print(c)
    else:
        print("  [DRY RUN] no changes requested")


def find_root_file(input_path):
    """The root file of a FamDB directory, or input_path itself if it is one."""
    if os.path.isdir(input_path):
        candidates = [os.path.join(input_path, f) for f in sorted(os.listdir(input_path))]
    else:
        candidates = [input_path]
    roots = [f for f in candidates if FAMDB_ROOT_FILE_RE.match(os.path.basename(f))
             and not FAMDB_V3_COMPONENT_FILE_RE.match(os.path.basename(f))]
    if len(roots) != 1:
        raise FileNotFoundError(
            f"Expected one FamDB root file (*.0.h5) at {input_path!r}, found {len(roots)}")
    return roots[0]


def main():
    logging.basicConfig(format="%(levelname)s: %(message)s")

    parser = argparse.ArgumentParser(
        description="Patch version/date metadata in a FamDB export."
    )
    parser.add_argument("-l", "--log-level", default="INFO")
    parser.add_argument("--db-version", metavar="VER",
                        help="New database version string (e.g. '3.9')")
    parser.add_argument("--db-date", metavar="YYYY-MM-DD",
                        help="New database date")
    parser.add_argument("--db-name", metavar="NAME",
                        help="New database name")
    parser.add_argument("--db-description", metavar="DESC",
                        help="New database description")
    parser.add_argument("-n", "--dry-run", action="store_true",
                        help="Show what would change without writing")
    parser.add_argument("input",
                        help="Path to a FamDB directory or its root file")

    args = parser.parse_args()
    logging.getLogger().setLevel(getattr(logging, args.log_level.upper()))

    if not any([args.db_version, args.db_date, args.db_name,
                args.db_description]):
        parser.error(
            "Nothing to do - specify at least one of: "
            "--db-version, --db-date, --db-name, --db-description"
        )

    if args.db_date and not re.match(r"^\d{4}-\d{2}-\d{2}$", args.db_date):
        parser.error(f"--db-date must be YYYY-MM-DD, got: {args.db_date!r}")

    new_creation_time = str(datetime.datetime.now())

    try:
        root_file = find_root_file(args.input)
        if not args.dry_run:
            unshare(root_file)   # another release directory may link to the same file
        update_file(root_file, new_creation_time, args, dry_run=args.dry_run)
    except (OSError, KeyError) as exc:
        LOGGER.error(str(exc))
        sys.exit(1)


if __name__ == "__main__":
    main()
