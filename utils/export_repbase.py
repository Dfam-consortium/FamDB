#!/usr/bin/env python3
"""
Writes the curated families of a FamDB installation in the Repbase EMBL layout: one file
per Repbase division (humrep.ref, mamrep.ref, invrep.ref, ...) plus a 'version' file, as
the RepBase*.embl releases were.  A family is written to the division of its clade and to
every division beneath it (a Mammalia family goes in humrep, prirep, rodrep and mamrep).
See famdb_repbase.py for the format decisions.

Usage: export_repbase.py -i FAMDB_DIR -o OUT_DIR

Reads the curated consensus files (and the root file); writes nothing else.
"""
import argparse
import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))

import famdb_repbase  # noqa: E402
from famdb_classes import FamDB  # noqa: E402
from famdb_globals import COMPONENT_CC  # noqa: E402


def curated_families(db):
    """Every curated family with a consensus, from the curated consensus files."""
    seen = set()
    for family in db.fasta_all("/DF"):
        if family is not None and family.accession not in seen:
            seen.add(family.accession)
            yield family


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("-i", "--db_dir", required=True, help="FamDB directory")
    parser.add_argument("-o", "--out_dir", required=True, help="directory for the *.ref files (must not exist)")
    args = parser.parse_args()

    db = FamDB(args.db_dir, "r")
    if not db.components[COMPONENT_CC]:
        sys.exit("no curated consensus file in " + args.db_dir)
    os.makedirs(args.out_dir)
    divisions = famdb_repbase.RepbaseDivisions(db)
    handles = {}
    records = collections.Counter()
    families = unfiled = no_consensus = 0
    try:
        for family in curated_families(db):
            if family.consensus is None:
                no_consensus += 1
                continue
            files = divisions.files_for_family(family)
            if not files:
                unfiled += 1
                print(f"not filed (no division for its clades {family.clades}): {family.accession}",
                      file=sys.stderr)
                continue
            families += 1
            for file in files:
                if file not in handles:
                    handles[file] = open(os.path.join(args.out_dir, file + ".ref"), "w")
                handles[file].write(famdb_repbase.to_repbase(family, db, famdb_repbase.CODES[file]))
                records[file] += 1
    finally:
        for fh in handles.values():
            fh.close()
    meta = db.get_metadata() or {}
    with open(os.path.join(args.out_dir, "version"), "w") as out:
        print(f"Version {meta.get('name', 'Dfam')} {meta.get('db_version', '')}".rstrip(), file=out)
    print(f"{families} families written as {sum(records.values())} records in {len(records)} files; "
          f"{no_consensus} without a consensus, {unfiled} not filed", file=sys.stderr)
    for file in famdb_repbase.FILE_ORDER:
        if records[file]:
            print(f"  {file}.ref: {records[file]}", file=sys.stderr)


if __name__ == "__main__":
    main()
