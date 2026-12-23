# Reusing FamDB partitions between releases

**Status, 2026-12-22:** the part for 5.1 (items 1-4 under "Order of work") is implemented on the
branch `partition-ids`; `README.md` describes the format. The part for 5.2 is not. Where the
code differs from this text:

- the taxon index comes from the build workers, so no index is kept in the partitions. For a
  reused partition, 5.2 can take its taxa from the previous release's root file;
- a missing `pyhmmpack` gives a warning on opening, not an error, since consensus and taxonomy
  queries do not need it.

Dfam moves to monthly releases with 5.1 (January 2027). This proposes identifying each
FamDB partition by its contents instead of by release, so that a partition that has not
changed can be shared by several releases, and is neither rebuilt nor downloaded again.

## Decisions (user, 2026-12-22)

1. The 5.1 file format is version **4.0.0**, and the format follows semantic versioning.
   `famdb.py` is released with the data and reinstalled with it, so the new one does not
   need to read 3.x files.
2. The new reader and file layout go into **5.1**; partition reuse follows in 5.2.
3. A promoted or retired uncurated family is **hidden** in its old partition. This should be
   rare for now.
4. Partitions are offered as `.gz`, as now.

## Why

Sizes from the 5.1 export of 2026-12-19 (hmmpack models, 21 files):

| Part | Files | Size |
|---|---:|---:|
| Root | 1 | 0.5 GB |
| Curated consensus | 1 | 0.9 GB |
| Curated HMM | 1 | 1.7 GB |
| Uncurated consensus | 5 | 24.1 GB |
| Uncurated HMM | 13 | 72.0 GB |
| **Total** | **21** | **99.1 GB** |

The uncurated families are 97% of the export, and 5.1's are unchanged from 4.0. A month in
which no uncurated family changes should need only the first three files, about 3 GB.

## How files are matched today (format 3.0.0)

- `FamDB.__init__` finds the root file (`<prefix>.0.h5`) and loads the component files with
  the same prefix. It skips files with another prefix without a message.
- Each file must have the root's `uuid`, Dfam version and date, or FamDB stops with "Files
  From Different Partitioning Runs".
- The `uuid` comes from the partition plan (`partition_dfam.py`), not from the export. Two
  exports made from one plan have the same `uuid`.
- The format check (`version_match`) compares the major version only.

Two problems, both confirmed on the 5.1 test exports:

1. **Files with different data can be mixed.** The exports of 2026-12-19 and 2026-12-22 have
   the same `uuid`, version and date, but different contents (142,019 and 142,016 curated
   HMMs). FamDB would accept a mixture of their files.
2. **The released `famdb.py` accepts files it cannot read.** The 5.1 files use hmmpack but
   still say 3.0.0. The released 3.0.0 `famdb.py` runs `info` on them normally. `family
   DF000000018` then ends in a traceback (`BadGzipFile`), prints no family, and still exits
   with status 0, so a calling program is not told. Curated FASTA for human did work.

## Proposal

### 1. The content id

A SHA-256 of what the partition holds:

- a header: id scheme version, component (`cc`, `ch`, `uc`, `uh`), root taxon, format major
  version and model codec;
- one digest per family, sorted by accession. Each covers every attribute as stored (name,
  type and value, in a fixed order) and the stored model bytes.

It leaves out the creation time, the file history, the partition number and everything about
the Dfam release. The same data therefore gives the same id, whichever export wrote it and
in whatever order. (An md5 of the file cannot do this: every file records when it was made.)

Hashing the data, not accessions and versions, means a correction made without a version
change is noticed.

The id is stored in the partition as an attribute. The export also saves the per-family
digests in its own output, not in the distributed files, so that the next export can say
which families changed.

### 2. The root file lists the partitions

The root holds one record per partition, as a dataset (attributes are limited in size):

| Field | Example |
|---|---|
| component, number, root taxon | `uh`, 5, taxon id |
| content id | `d65a6b3a…` (64 hex digits) |
| file name | `uncurated.hmm.5-d65a6b3a.h5` |
| size and md5 of the `.h5` file | |
| families, format version, codec | |
| first release | `5.1` |

The Dfam version, date, description and copyright are kept **only in the root**.

### 3. What is checked, and when

| When | Check | Cost |
|---|---|---|
| Opening | Partition's id is the one the root lists; format and codec are supported | Instant |
| After download | md5, as `download_dfam.py` does now | Reads the file |
| On request (`famdb.py check --verify`, new) | Size and md5 of every installed file | Reads every file |

An md5 on every open is too slow: one 5.7 GB partition took 23 s, so the 96 GB of uncurated
files would take over 6 minutes. A faster hash would still have to read them.

The id shows that the right file is present. It does not show that the file is undamaged;
that is what the md5 is for.

Files that are present but not listed are named in a warning, not skipped silently. Listed
files that are missing are handled as now (warning, exit status 3).

### 4. Format versions

- **5.1 becomes format 4.0.0.** The released `famdb.py` then stops with its existing "cannot
  be read by this version" message instead of failing on the first model. For it to get that
  far, the root file must keep a name it recognises: `dfam51.0.h5`.
- **After 5.1, old partitions meet newer readers.** A partition first released with 5.1 may
  still be in use a year later, so each `famdb.py` must read every partition its releases
  list. A change that an older reader can ignore raises the minor version. One that it cannot
  raises the major version.
- **A missing `pyhmmpack` is reported on opening** a file that needs it. Today it is reported
  at the first model. (An unknown codec is already refused on opening.)
- **Errors give a non-zero exit status.**
- A major version means rebuilding and downloading all 99 GB again, unless the new reader
  also accepts the old partitions. Major versions should be rare.

### 5. Families to hide

If a DR family becomes a DF family, the old uncurated partition still holds the DR record.
Rebuilding would cost up to about 7 GB for each component, for one family. Instead the root
can list accessions to hide:

- the root's taxon index leaves them out, which covers queries by species;
- lookup by accession or name, whole-database queries and family counts skip them.

Hiding is only for removals. If a family was added or changed, its partition is rebuilt, and
the hidden families are dropped from it then.

The reader support should go in with 5.1 even if the list starts empty. Added later, it would
need every user to upgrade, and an older reader would show the hidden families.

### 6. Keeping a small change small

In the 5.1 export every family is in exactly one partition of each component. A change to one
uncurated family therefore needs two new files: its consensus partition and its HMM partition.
(The code puts a family in several partitions if its clades span a boundary; no uncurated
family does now.) Three things can spread a change further.

**Replanning the boundaries.** `partition_dfam.py` plans from scratch each time. Replanned
with the 5.1 taxonomy and sizes, 100 random trials each:

| Change | Consensus partitions changed (of 5) | HMM partitions changed (of 13) |
|---|---:|---:|
| One family added | 1 | 1 |
| One new library, 1,500 families | 1 | 1 |
| 20 new libraries, different species | 4.1 on average | 8.4 on average |

A fixed plan gave the same numbers, so in these cases replanning added nothing. The risk is a
partition near the 5 GB target: removing 90 MB from the smallest HMM partition (5.09 GB)
changed 3 of the 13. So:

- the plan (`F_*.json`) is kept from release to release. New taxa join the partition of their
  nearest ancestor;
- numbers are never reused, and a partition that outgrows a limit is split by itself;
- `export_dfam.py` must accept a kept plan. Today it stops if the plan's Dfam version or date
  differs from the database's. **This already affects 5.1:** the release date changed to
  2027-01-15 after the current plan was made.

**Text repeated in every family.** Each record holds its class path, authors and citations as
text, in both the consensus and the HMM file. Renaming a class changes every family under it;
ontology 2.0.0 changed the paths of about 1.75 million families. So:

- partitions store the class id (`DFC:…`), and the root holds the class table;
- authors and citations are stored the same way, by id;
- each family's own metadata stays in both its consensus and its HMM file. Users may install
  any subset of the partitions (user, 2026-12-22), so each file must be complete with only
  the root beside it. The tables above can go in the root because the root is always
  required.

**Release details in every file.** Each file now holds the version, date and a map of all the
other files. These move to the root (section 2).

The last row of the table also shows the limit of reuse: a normal batch of submissions touches
most partitions. Reuse saves the most when uncurated families are released in batches, with
curated-only releases between them.

### 7. Building a release

1. Read the families from the database and compute each partition's id.
2. Compare with the previous root:
   - same id: reuse the file;
   - only removals: reuse the file and add the accessions to the hide list;
   - anything else: build a new file.
3. Build a new root: taxonomy, taxon index, partition list, hide list.
4. Compute md5s after the last write to each file.

Two things in the current export have to change for this:

- `build_pruned_tree` opens every file for writing (`r+`). Reused files must be opened read
  only.
- The taxon index is made by scanning every component file. In today's export the first 9 of
  the 20 files took about 45 minutes. The HMM files repeat the consensus files' families, so
  scanning them is redundant when both exist, and `if acc not in <list>` gets slower as the
  lists grow. A small index kept in each partition would avoid the scan.

Step 1 still reads every uncurated family from the database, so it saves file building, not
reading. If that proves slow, a later version could keep digests in the database.

### 8. Local changes

`famdb.py append` adds families to the curated consensus partition. It also rewrites the
metadata and history of **every** installed file, and `edit_description` rewrites every
file's description. With shared partitions:

- they write only to the root and, for `append`, the partitions that receive families;
- a partition that is a link, or has more than one hard link, is copied first, so that a
  local change cannot reach another release;
- a changed partition keeps its id and is marked as modified. `info` and `check` say so.

`utils/set_ver_date.py` then needs to change only the root.

## Files and downloads

On the server, each partition is stored once and releases link to it:

    releases/FamDB-partitions/uncurated.hmm.5-d65a6b3a.h5.gz
    releases/Dfam_5.1/families/FamDB/dfam51.0.h5.gz
    releases/Dfam_5.1/families/FamDB/uncurated.hmm.5-d65a6b3a.h5.gz  -> the stored copy
    releases/Dfam_5.2/families/FamDB/uncurated.hmm.5-d65a6b3a.h5.gz  -> the same copy

A stored partition can be deleted only when no release links to it.

`.gz` is still worthwhile, even with hmmpack. Whole files from the 2026-12-19 export:

| File | `.h5` | `.gz` | Saved |
|---|---:|---:|---:|
| Root | 0.46 GB | 0.06 GB | 87% |
| Curated consensus | 0.90 GB | 0.23 GB | 75% |
| Curated HMM | 1.68 GB | 1.20 GB | 28% |
| Uncurated consensus 1 | 5.47 GB | 0.87 GB | 84% |
| Uncurated HMM 5 | 5.70 GB | 4.52 GB | 21% |
| Uncurated HMM 7 | 5.23 GB | 3.97 GB | 24% |

At these rates the whole release is about 61 GB to download, not 99 GB.

The saving is not in the models. In uncurated HMM 5 they take about 4.2 GB, and gzip reduces
the file only to 4.5 GB. The other 1.5 GB, about 3 KB per family, is metadata and HDF5
overhead, and gzip removes most of it. Storing that part more compactly would shrink the
installed files too; it is a separate piece of work.

The `.gz` file needs its own md5, separate from the root's.

`download_dfam.py` would read the root's list, skip partitions already installed, and offer
to remove those no longer listed. It currently finds files by the shape of their names, so it
must change with the new names.

## Order of work

**For 5.1** (before its final export, which is needed anyway for the corrected date and
family counts):

1. Content ids, the root's partition list, new file names, format 4.0.0.
2. Reader: the new checks, the hide list, exit statuses. Class ids with a class table in the
   root, since adding these later would be a major version.
3. `append`, `edit_description`, `check --verify`, `set_ver_date.py`, `download_dfam.py`.
4. The export accepts a plan made for another version or date.
5. RepeatMasker: the release that supports 5.1 must use this `famdb.py`. Check that it
   accepts the output of `info`, which it parses.

**For 5.2:**

6. Keeping the partition plan, comparing ids, reusing files, filling the hide list.
7. The shared directory on the server.

## Tests

- Same data exported twice, in different orders and at different times: same ids.
- A change to one attribute, or one model byte, changes only that partition's id.
- A mock 5.2 (new root and curated files, 5.1's uncurated files) gives the same answers as a
  full export of the same data, for species, accession, name and whole-database queries.
- A partition from another export is refused. An unlisted file causes a warning.
- A hidden family cannot be found by any route, and is not counted.
- The root with only one component installed (each of the four in turn) gives complete
  records: class path, authors and citations included.
- The released 3.0.0 `famdb.py` refuses a 4.0.0 directory with its version message.
- The new layout gives the same `famdb.py` output as the 3.0.0 layout for the same data.
- Renaming a class changes the root and no partition.
- `append` on a linked partition leaves the original file's md5 unchanged.
- Reusing a partition leaves its md5 unchanged.

## Not covered

- Sharing the flat HMM and EMBL files or the annotation indexes between releases.
- How often uncurated families are released. This design allows any schedule.
- Downloading part of a partition. A partition with one changed family is replaced whole.
