# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

## Unreleased: 4.0.0 (Dfam 5.1)
### Breaking Changes
- File format 4.0.0: a partition file is identified by its contents, not by the release or
  export it came from, so a partition that does not change can be shared by several Dfam
  releases (`docs/partition-identity-design.md`). This version does not read format 3 files,
  and FamDB 3.0.0 refuses these.
- Partition files are named `<curated|uncurated>.<consensus|hmm>.<N>-<id>.h5`, where the id
  is the start of the content id. The root file is still `<base>.0.h5`. It lists the
  release's partition files, with their ids, sizes and MD5s, and is the only file that
  records the Dfam version, date, description and copyright.
- Partitions refer to classes, authors and citations by id; the text is in the root file.
### Added
- `famdb.py check --verify`: compares the installed files with the MD5s in the root file.
- `utils/download_dfam.py --update`: gets only the partitions that changed. The script reads
  the root file's list instead of the names in the directory listing.
- The root file can list families to hide: ones in a reused partition that Dfam no longer has.
- `utils/export_dfam.py` accepts a partition plan made for an earlier release or date, and
  adds taxa that are new since then. It writes `<out>-digests/`, a digest of every family.
- `utils/exportHMMAndEMBL.py --curated-only`: just the `Dfam-curated_only` files.
  These are now `Dfam-curated_only.hmm.gz` and `.embl.gz`, always one file each (they were `Dfam-curated_only-1.*`).
- `famdb.py families -f repbase` and `utils/export_repbase.py`: curated families in the
  Repbase EMBL layout of the RepBase*.embl releases (`famdb_repbase.py`). The export writes
  one `<division>.ref` file per Repbase division and a `version` file; a family goes in the
  division of its clade and in every division beneath it. AC holds the Dfam accession, the
  ID line says `dfam;`, DT lines carry Dfam's dates, KW lists the Dfam classification. The
  division rules reproduce Repbase 31.11's own filing for 99.0% of its records.
- `utils/export_dfam.py --model-codec gzip|hmmpack`: HMM files can store their models as
  hmmpack blobs (the file attribute `model_codec` says which; reading them needs the
  `pyhmmpack` module).
- The export reads the database's HMMs in either format: gzip (before Dfam 5.1) or
  hmmpack (`hmm_model_data.hmm` from Dfam 5.1, schema migration 011), detected per model.
  A model already in the file's codec is stored unchanged (so an hmmpack export from
  5.1 needs no re-encoding); otherwise it is converted. A model in neither format stops
  the export with an error instead of being stored.
### Removed
- `utils/merge_repbase.py`, `Libraries/RMRBMeta.embl`, `Libraries/RMRB_DUP.txt` and
  `partition_dfam.py --rep-base`: from Dfam 5.1 on, the Repbase families are part of
  Dfam itself (curated DF families), so the RepBase RepeatMasker Edition is no longer
  merged into FamDB.
### Changed
- Files that do not belong to the release are named in a warning; files with another prefix
  used to be skipped silently. A file that is not the partition listed under its name is an
  error with exit status 1 (a mismatch used to exit 0).
- `append` changes only the root file and the partitions that receive families, and
  `edit_description` and `utils/set_ver_date.py` only the root file. They used to write to
  every file. A file that is a link is copied before it is changed.
- The export makes the taxon index while it builds the files, instead of scanning them again.
- The export writes one threshold (`TH`) line per taxon. Where a taxon has more than one
  current assembly (Dfam 5.1: GRCh38 and T2T-CHM13 for human), GA, TC and NC are each the
  highest of its assemblies' values, and the FDR is that of the assembly giving the GA.
- `famdb_data_loaders.py` also looks for the ORMs in `../Dfam-Schema/ORMs/python` (the
  Dfam umbrella checkout's name for the former `Schemata`).
- `families` and `family` exit with status 3 when families that apply to the query
  could not be output, and say why: an HMM in a partition that is not installed (this
  used to be silent: 5 of 1,430 human curated HMMs from Dfam 4.0 without its Bilateria
  file, exit status 0), a component that is not installed, or a family missing from
  every file. The families that were found are still printed. RepeatMasker stops on a
  non-zero status from famdb.py.
- A whole-database query (`families -d 1` / `-d root`) gives every installed family
  that it can, after a warning naming the partition files that are not installed (and
  not excluded with `-e`); it exits 0.
- A command that fails now exits with status 1 (it printed the traceback and exited 0).
### Fixed
- `famdb.py families -ad 1 --curated` (all curated families, any format): the listing step opened every family in every
  file, uncurated ones too, before the first line of output; on Dfam 5.1 it ran for many minutes. It now reads only
  names, and only from the curated (or, with `--uncurated`, the uncurated) families.
- `utils/exportHMMAndEMBL.py`: the copyright year is the release's, not the year the files are made in, and it stops with
  an error if a batch fails instead of writing incomplete release files.
- Messages about missing partitions named a script that does not exist
  (`download_famdb.py`); it is `utils/download_dfam.py`.
- EMBL CDS features (`-f embl`, `embl_meta`; `utils/exportHMMAndEMBL.py`), now the same
  as the Dfam API's: INSDC locations, 1-based, with `join(...)` for several spans and
  `complement(...)` on the minus strand (they were the stored 0-based start..end, e.g.
  "14952..4619"); no `/number`; `/note` only when there is a description (it was
  `/note="None"`); double quotes in values doubled (they were removed); FT lines at most
  80 columns (they reached 93). A CDS with no coordinates is left out.
- The export stored a CDS's exon lists as the text of a Python bytes value
  (`"b'1105,1483'"`); it stores `"1105,1483"`. Files with the old form still give
  correct EMBL.

## 3.0.0 - 2026-05-22
### Breaking Changes
- New component-based file format replaces single-dimension partitions. Families
  are now split across four component types by curation status and model type:
  `cc` (curated consensus), `ch` (curated HMMs), `uc` (uncurated consensus),
  and `uh` (uncurated HMMs). Each component is independently partitioned across
  the taxonomy tree.
- File naming convention changed to
  `<base>.<curated|uncurated>.<consensus|hmm>.<N>.h5`. Files from the previous
  format are not compatible with this release.
### Added
- New `check` subcommand reports which component partition files are required
  for a given species query (including ancestor partitions) and whether each is
  locally installed or missing.
- `info` output reformatted with component headings, root taxon name per
  partition, comma-formatted family counts, and detection of expected but
  missing partitions.
- `names` and `lineage` pretty output now includes a partition key header
  explaining the `cc`/`ch`/`uc`/`uh` component codes.
- `lineage` pretty header now shows the Dfam release version in the family
  count description and notes that counts reflect the full release regardless
  of which partitions are locally installed.
- `famdb.conf` configuration file added to the installation directory.
  Setting `FAMDB_DATA_DIR` in this file provides a site-wide default data
  directory so the `-i` option can be omitted from every `famdb.py` invocation.
- `utils/download_dfam.py` added: interactive downloader that fetches FamDB
  component files from the Dfam server, validates MD5 checksums, and
  decompresses files into the configured data directory.
- `utils/merge_repbase.py` moved from RepeatMasker to FamDB. Merges RepBase
  RepeatMasker Edition (RMRB) EMBL families into locally-installed CC partition
  files with state tracking and idempotent re-run support.
- `export_dfam.py` and `partition_dfam.py` moved to the `utils/` directory
  alongside other admin tools.
- Admin utilities (`export_dfam.py`, `partition_dfam.py`) no longer embed
  hardcoded paths to internal Dfam libraries. Admins configure access via
  `PYTHONPATH`; a clear error message is shown if the dependencies are absent.
- `utils/set_ver_date.py` added for patching version and date metadata in
  existing FamDB files without re-running an export.
- README.md rewritten with current format description, installation
  instructions, and full command reference.
### Removed
- `hmm_species` format removed from the `family` subcommand (no species
  context is available in a single-family lookup).
- `utils/file_checker.py` removed (superseded by the `check` subcommand and
  improved format validation in the core classes).
### Known Issues
- The `append` command uses a global uniqueness check (across all loaded
  partition files) to skip entries already present in the database. This means
  that if a user runs `append` with only a subset of partitions present, any
  EMBL family whose taxonomic clades span multiple partitions will be written
  only to the partitions available at the time of the first run. On a
  subsequent `append` run with additional partitions present, the global check
  will find the family in the already-written partition and skip it entirely,
  leaving it absent from the newly added partition. Currently this is not an
  issue because all curated consensus families fit within a single CC
  partition, but will need to be fixed before the CC component spans more than
  one partition. The fix requires moving the uniqueness check inside the
  per-partition routing loop so that each leaf is checked independently.

## 2.0.5 - 2025-08-18
- Cleaner logging during append

## 2.0.4 - 2025-06-30
### Added
- Added the `--stage 0` option to filter for families with no stage defined

## 2.0.3 - 2025-06-27
### Fixed
- Fixed a bug where the lineage total format would skip taxa on partition boundaries

## 2.0.2 - 2025-06-03
### Fixed
- Fixed a bug where lookup keys might not have been created in a specific file, causing a query to break if that file was included in the search
### Added
- Added a file holding names of RepBase families to exclude from the append command. This prevents duplicate families from being added.

## 2.0.1 - 2025-03-12
- Updated the logging during the append command, both the output and internal file log

## 2.0.0 - 2025-03-11
### Added
- The taxonomy now includes links between nodes connecting only nodes with associated family data. By default, traversing the taxonomy tree will skip empty nodes except in specific instances like semicolon-delineated lineage output. Standard parent-child traversal is still available.
- Each file now tracks its change history. This history is accessible via the `info --history` command.
- The file history also tracks any interrupted changes. Files with recorded interruptions will be considered corrupt and won't be accessible. Please back up files before appending any data.
- RepeatPeps file added to FamDB root file, along with a command to access it. This is for better future integration with RepeatMasker/RepeatModeler.
- A new command to edit the description of an export was added.
### Changed
- The taxonomy system is simplified and moved entirely to the FamDB root file. The Lineage class has been removed.
- Leaf files no longer store taxonomy data. They have a Lookup/ByTaxon field instead.
- Many metadata variable keys were changed to global variables to enable standardization across scripts.
- Read_embl_families was moved from a static method on Family to a static method on FamDB. This simplifies some import trees.
- Various bug fixes involving filters and file coordination.

## 1.0 - 2023-11-18
### Added
- The lineage function now accepts --curated, and --uncurated flags to
  filter lineage annotated counts based on the family curation status.
### Changed
- Breaking change to HDF5 schema (now v1.0).  FamDB is now a database
  capable of being partitioned.  A single root partition is required,
  however many additional leaf partitions may also be present.
- The commands available to the user have not changed, but instead of passing 
  the name of the `.h5` file to `famdb.py` with `-i`, the files must be in a 
  separate directory. The name of that directory is passed to `famdb.py` with 
  `-i` instead of the file names. More installation and use details are found 
  in `README.md`.
- The structure of the files have also changed. More technical details can be
  found in `README-dev.md`.

## 0.4.3 - 2023-01-09
### Added
- Most subcommands will now accept multiple arguments for a species name and
  treat it as a single space-separated string instead of raising an error. For
  instance, `famdb.py names homo sapiens` now works exactly the same as
  `famdb.py names 'homo sapiens'`
### Changed
- Major change to HDF5 schema (now v0.5) fixes performance issues with scaling
  to >>500k families.  HDF5 exhibits an increasing insertion time-cost for entries
  (datasets or links) within a group.  In our original schema families were stored
  in a single group.  In v0.5 we now bin families by two character prefix bins for
  Dfam and Auxiliary families.  Currently 0.4.3 is not backwards compatible and
  cannot read v0.4 formated files.
- `export_dfam.py` has been refactored and extended . It subsumes the previous
  functionality of `convert_hmm.py`, which has been removed.
### Fixed
- Fixed numerous bugs with HMM-only libraries produced by `convert_hmm.py`/`export_dfam.py`

## 0.4.2 - 2021-03-30
### Fixed
- famdb now correctly recognizes the "Refineable" annotation for RepeatMasker
  when reading EMBL files (e.g. 'famdb.py append' and 'export_dfam.py')

## 0.4.1 - 2021-03-08
### Added
- Added options to the `families` command: `--add-reverse-complement`,
  `--include-class-in-name`, `--uncurated`
- If no file is specified, `famdb.py` will operate on the file
  `Libraries/RepeatMaskerLib.h5` if it exists
- The `--class` option for the `families` command now accepts a subtype, for
  example `DNA/CMC` instead of only `DNA`
### Fixed
- Disable HDF5's file locking when reading files, since it's unnecessary in
  that context and unreliable on some filesystems
- Piping `famdb.py` to utilities that stop reading output early, such as
  `head` or `less`, no longer produces a `BrokenPipeError`

## 0.4 - 2020-09-02
- Initial release
- Included with RepeatMasker 4.1.1
