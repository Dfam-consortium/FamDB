# FamDB Quickstart

This guide covers the minimal steps to install FamDB with Dfam curated consensus
families and run common queries.

---

## Prerequisites

Python 3.6 or later with the `h5py` package:

```
% pip3 install --user h5py
```

Download the release from github:
https://github.com/Dfam-consortium/FamDB/releases/latest

```
% wget https://github.com/Dfam-consortium/FamDB/archive/refs/tags/#.#.#.tar.gz
% tar zxvf #.#.#.tar.gz
```

---

## Step 1: Download Dfam component files

Run the interactive downloader from the FamDB install directory.
The script gets the root file of the current Dfam release (taxonomy and indexes, no
family data; always required) and presents a menu of the release's components and
partitions.  For most use cases, download the **curated consensus** component.

```
% cd FamDB-#.#.#
% python3 utils/download_dfam.py
...
Available components:
   1. Curated consensus sequences
        [curated.consensus] -- partition 0  (... compressed)
   2. Curated profile HMMs
        [curated.hmm] -- partition 0  (... compressed)
   3. Uncurated consensus sequences
        [uncurated.consensus] -- partitions 0-4 (5 total)  (...)
   4. Uncurated profile HMMs
        [uncurated.hmm] -- partitions 0-12 (13 total)  (...)

Enter numbers to download (e.g. '1,3' or 'all'):
  (Components with multiple partitions will prompt for partition selection.)
> 1

  Curated consensus sequences: only 1 partition (0), selecting it.
...
--- Summary ---
  1/1 completed successfully
```

When a new Dfam release comes out, get the partitions that changed with:

```
% python3 utils/download_dfam.py --update
```

---

## Step 2: Verify the installation

```
% python3 famdb.py info

FamDB Directory               : /data/FamDB/Libraries/famdb
FamDB Creation Format Version : 4.0.0
FamDB Creation Date           : 2027-01-15 13:38:48.030055

Database : Dfam
Version  : 5.1
Date     : 2027-01-15

Dfam - A database of transposable element (TE) sequence alignments and HMMs.

2 Partitions Present
Total consensus sequences present: 142054
Total HMMs present               : 0


Installed Components
--------------------

 Curated Consensus:
     partition 0 [curated.consensus.0-67f3527f.h5]:  root  142,054 families

 Curated HMMs:
     partition 0 [curated.hmm.0-dc45ca0c.h5]:  root  --- not present ---
...
```

A file's name ends in an id of its contents, so the names differ from release to
release only for the partitions that changed.  To check that the files are intact:

```
% python3 famdb.py check --verify
```

---

## Common queries

### Check which partitions are needed for a species

```
% python3 famdb.py check 'Mus musculus'

Partition check for 'Mus musculus' (tax id: 10090):

  Curated Consensus    partition 0 [root]:  present
  Curated HMMs         partition 0 [root]:  MISSING  [curated.hmm.0-dc45ca0c.h5]
  Uncurated Consensus  partition 0 [root]:  MISSING  [uncurated.consensus.0-fc017f90.h5]
                       ...
  Uncurated HMMs       partition 0 [root]:  MISSING  [uncurated.hmm.0-76d04588.h5]
                       ...
```

### Browse the taxonomy lineage with family counts

```
% python3 famdb.py lineage -ad 'Mus musculus'
# Format: <NCBI tax ID> <scientific name> [<# families>]
#        where counts represent curated (DF) and uncurated (DR) families

1 root [9]
└─33208 Metazoa [5]
  └─7742 Vertebrata <vertebrates> [80]
    └─117571 Euteleostomi [1]
      └─32523 Tetrapoda [19]
        └─32524 Amniota [102]
          └─40674 Mammalia [67]
            └─32525 Theria <mammals> [69]
              └─9347 Eutheria [388]
                └─1437010 Boreoeutheria [40]
                  └─314146 Euarchontoglires [44]
                    └─314147 Glires [3]
                      └─9989 Rodentia [18]
                        └─1963758 Myomorpha [17]
                          └─337687 Muroidea [59]
                            └─10066 Muridae [35]
                              └─39107 Murinae [186]
                                └─10088 Mus <genus> [221]
                                  └─10090 Mus musculus [32]
                                    ├─10091 Mus musculus castaneus [1122]
                                    ├─10092 Mus musculus domesticus [1147]
                                    ├─39442 Mus musculus musculus [1162]
                                    └─57486 Mus musculus molossinus [1261]
```

### Export families in FASTA format

```
% python3 famdb.py families --curated -ad -f fasta_name 'Mus musculus' 
>7SLRNA_short_ @Rodentia [S:35,40,50]
GCCGGGCGCGGTGGCGCGTGCCTGTAGTCCCAGCTACTCGGGAGGCTGAGGTGGGAGGAT
CGCTTGAGTCCAGGAGTTCTGGGCTGTAGTGCGCTATGCCGATCGGGTGTCCGCACTAAG
TTCGGCATCAATATGGTGACCTCCCGGGAGCGGGGGACCACCAGGTTGCCTAAGGAGGGG
TGAACCGGCCCAGGTCGGAAACGGAGCAGGTCAAAACTCCCGTGCTGATCAGTAGTGGGA
TCGCGCCTGTGAATAGCCACTGCACTCCAGCCTGAGCAACATAGCGAGACCCCGTCTCTT
AAAAAAAAAAAAAA
>B1-dID @Rodentia
AGCCGGGTGTGGTGGCGCAYGCCTGTAATCCCAGCSACTTGGGAGGCTGAGGCAGGAGGA
TCACAAGTTCAAGGCCAGCCTCAGCAACTTAGTGAGGCCCTAAGCAACTTAGTGAGACCC
TGTCTCAAAATAAAAAAAAAAAAAAAAGGGGCTGGGGATGTGGCTCAGTGGTAGAGTGCC
CCTGGGTTCAATCCCCAGTACCAAAAAAAAAAAAAAAAAAA
...
```

To restrict to a particular repeat class:

```
% python3 famdb.py families --curated -ad -f fasta_name --class LINE 'Mus musculus'
>L1M5_orf2 @Theria_mammals [S:55,75]
ATGGTAGATTTAAACCCAANCATATCAATAATTACATTAAATGTAAATGGNCTAAACACT
CCAATTAAAAGGCAGAGATTGTCAGACTGGATAAAAAAACAAGACCCAACTATATGCTGT
CTACAAGAGACGCACTTTAAATATAAAGACACAGANAGGTTGAAAGTAAAAGGATGGAAA
...
```

To export in EMBL format with full metadata:

```
% python3 famdb.py families --curated -ad -f embl 'Mus musculus'
CC   Dfam - A database of transposable element (TE) sequence alignments and HMMs
CC   Copyright (C) 2026 The Dfam consortium.
CC   
CC   Release: Dfam_4.0
CC   Date   : 2026-05-22
CC   
...
```

---

## Further reading

- `% python3 famdb.py <command> --help` -- full option list for any command
- `README.md` -- complete command reference and file format documentation
