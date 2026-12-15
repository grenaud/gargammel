ART Illumina quality profiles used by seqSim
============================================

These are the empirical quality-score profiles built into ART's
art_illumina (ART MountRainier 2016-06-05), Copyright (c) 2008-2016
Weichun Huang, distributed under the GNU GPL version 3 or later:

    Huang W, Li L, Myers JR, Marth GT. "ART: a next-generation sequencing
    read simulator." Bioinformatics 28.4 (2012): 593-594.

Each file is the combined ("." lines) part of the profile of the same name
in ART's `Illumina_profiles/` directory, which is the part art_illumina
reads unless `-sp` is given. The per-base A/C/G/T/N sections were left out
because seqSim does not implement `-sp`. They were taken from the profile
strings compiled into art_illumina (`art_illumina_src/empdist.h`), which hold
the same numbers as those files, so the profile `-ss` selects in
art_illumina is the one seqSim uses:

| -ss  | system                | length | first read            | second read           |
|------|-----------------------|--------|-----------------------|-----------------------|
| GA1  | Genome Analyzer I     | 36     | EmpR36R1              | EmpR36R2              |
| GA1  | Genome Analyzer I     | 44     | EmpR44R1              | EmpR44R2              |
| GA2  | Genome Analyzer II    | 50     | EmpR50R1              | EmpR50R2              |
| GA2  | Genome Analyzer II    | 75     | EmpR75R1              | EmpR75R2              |
| HS10 | HiSeq 1000            | 100    | Emp100R1              | Emp100R2              |
| HS20 | HiSeq 2000            | 100    | HiSeq2kL100R1         | HiSeq2kL100R2         |
| HS25 | HiSeq 2500            | 125    | HiSeq2500L125R1       | HiSeq2500L125R2       |
| HS25 | HiSeq 2500            | 150    | HiSeq2500L150R1filter | HiSeq2500L150R2filter |
| HSXn | HiSeqX v2.5 PCR free  | 150    | HiSeqXPCRfreeL150R1   | HiSeqXPCRfreeL150R2   |
| HSXt | HiSeqX v2.5 TruSeq    | 150    | HiSeqXtruSeqL150R1    | HiSeqXtruSeqL150R2    |
| MinS | MiniSeq TruSeq        | 50     | MiniSeqTruSeqL50      | (single-end only)     |
| MSv1 | MiSeq v1              | 250    | EmpMiSeq250R1         | EmpMiSeq250R2         |
| MSv3 | MiSeq v3              | 250    | MiSeqv3L250R1         | MiSeqv3L250R2         |
| NS50 | NextSeq 500 v2        | 75     | NextSeq500v2L75R1     | NextSeq500v2L75R2     |

As in art_illumina, a read length picks the shortest profile of the system
that is at least that long.

The format: for read position i, a line `.  i  q1 q2 ...` lists quality
scores and the next line `.  i  c1 c2 ...` their cumulative counts.

`src/seqSimProfiles.cpp` embeds these files, zlib-compressed, in the
seqSim binary. It is generated, and kept in the repository so that building
needs no perl. After changing a profile, regenerate it with

    make -C src profiles

(`perl src/seqsim_profiles/embed_profiles.pl > src/seqSimProfiles.cpp`).
`seqSim --dumpprofile [name]` prints an embedded profile back, and the test
suite checks that every one of them matches its file here.
