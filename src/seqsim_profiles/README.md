Quality profiles used by seqSim
===============================

Most of these are the empirical quality-score profiles built into ART's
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


Profiles measured with seqProf: NovaSeq 6000, NovaSeq X, Element AVITI and BGISEQ-500
---------------------------------------------------------------------------------------

ART's profiles stop at instruments of 2016 and include no DNA-nanoball
(BGI/MGI) sequencer.  Four systems were added from
public sequencing runs of the Genome in a Bottle reference sample HG002
(NA24385), profiled with gargammel's own `seqProf`:

| -ss  | system         | length | first read        | second read       | data |
|------|----------------|--------|-------------------|-------------------|------|
| NOV6 | NovaSeq 6000   | 151    | NovaSeq6000L151R1 | NovaSeq6000L151R2 | HG002 PCR-free 2x151, 35x, flowcell HV3C3DSXX (instrument A00744), bwa-mem on GRCh38 no-alt, duplicates marked: `HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam` of Google's DeepVariant case studies (the precisionFDA Truth Challenge V2 data) |
| NOVX | NovaSeq X      | 150    | NovaSeqXL150R1    | NovaSeqXL150R2    | HG002 2x150 on a 25B flowcell (22JTGYLT4): SRA run SRR37356338 of BioProject PRJNA1427896 (sample "NIST HG002 NA24385", library NSX25B_HG002_run2), as the 30x FASTQ of Google's `brain-genomics-public` bucket (a 2x151 run, trimmed to 150); the pairs sharing a 31-mer with the non-repeat part of chr20 were aligned here with bwa-mem on GRCh38-GIABv3, duplicates marked with samtools markdup |
| AVTI | Element AVITI  | 150    | AVITIL150R1       | AVITIL150R2       | HG002 PCR-free standard insert 2x150, 80x, Cloudbreak UltraQ chemistry: GIAB `Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.bam` (bwa-mem on GRCh38-GIABv3) |
| BGI5 | BGISEQ-500     | 100    | BGISEQ500L100R1   | BGISEQ500L100R2   | HG002 PCR-free 2x100, flowcell CL100076190 lane L01 (about 40x): GIAB `BGISEQ500/BGISEQ500_PCRfree_NA24385_CL100076190_L01_read_{1,2}.fq.gz`, the run graded in the PrimateProteins blog post; adapters trimmed with fastp `--detect_adapter_for_pe`, aligned with bwa-mem 0.7.17 on hs37d5 (GRCh37) by that project; here the pairs with both mates on chromosome 20 were duplicate-marked with samtools markdup (2.5% duplicates) |

The trusted regions are the parts of chr20 where the GIAB v5.0q benchmark
calls HG002 homozygous for the reference: the small-variant benchmark regions
minus every benchmark small variant and structural variant, each padded by
10 bp (55.9 Mb, `makeTrustedBed.py`; pieces under 50 bp dropped; the
primate-conserved exons of chr20, 30 kb, were left out too, which changes
nothing measurable).  The BGISEQ-500 reads are aligned to GRCh37, so its
trusted regions were made the same way from the GRCh37 version of the v5.0q
benchmark (55.8 Mb of chromosome 20).  seqProf
ran with its defaults (reported qualities, `--qual-from overlap`, MAPQ 30,
variation mask on); the files hold the `.` rows of its output.
`giab/make_giab_profiles.sh` records the commands.

What was measured, per base, on the trusted bases (first read / second read;
the indel columns are the rates art_illumina needs to reproduce the inserted
and deleted bases per base, i.e. the `-ir`/`-ir2` and `-dr`/`-dr2` defaults):

| -ss  | reads used    | mean quality  | substitutions     | predicted by the qualities | insertions (-ir)    | deletions (-dr)     |
|------|---------------|---------------|-------------------|----------------------------|---------------------|---------------------|
| NOV6 | 7.36M / 7.28M | 35.85 / 35.53 | 0.00192 / 0.00327 | 0.00209 / 0.00267          | 6.44e-6 / 8.33e-6   | 8.5e-6 / 1.02e-5    |
| NOVX | 4.39M / 4.36M | 38.82 / 38.78 | 0.00184 / 0.00209 | 0.00179 / 0.00190          | 8.07e-6 / 8.91e-6   | 8.92e-6 / 1.01e-5   |
| AVTI | 16.2M / 16.1M | 43.70 / 42.77 | 0.00055 / 0.00108 | 0.00061 / 0.00137          | 2.47e-6 / 2.34e-6   | 2.06e-6 / 1.77e-6   |
| BGI5 | 10.6M / 10.6M | 34.77 / 34.14 | 0.00210 / 0.00243 | 0.00236 / 0.00351          | 5.43e-6 / 3.66e-6   | 3.54e-6 / 4.47e-6   |

The qualities these instruments report are close to calibrated or on the safe
side: on chr20 the NovaSeq X's are within 1 Q of the measured error rate
(slightly over-confident), the NovaSeq 6000's, the AVITI's and the
BGISEQ-500's under-confident by about 2, 4 and 5 Q on average
(base-weighted; on the BGISEQ-500, reported Q37, which carries about half of the
bases, is empirically Q42.4).  The profiles keep them as
reported (as ART's do) rather than recalibrated with `--recal`.  The NovaSeq qualities are binned (2, mostly on N calls, 11, 25, 37 on the 6000;
9, 24, 40 on the X, with 0 for N calls); the AVITI and BGISEQ-500 ones are
not (up to 45 and 4 to 38, with 0 for N calls).  The measured indel
rates are the defaults of `seqSim -ss NOV6|NOVX|AVTI|BGI5`: 10 to 25 times lower
than art_illumina's fixed defaults on the NovaSeqs, 17 to 51 times lower on the
BGISEQ-500 and 35 to 130 times lower on the AVITI (ART's were estimated on 35 bp reads of 2010).  Like every rate from alignments, they are probably underestimated
somewhat (aligners clip mismatches near read ends).

The substitutions of these runs are not uniform over the three other bases
(on the NovaSeq 6000, for instance, A>C, C>A, G>T, T>A and T>G dominate; C>T
and G>A are rare; on the BGISEQ-500 the second read's errors fall mostly on a
reference A, A>G most of all, while the first read's are spread more evenly), and ART's model, which seqSim follows, draws them
uniformly: the qualities, and so the substitution rate along the read, are
reproduced, the substitution spectrum is not.

These four profiles are not ART's: they were made for gargammel, from
public data, and are distributed with it under its license.
