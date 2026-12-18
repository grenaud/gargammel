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


Profiles measured with seqProf: NovaSeq 6000, NovaSeq X, Element AVITI, BGISEQ-500 and DNBSEQ-G400
-----------------------------------------------------------------------------------------------------

ART's profiles stop at instruments of 2016 and include no DNA-nanoball
(BGI/MGI) sequencer.  Five systems were added from
public sequencing runs of the Genome in a Bottle reference sample HG002
(NA24385), profiled with gargammel's own `seqProf`:

| -ss  | system         | length | first read        | second read       | data |
|------|----------------|--------|-------------------|-------------------|------|
| NOV6 | NovaSeq 6000   | 151    | NovaSeq6000L151R1 | NovaSeq6000L151R2 | HG002 PCR-free 2x151, 35x, flowcell HV3C3DSXX (instrument A00744): the chr20 reads of `HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam` of Google's DeepVariant case studies (the precisionFDA Truth Challenge V2 data) |
| NOVX | NovaSeq X      | 150    | NovaSeqXL150R1    | NovaSeqXL150R2    | HG002 2x150 on a 25B flowcell (22JTGYLT4): SRA run SRR37356338 of BioProject PRJNA1427896 (sample "NIST HG002 NA24385", library NSX25B_HG002_run2), as the 30x FASTQ of Google's `brain-genomics-public` bucket (a 2x151 run, trimmed to 150) |
| AVTI | Element AVITI  | 150    | AVITIL150R1       | AVITIL150R2       | HG002 PCR-free standard insert 2x150, 80x, Cloudbreak UltraQ chemistry: the chr20 reads of GIAB `Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.bam` |
| BGI5 | BGISEQ-500     | 100    | BGISEQ500L100R1   | BGISEQ500L100R2   | HG002 PCR-free 2x100, flowcell CL100076190 lane L01 (about 40x), the run graded in the PrimateProteins blog post: GIAB `BGISEQ500/BGISEQ500_PCRfree_NA24385_CL100076190_L01_read_{1,2}.fq.gz`, as delivered (no adapter trimming or quality filter) |
| G400 | DNBSEQ-G400    | 150    | DNBSEQG400L150R1  | DNBSEQG400L150R2  | HG002 2x150, flowcell V350038332 (November 2021), lanes L01 and L03 (libraries HUMuarfR092940-606 and -607, 2 of the 15 library-lane pairs of the run): GIAB `NIST_BGIseq_2x150bp_100x/reads/211109_M024_V350038332_L0{1,3}_*_{1,2}.fq.gz`, raw base calls (GIAB's BAM of this run carries recalibrated qualities) |

How the reads were taken and aligned (`giab/make_giab_profiles.sh` records
the commands):

* For the FASTQ data (NOVX, BGI5, G400), the pairs sharing a 31-mer with the
  non-repeat part of chr20 (or with the primate-conserved exons used in the
  README's validation) were aligned with bwa-mem 0.7.17 to the whole genome
  (GRCh38-GIABv3; hs37d5, GRCh37, for the BGISEQ-500), so that mapping
  qualities mean what they would in a whole-genome alignment.  For NOV6 and
  AVTI the chr20 reads of the published BAMs were used.
* Of these, the pairs with both mates on chromosome 20, facing each other,
  whose insert measured between the unclipped 5' ends is at least the read
  length + 10 bp and at most 2 kb were kept (`giab/pairsel.py`, 90-96% of
  the pairs): they hold no adapter read-through, and the choice looks at no
  mismatch, quality or clip.  They were realigned with bwa-mem 0.7.17 (whole
  genome, defaults) and their duplicates marked with samtools markdup.
* bwa-mem soft-clips error-dense read ends (1.4-3.6% of the alignment
  records here), and
  seqProf never counts soft-clipped bases.  So every soft clip was turned into
  an ungapped alignment (`giab/unclip.py`): the clipped bases are compared with
  the reference one by one, and their differences counted as substitutions.
  (Forcing the alignment end to end instead, with bwa-mem patched never to
  clip, was tested on a million pairs of each run: with seqProf's default
  filter its substitution rates were within 2.5% of these, but it breaks the
  junk at read ends into spurious indels, 9 to 130 times the insertion rate
  and 1.6 to 7 times the deletion rate, and still 2 to 19 times the
  insertion rate after turning long insertions near read ends back into
  mismatches.)
* seqProf ran with `--max-mm 1`.  Its default (0.1) drops reads whose
  mismatches and indels exceed 10% of their aligned bases, as probably
  misplaced; once clipped ends are counted these are 0.3-1.2% of the reads.
  On the NovaSeqs they are mostly the runs' worst reads: a third of their
  bases carry the lowest quality bin (1-3% in the other reads), and so do
  about three quarters of their mismatches.  On the AVITI, the BGISEQ-500
  and the DNBSEQ-G400, 17-45% of their mismatches carry Q30 or more (4-10% in
  the other reads), so misplaced or chimeric reads are probably among them,
  and nothing in the data tells them apart from bad reads.  Keeping them all
  favors no read; the default filter gives the other bound (below).
  Otherwise seqProf's defaults: reported
  qualities, `--qual-from overlap`, MAPQ 30, variation mask on.  The files
  hold the `.` rows of its output.

The trusted regions are the parts of chr20 where the GIAB v5.0q benchmark
calls HG002 homozygous for the reference: the small-variant benchmark regions
minus every benchmark small variant and structural variant, each padded by
10 bp (55.9 Mb, `makeTrustedBed.py`; pieces under 50 bp dropped; the
primate-conserved exons of chr20, 30 kb, were left out too, which changes
nothing measurable).  The BGISEQ-500 reads are aligned to GRCh37, so its
trusted regions were made the same way from the GRCh37 version of the v5.0q
benchmark (55.8 Mb of chromosome 20).

What was measured, per base, on the trusted bases (first read / second read;
the indel columns are the rates art_illumina needs to reproduce the inserted
and deleted bases per base, i.e. the `-ir`/`-ir2` and `-dr`/`-dr2` defaults):

| -ss  | reads used    | mean quality  | substitutions     | predicted by the qualities | insertions (-ir)    | deletions (-dr)     |
|------|---------------|---------------|-------------------|----------------------------|---------------------|---------------------|
| NOV6 | 7.20M / 7.20M | 35.86 / 35.48 | 0.00334 / 0.00614 | 0.00222 / 0.00301          | 6.25e-6 / 8.04e-6   | 7.88e-6 / 9.87e-6   |
| NOVX | 4.35M / 4.35M | 38.82 / 38.75 | 0.00285 / 0.00401 | 0.00197 / 0.00227          | 8.16e-6 / 9.25e-6   | 8.82e-6 / 1.03e-5   |
| AVTI | 15.8M / 15.8M | 43.72 / 42.79 | 0.00080 / 0.00181 | 0.00063 / 0.00153          | 2.39e-6 / 2.31e-6   | 2.02e-6 / 1.77e-6   |
| BGI5 | 8.21M / 8.21M | 34.73 / 33.99 | 0.00330 / 0.00358 | 0.00261 / 0.00410          | 6.37e-6 / 4.32e-6   | 3.71e-6 / 4.76e-6   |
| G400 | 2.69M / 2.69M | 34.75 / 33.16 | 0.00404 / 0.0105  | 0.00297 / 0.00901          | 1.73e-5 / 2.48e-5   | 2.61e-5 / 3.3e-5    |

Counting every base of every read matters for the substitutions: a first
version of these profiles, which skipped soft-clipped bases and the reads
with more than 10% mismatches (and, for the BGISEQ-500, used reads that had
been through fastp's quality filter), measured 1.4 to 1.9 times fewer
(0.00192 / 0.00327 on the NovaSeq 6000).  The two compound: counting the
clipped bases makes some reads exceed 10% mismatches, which the default
filter then drops.  With every read kept, skipping the clipped bases would
hide 11-44% of the substitutions; with the filter, 2-10%.  With seqProf's
default filter (the other bound) the substitution rates are NOV6 0.0020 /
0.0033, NOVX 0.0019 / 0.0022, AVTI 0.00055 / 0.0011, BGI5 0.0023 / 0.0028
and G400 0.0037 / 0.0094, and the indel rates 1-21% lower.  The qualities and
the indel rates hardly move from the first version: the mean quality of a
cycle by 0.06 at most (0.08 and 0.2 on the BGISEQ-500's first and second
reads, now without fastp's filter), the indel rates by 7.3% at most (18% on
the BGISEQ-500).

Over all the reads, the qualities these instruments report are
over-confident: the substitution rate they predict is 49-86% of the measured
one, except on the BGISEQ-500's second read (115%), so 9 reads of 10; base-weighted, reported
qualities are 0.3-6.5 Q above the measured error rate (most on the AVITI,
whose Q45 bases err as Q38.6-40 when every read is counted).  Without the
0.3-1.2% of error-dense reads they range from 2 Q over-confident to 3 Q
under-confident, so most of the miscalibration sits in a small set of reads
whose high qualities are wrong.  The profiles keep the qualities as reported (as
ART's do).  seqSim draws a substitution with the probability a quality
states, N calls' qualities included (seqProf does not count N calls as
substitutions), so reads simulated with these profiles carry 50-86% of the
measured substitution rate on the NovaSeqs and the DNBSEQ-G400 and 108-139%
on the AVITI and the BGISEQ-500 (first read / second read: NOV6 0.0023 /
0.0031, NOVX 0.0022 / 0.0026, AVTI 0.00095 / 0.0019, BGI5 0.0036 / 0.0050,
G400 0.0030 / 0.0090).  `seqProf --recal` makes a profile whose qualities
follow the measured rates instead.  The NovaSeq qualities are binned (2, mostly on N
calls, 11, 25, 37 on the 6000; 9, 24, 40 on the X, with 0 for N calls); the
others are not (1 to 45 on the AVITI, 4 to 38 on the BGISEQ-500, 2 to 40 on
the DNBSEQ-G400).

The measured indel rates are the defaults of
`seqSim -ss NOV6|NOVX|AVTI|BGI5|G400`: 11 to 23 times lower than
art_illumina's fixed defaults on the NovaSeqs, 14 to 48 times lower on the
BGISEQ-500, 4 to 7 times lower on the DNBSEQ-G400 and 38 to 130 times lower
on the AVITI (ART's were estimated on 35 bp reads of 2010).  They are those
of the local alignment: an indel within a few bases of a read end, which
bwa-mem clips and `unclip.py` turns into mismatches, is not counted.

The substitutions of these runs are not uniform over the three other bases
(on the NovaSeq 6000, for instance, C>A, T>A, G>T, T>G and A>C dominate; C>T
and G>A are rare; on the BGISEQ-500 the second read's errors fall mostly on a
reference A, A>G most of all; on the DNBSEQ-G400, C>G and G>C stand out, with
T>A and, on the second read, G>A), and ART's model, which seqSim follows,
draws them uniformly: the qualities, and so the substitution rate along the
read, are reproduced, the substitution spectrum is not.

These five profiles are not ART's: they were made for gargammel, from
public data, and are distributed with it under its license.
