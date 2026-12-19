Figures of seqSim's built-in profiles
=====================================

One figure per built-in sequencing system (`seqSim -ss`) and read length,
and three overviews. Every figure shows the following:

* **Quality by cycle:** the quality-score distribution at each cycle, first
  and second read.
* **Quality-score distribution:** all cycles pooled, with the mean quality
  and the substitution rate seqSim gets from the profile (the mean of
  10^(-q/10)).
* **Substitution matrices:** reference base to read base, per reference base,
  in read orientation, as seqSim produces them. For the ART systems they are
  flat by construction (e/3 in every cell). For the measured systems seqSim
  follows the measured error model.
* **Substitution rate along the read:** the rate the profile gives seqSim at
  each cycle.
* **Indels:** for the ART systems, art_illumina's model: 1 bp indels at fixed
  per-base rates.

For the five systems measured on Genome in a Bottle HG002 reads (NOV6, NOVX,
AVTI, BGI5, G400), the figures add the following, observed in HG002 and in
reads seqSim simulated with the built-in profile and error model:

* **Observed substitution matrices.**
* **Substitution rate along the read:** HG002 reads (solid), seqSim reads
  (dashed) and the expectation from the profile (dotted).
* **The 12 substitution types along the read** (HG002).
* **Quality calibration:** the error rate measured at each quality. For HG002
  it is shown at the qualities the instrument reported. For the seqSim reads
  it is shown at the calibrated qualities seqSim draws, which fall on the
  diagonal.
* **Insertion and deletion lengths, and their rates along the read.** seqSim
  places indels uniformly along the read, so its model does not reproduce
  the patterns HG002 shows along the read:
  * on the NovaSeqs and the DNBSEQ-G400 the rates are lower in the first
    10-20 cycles, which the seqSim reads show only in part, so not all of it
    comes from the aligner missing indels near the read ends;
  * on the BGISEQ-500, the first read has more insertions in its first and
    last ten cycles, and both reads have more deletions, and the second more
    insertions, in their last ten cycles;
  * the AVITI's rates are low (about one event per million bases) and nearly
    flat, except for a rise in the last ten cycles of the second read.

Colors are reads (R1 blue, R2 orange). Line styles are sources: HG002 solid
with filled points, seqSim reads dashed with open points, and the profile's
expectation dotted.

| System | Figure |
|---|---|
| NovaSeq 6000, 151 bp | [NOV6_151bp.png](NOV6_151bp.png) |
| NovaSeq X, 150 bp | [NOVX_150bp.png](NOVX_150bp.png) |
| Element AVITI, 150 bp | [AVTI_150bp.png](AVTI_150bp.png) |
| BGISEQ-500, 100 bp | [BGI5_100bp.png](BGI5_100bp.png) |
| DNBSEQ-G400, 150 bp | [G400_150bp.png](G400_150bp.png) |
| Genome Analyzer I, 36 and 44 bp | [GA1_36bp.png](GA1_36bp.png), [GA1_44bp.png](GA1_44bp.png) |
| Genome Analyzer II, 50 and 75 bp | [GA2_50bp.png](GA2_50bp.png), [GA2_75bp.png](GA2_75bp.png) |
| HiSeq 1000, 100 bp | [HS10_100bp.png](HS10_100bp.png) |
| HiSeq 2000, 100 bp | [HS20_100bp.png](HS20_100bp.png) |
| HiSeq 2500, 125 and 150 bp | [HS25_125bp.png](HS25_125bp.png), [HS25_150bp.png](HS25_150bp.png) |
| HiSeqX v2.5 PCR free, 150 bp | [HSXn_150bp.png](HSXn_150bp.png) |
| HiSeqX v2.5 TruSeq, 150 bp | [HSXt_150bp.png](HSXt_150bp.png) |
| MiniSeq TruSeq, 50 bp | [MinS_50bp.png](MinS_50bp.png) |
| MiSeq v1, 250 bp | [MSv1_250bp.png](MSv1_250bp.png) |
| MiSeq v3, 250 bp | [MSv3_250bp.png](MSv3_250bp.png) |
| NextSeq 500 v2, 75 bp | [NS50_75bp.png](NS50_75bp.png) |

The three overviews:

* [overview_quality.png](overview_quality.png): the quality distribution of every profile.
* [overview_substitutions.png](overview_substitutions.png): observed and simulated substitution matrices of the measured systems.
* [overview_calibration.png](overview_calibration.png): the quality calibration of the measured systems.

All of these are also in one PDF, [seqsim_profiles.pdf](seqsim_profiles.pdf).
The numbers plotted are in the TSV files of this directory.

![NovaSeq 6000](NOV6_151bp.png)

![quality calibration](overview_calibration.png)

Data and how to make them again
-------------------------------

`data/` holds seqProf's outputs for the measured systems:

* `SYS.observed.stats.tsv` and `SYS.observed.log`: the HG002 reads, as in
  `../giab/make_giab_profiles.sh`: chr20 trusted regions (GIAB v5.0q
  benchmark regions without HG002's variants), seqProf `--max-mm 1`.
* `SYS.simulated.stats.tsv` and `SYS.simulated.log`: 1.5 million pairs that
  `seqSim -ss SYS -p --seed 1` simulated from 300-500 bp fragments of chr20
  (GRCh38). They were aligned with `bwa mem`, their soft clips undone, and
  profiled by `seqProf --max-mm 1` over the same chr20 regions on GRCh38.

The figures need Python 3 with matplotlib and numpy:

    python3 profile_figures.py ../.. data .

Add `--svg` for SVG copies.
