gargammel release notes
=====================================================================================

Unreleased
-------------------------------------------------------------------------------------

### Profiles measured on HG002: `-ss NOV6`, `NOVX`, `AVTI`, `BGI5`, `G400`
* seqSim and gargammel.pl accept five new systems, whose quality profiles were measured with seqProf on public runs of the Genome in a Bottle sample HG002, over the 55.9 Mb of chr20 where the GIAB v5.0q benchmark calls HG002 homozygous for the reference: `NOV6` (NovaSeq 6000, up to 151 bp), `NOVX` (NovaSeq X, 150 bp), `AVTI` (Element AVITI, 150 bp), `BGI5` (BGISEQ-500, 100 bp, measured on GRCh37) and `G400` (DNBSEQ-G400, 150 bp); the last two are the first DNA-nanoball (BGI/MGI) sequencers among the built-in systems. The data and the measurements are in `src/seqsim_profiles/README.md`, the commands in `src/seqsim_profiles/giab/make_giab_profiles.sh`.
* Every base of every read is counted: the pairs are chosen without looking at mismatches, qualities or clips (`giab/pairsel.py`), soft-clipped read ends are compared with the reference base for base (`giab/unclip.py`), and no read is dropped for having many mismatches (`seqProf --max-mm 1`). A first version of the four earlier profiles, which skipped clipped bases and such reads, measured a third to a half fewer substitutions; the qualities and indel rates hardly changed.
* The qualities are calibrated: a simulated base of quality Q is wrong with probability 10^(-Q/10). The qualities the instruments report are over-confident in these runs (they predict 49-86% of the measured substitution rate, all but the BGISEQ-500's second read), so the profiles were made with `seqProf --recal` (each quality of each cycle given its measured error rate) and the new `--no-ncalls` (N calls left out of the quality distributions: seqSim writes no N, and would turn their low qualities into substitutions).
* Each comes with a measured error model (next section), used by default: the substitution types, and insertion and deletion events with their measured rates and lengths. `--art-errors` gives art_illumina's model instead, with the rates of inserted and deleted bases measured in the same data as its per-base indel rates: 11 to 23 times lower than art_illumina's fixed defaults on the NovaSeqs, 14 to 48 times lower on the BGISEQ-500, 4 to 7 times lower on the DNBSEQ-G400, 38 to 130 times lower on the AVITI. The eleven ART systems keep art_illumina's model and defaults, so their reads are unchanged.
* Checked by simulation (1.5 million pairs per system from chr20, aligned and profiled as the real reads): 100-104% of the measured substitution rate, each of the 12 substitution types at 99-105% of its measured rate, qualities within 0.02-0.13 Q of their measured error rate, 89-101% of the measured indel event rates (80-81% on the AVITI's first read, from about 100 simulated events of each kind) with length distributions close to the measured ones (mean lengths within 15%).
* art_illumina has no built-in profile for them: with `--sim art`, gargammel.pl gives it the profile files and the art_illumina indel rates, and warns that the reads do not follow the measured error model; they are byte-for-byte those of `seqSim -ss X --art-errors`.

### seqSim: measured error models (`--errmodel`, `--art-errors`)
* seqSim can draw errors from an error model measured by seqProf instead of art_illumina's (uniform substitutions, 1 bp indels): a base of quality Q with template base `a` is wrong with probability f_a x 10^(-Q/10), f_a being `a`'s measured error rate over the mean one (so a quality keeps its meaning over the measured base composition), and becomes `b` in the measured proportions of `a`>`b`; insertion and deletion events come at their measured rates per base, with their measured length distributions. A read with deletions reads on into the rest of the fragment and the adapter, so it keeps its length.
* `-ss NOV6`, `NOVX`, `AVTI`, `BGI5` and `G400` use their built-in models (sixth column of `seqSim --profiles`); `--errmodel FILE` uses any model with any profile; `--art-errors` turns the model off. With a model, `-ir`/`-dr`/`-ir2`/`-dr2` set event rates (lengths from the model), `--noindel` sets them to 0, and `-k` caps the number of events per read. `gargammel.pl --profile-prefix P` passes `Perrmodel.txt` to seqSim when it exists. The model path is as fast as art_illumina's.
* seqProf writes the model as `[prefix]errmodel.txt` (bases compared and substitutions by type, insertion and deletion events by length, per read), adds an `#INDEL` section (events by length) to its statistics and the mean event lengths to its summary, and gains `--no-ncalls`. Its other outputs are unchanged.
* Without a model (every art_illumina system, `-1`/`-2` without `--errmodel`, `--art-errors`), seqSim's reads are byte-for-byte those of earlier versions.
* The README describes a check of the NovaSeq and AVITI profiles on the coding sequence of human proteins conserved across ten primates (without a truth set, seqProf's variation mask gives the profile GIAB's truth gives).

### Faster, with the same output
fragSim, deamSim, adptSim, seqSim and gargammel.pl are faster, and for the same arguments and seed every file they write is byte-for-byte what 1.3.0 writes (the gzip and BAM files included), as are the exit codes and the messages, progress lines aside. The random draws are the same, in the same order; only how the work around them is done changed. Measured on hg38 chr21, 1M fragments, one core, median of 5 runs (baseline 1.3.0 -> now):

| program | run | 1.3.0 | now |
|---|---|---|---|
| fragSim | `-f sizefreq -m 30 -M 150 -uniq -tag` (as gargammel.pl calls it) | 4.0 s | 1.4 s |
| fragSim | `-s sizedist --comp dnacomp.txt --dist 1` | 9.2 s | 2.7 s |
| fragSim | a genome in 11,678 contigs | 9.4 s | 1.2 s |
| deamSim | `-damage` (Briggs) | 3.0 s | 1.3 s |
| deamSim | `-matfile single-` | 4.5 s | 2.4 s |
| adptSim | `-artp`, plain | 3.7 s | 1.0 s |
| seqSim | `-ss HS25 -p -l 75`, plain output | 1.18 s | 0.93 s |
| seqSim | single-end, `-l 100`, plain output | 0.74 s | 0.46 s |
| gargammel.pl | 1M fragments, three groups, damage, default `--threads 2` | 30.9 s | 18.8 s |

Where a gzip or BAM file is written, compressing it is most of the time, and the compressed bytes must not change, so the gain there is smaller (a few percent for seqSim with `-gz`).

* fragSim: the sequence is copied from the memory-mapped FASTA line by line instead of base by base, the contig of a drawn position and the length of a `-f` draw are found by binary search instead of a linear scan, reverse complements and base checks go through tables, deflines are built without stringstreams, and the output is written in 1 MB blocks instead of flushed after every record (it is flushed before every message on stderr, so the two still interleave as before).
* deamSim: buffered output and a lighter FASTA reader (same blocks read from gzip input), the cumulative probabilities of the matrix models (`-matfile`, `-profile`, methylation) computed once per row instead of for every base, and an inline copy of glibc's `rand()`, the generator behind the draws, used only with `--seed` and only after checking at start-up that it gives the same numbers as the C library's (otherwise `rand()` is called as before).
* adptSim: its own FASTA reader, upper-casing and reverse-complementing in one pass, padding in place, buffered output, and each gzipped output compressed in a thread of its own (the same zlib calls on the same bytes, so the same gzip file).
* seqSim: ART's random number generator computes its values in blocks, the indel draws compare several values at once, qualities and errors are drawn and written in one pass, and FASTQ records go straight into the output buffer. The draws are the same; `-t` still gives the same bytes whatever its value.
* gargammel.pl: each damage stage (deamSim) runs alongside the fragSim stage that feeds it, and the three groups (endogenous, bacterial, contaminant) overlap, within the limit set by `--threads` (1 restores the old one-after-the-other order). Each file is still written as before, by the same commands, so its bytes are the same; a no-damage run copies the gzipped fragments instead of decompressing and recompressing them, when that gives the same bytes. TERM and HUP now stop the running commands and remove gargammel.pl's temporary directory before gargammel.pl dies by the signal, where 1.3.0 left its commands running; an INT or QUIT sent to the gargammel.pl process alone (not from the terminal) now stops the run, where 1.3.0 ignored it. A Ctrl-C behaves as before.
* Each program has a differential test, `tests/speed/compare_*.sh`, that runs it and a reference build over a matrix of options, inputs and seeds and compares everything they write with cmp: together about 5,200 comparisons, none differing.
* Pre-existing bugs whose fix would change the output were left alone, and are listed here instead:
  * deamSim `-mat` and `-mapdamage` (without `-matfile`/`-profile`) read past the end of the damage matrix for fragments longer than its rows, so the damage of the bases beyond comes from whatever memory lies there. With FASTA input and output, as gargammel.pl uses it, the reads were the same from run to run in our tests, but they may differ between builds or machines; with BAM input or output, or a damaged gzip input, the same command and seed gave different reads from one run to the next.
  * fragSim loops forever on a fragment longer than its contig without `--circ`, and dies with SIGFPE on an empty contig.
* `make -j` could fail in a clean tree (several targets ran `make -C src` at once); use `make` or `make -C src -j4`.

1.3.1
-------------------------------------------------------------------------------------

A bug-fix release. Nothing changes in the reads.

### Fixed: seqSim accepted a truncated gzip input with zlib 1.3.2
seqSim reported a gzip file cut short ("unexpected end of file") only when the read that returned 0 bytes showed the error. zlib 1.3.2 raises it on the read that returns the last bytes and clears it before the next call, so with that zlib a truncated FASTA.gz was read as if it were complete and seqSim exited with 0. The error is now checked after every read, for the input and for a gzipped quality profile (`-qs`/`-qs2` profile files). With zlib 1.3.1 and earlier the behavior is unchanged: the run stops with "the input ... is truncated or corrupt".

### Tests
The test that creates the same genomes in another order copies the `.fai` files as well, so it no longer needs samtools (the Bioconda build has none).

1.3.0
-------------------------------------------------------------------------------------

A feature release. gargammel no longer needs ART: the new program seqSim adds the adapters and simulates the
sequencing in one step and gives the same reads as adptSim followed by art_illumina for the same `--seed`.
seqProf builds quality profiles from your own data. The damage model, fragSim and deamSim are unchanged.
If you build with `make`, nothing is downloaded beyond libgab and bamtools; `make art` and `--sim art` still work in this release.

### Changed: the files of a directory are taken in sorted order, and a given --seed gives other reads than 1.2.1
The lists of the FASTA files of `endo/`, `cont/`, `bact/` and of the cell directories were returned in the order `readdir()` gave them, which depends on the file system (ext4 hashes the names, tmpfs lists the newest file first, ZFS and Lustre have their own order). Three things followed that order:
* the seeds: gargammel.pl hands out `seed + counter` to fragSim and deamSim in turn, so which genome got which seed depended on the listing;
* the genome of each contaminant fragment, drawn by walking the cumulative sizes of `cont/` in listing order, so the number of fragments per genome changed (the expected abundances did not);
* with a diploid `endo/`, which file became haplotype 1 and which haplotype 2.

So the same command with the same `--seed` could give different reads on another file system, in a copy of the input folder, or when the files had been created in another order. The lists are now sorted by file name. The reads of a run are the same wherever the folder is, and a copy made in any order gives the same reads. For a directory with more than one FASTA file, the reads for a given `--seed` are not those of 1.2.1 and earlier (a directory of one file is unchanged). `bact/list` counts were not affected: they already followed the order of the lines of `list` (see 1.2.0 and 1.2.1). Tests: the same genomes created in opposite order give the same commands and the same reads.

### Fixed: art_illumina could hang (--sim art)
In the patched art_illumina, the loops that place deletions (`get_indel` and `get_indel_2` in `seqRead.cpp`) never ended when the draw selected a table entry that asks for more deletions than there are free positions in the read (1 to `read_len`-2, not already holding an insertion). This needs a random draw of exactly 0, about 2e-9 per read pair, one in 5e8 pairs: a run of 75bp reads hung after 1.2 million of them. Such an entry is now skipped after the draw, so the random stream, and the reads of every run that did not hang, are unchanged. seqSim already did this. The fix is in `patches/art_illumina_gargammel.patch`; a build harness that forces the draw hangs the old patched code and returns with the new one.

### gargammel.pl: -qs and -qs2 with --sim art
art_illumina keeps 80 entries for the error probability of the qualities and clamps shifted qualities only at 93, so a quality of 80 or more (a profile quality of up to 42 plus a shift of more than 37) reads past the end of the table. `--sim art` now refuses `-qs` and `-qs2` above 37. seqSim, the default, takes up to 93.

### seqSim: an error while writing no longer aborts
When an error happened after an output was opened (for example out of memory in a compression thread), the destructor of the output tried to flush again and a failed block's error was thrown from inside it, ending in `std::terminate` and a core dump. Now seqSim reports the error, and lists every output opened and not completed as incomplete.

### Documentation
README: the order of the files, the `--threads` default and how to share a machine or a Slurm allocation between runs, and a note on leeHom (`--seed`, which also makes its output independent of `-t`).

### The default simulator is now seqSim, and `make` no longer builds ART
* gargammel.pl adds the adapters and simulates the sequencing with seqSim (`--sim seqsim`) whenever `src/seqSim` is built, which `make` does. seqSim gives the same reads as adptSim followed by art_illumina for the same `--seed` (byte for byte), so switching to seqSim does not change the reads (except where art_illumina would have stopped with an error, see below); it is faster and writes no `_a.fa.gz` amplicon file.
* `make` builds the programs in `src/` (seqSim and seqProf included) and no longer downloads or builds ART, so the default build downloads nothing beyond libgab and bamtools, and needs no GSL.
* To get the old behavior: `make art` downloads, patches and builds ART as before, and `gargammel.pl --sim art` then runs adptSim and art_illumina. `--sim art` is kept for this release and may be removed in a later one. Without seqSim built, gargammel.pl falls back to `--sim art`.
* `make noart` and `make static-noart` still work, as aliases of `make` and `make static`. `make static` no longer includes ART; `make static-art` adds a static art_illumina.

### seqSim: adapters and sequencing errors without ART
* New program `src/seqSim`. It does what adptSim followed by art_illumina does: it adds the adapters to deamSim's fragments, or reads adptSim's amplicons with `-amp`, and simulates single- or paired-end reads with ART's quality profiles, substitutions and indels. It covers all eleven `-ss` systems (GA1, GA2, HS10, HS20, HS25, HSXn, HSXt, MinS, MSv1, MSv3, NS50) and custom `-1`/`-2` profiles.
* For the same amplicons and seed, its FASTQ is byte-for-byte that of the patched art_illumina. This was checked on all eleven systems, single- and paired-end, with and without indels. From the fragments, with `--adptseed` set to adptSim's seed, it is byte-for-byte that of adptSim followed by art_illumina.
* It needs only a C++11 compiler and zlib, and nothing is downloaded. The ART profiles are embedded in the binary from `src/seqsim_profiles/`. It builds statically and for aarch64. A cross-compiled static binary writes the same reads under qemu.
* 2.5 to 3.3 times faster than adptSim plus art_illumina on one core, because there is no amplicon file in between. Its read simulation alone is about twice as fast as art_illumina's. With `-t 4`, which compresses the output on several threads, it is 10 times faster.
* seqSim is derived from ART (GPL-3, Copyright (c) 2008-2016 Weichun Huang). Please cite ART (Huang et al., Bioinformatics 2012) when you use it.
* Where art_illumina stops with "the number of bases is not equal to the number of quality scores" (indels that leave an amplicon too short for the read, rarer than one read in a billion at the default rates), seqSim draws the indels again and reports it, even with `-q`. A pair dropped for its Ns is dropped before that, as in art_illumina, so the two stay in step.
* A truncated gzipped input is an error; an error after the output was opened says that the output is incomplete; `-o /dev/null` (or another device or FIFO) is written to as is; the build takes `CPPFLAGS`, `CXXFLAGS` and `LDFLAGS` from the environment.

### seqProf: quality profiles from your own data
* New program `src/seqProf`. From coordinate-sorted BAM files, the reference and a BED of trusted regions, it writes ART-format quality profiles (`[prefix]R1.txt`, `[prefix]R2.txt`) for art_illumina `-1`/`-2` and seqSim, per-cycle and per-quality statistics, and a summary with the substitution and indel rates and the matching `-ir`/`-dr` values. Reverse reads are put back in sequencing order, first and second reads are profiled apart, and likely variants in the trusted regions are masked. `--recal` rewrites qualities the observed errors contradict.
* New script `src/makeTrustedBed.py`: combines BED and VCF tracks (mappability, repeats, known variants...) into seqProf's trusted regions, with bedtools or in pure Python.
* Checked in a closed loop: profiles learned from art_illumina reads match the profiles compiled into art_illumina up to sampling noise. For HS25 at 150bp these are `HiSeq2500L150R[12]filter.txt`; the `HiSeq2500L150R[12].txt` files next to them in ART's `Illumina_profiles/` are 1.0 and 1.9 quality units lower.
* Robustness: reads longer than `--max-readlen` (10,000 bases with hard clips) are skipped and counted, the per-length statistics are bounded in memory, a stale `.fai` is detected and ignored (an index without the empty contigs of the FASTA, as samtools writes it, is not stale), numeric options are parsed strictly (a value that is not a number, or out of range, is an error: `--max-depth -1` and `--mapq` above 255 are refused, where earlier development versions of seqProf took them), and with `--no-mask` unsorted input keeps the contigs it comes back to in memory (up to 1 GB).
* `tests/test_seqProf.sh` (needs samtools).

### gargammel.pl: --sim seqsim|art
* `--sim seqsim` runs seqSim on `_d.fa.gz` in place of adptSim and art_illumina, and writes no `_a.fa.gz`. `--sim art` keeps the previous pipeline.
* `seqsim` is the default (see above).
* For the same `--seed` both give the same reads, including with `--noindel`, `-qs`/`-qs2` and `-se`.
* `--threads N` (default 2, at least 1) is passed to seqSim as `-t N`, the threads that compress each output file; the reads do not depend on it. It is ignored, with a warning, with `--sim art`.

### gargammel.pl: every -ss system, and your own profiles
* `-ss` accepts all eleven systems of art_illumina and seqSim: GA1, HS10, HSXn, MinS (single-end only) and NS50 as well as GA2, HS20, HS25, HSXt, MSv1 and MSv3, with either `--sim`. The longest read length is the longest profile of the system, for single- and paired-end reads alike (GA2 and HS25 single-end reads were limited to 50bp and 125bp before, although art_illumina takes 75bp and 150bp). Without `-rl`, GA1 and MinS use their longest read length instead of the default 75bp.
* `--profile-prefix PREFIX` uses `PREFIXR1.txt` (and `PREFIXR2.txt` for paired-end reads), such as seqProf writes, in place of a built-in profile, with either `--sim`.

### Build
* `make` also builds seqSim and seqProf, and no longer ART (see above); `make art` builds ART alone. `make static` also covers seqSim and seqProf.

### gargammel.pl: bacterial contaminant files
* A FASTA file in `bact/` that is not in `bact/list` receives no fragments. gargammel.pl now prints a warning naming it, instead of ignoring it silently.
* Two debugging `print` lines that wrote every list/file comparison to standard output were removed.

### gargammel.pl: file names with spaces
* File names and other values given on the command line (input directory and its FASTA files, `-o`, `--profile-prefix`, `-s`, `-f`, `-matfile`, `-mapdamage`...) are shell-quoted in the commands gargammel.pl runs, so names with spaces or quotes work. A name that needs no quoting is printed as is, so `--mock` output is unchanged for ordinary names.

1.2.1
-------------------------------------------------------------------------------------

A bug-fix release for fragSim, plus empirical damage and fragment length profiles.
The damage model, deamSim, art_illumina and the gargammel.pl wrapper are unchanged.

### Note on 1.2.0: bacterial abundances in bact/list went to the wrong genomes before it
The fragments drawn for each line of `bact/list` were credited to the FASTA at the same *position* in directory-read order, not to the file named on that line. Whenever the order of `list` differed from the order in which the filesystem returns the files (which is neither alphabetical nor the same across filesystems), the per-genome abundances were permuted. A FASTA in `bact/` that was not in `list` could also receive another genome's share. The total number of fragments was unaffected, and the log printed the weights in list order, so nothing in the output showed the problem. In a toy run with weights 0.70/0.20/0.07/0.03, the 0.70 genome received 3% of the fragments and the 0.03 genome 70%.

1.2.0 maps each line of `list` to its own file. A FASTA in `bact/` that is not in `list` still receives no fragments; the per-file counts are printed at the end of the run,. The bug is in gargammel 1.1.4 and earlier and was fixed in 1.2.0 (commit 06e1b56, 2026-08-04). Any bacterial simulation made with a `list` file by those versions may have permuted abundances; read totals, fragment lengths and damage are not affected.

### fragSim: gzipped FASTA input works again
Given a `.gz` reference, fragSim 1.2.0 aborted with `*** buffer overflow detected ***` while creating its temporary uncompressed copy. Fixed:

* the temporary file name buffer is now sized for its terminator;
* fragSim exits with an error if the `.gz` file cannot be opened;
* the `.fai` index for the temporary copy is built while decompressing, so a `<file>.gz.fai` is no longer needed.

Fragments drawn from a gzipped reference are identical to those drawn from the same reference uncompressed, for the same seed.

### fragSim --circ: the last base of the chromosome is no longer dropped
When a fragment wrapped past the end of a circular chromosome, the last base before the junction was missing, so the fragment did not match the chromosome. On a 40 bp test chromosome with 15 bp fragments, 1.2.0 produced 332 such fragments out of 1000; 1.2.1 produces none. Fragments that do not wrap are unaffected. A test for this was added.

### fragSim -f: frequencies or counts
The second column of the `-f` file may now hold integer counts as well as frequencies. The values are normalized, so they no longer have to sum to 1. Columns may be separated by any whitespace, blank lines are skipped, and lengths below 1 and negative values are rejected with an error.

### adptSim: builds against current libgab
The Makefile clones the current libgab, and libgab 1.1.0 removed the `srandCalled` global that adptSim 1.2.0 set. A fresh 1.2.0 clone therefore no longer compiles (`'srandCalled' was not declared in this scope`). adptSim now uses the libgab 1.1.0 interface. With `--seed`, output is identical to 1.2.0, including the random padding for fragments shorter than the read length.

### Empirical damage and fragment-length profiles
`examples_damage_inserts/` holds files for seven published ancient human genomes (ATP2, I1072, Ust_Ishim, cth842, irk034, prs012, sf12):

* 5' and 3' damage profiles over 20 bases (`<sample>.5p.prof`, `<sample>.3p.prof`), for `deamSim -profile`;
* fragment length distributions (`<sample>.isize.gz`, as `length count`, which `-f` takes as is);
* PDF plots of both.

The README describes the samples and how the files were made. `ancient_DNA_examples_README.md` gives the references.

### Build
* The Makefile downloads the ART tarball with `?dl=1`. Dropbox now serves an HTML preview page for `?dl=0`, which made `tar` fail on a fresh clone with "not in gzip format".

### Tests
`make test` now runs 310 checks.


1.1.5
-------------------------------------------------------------------------------------

This release corrects the implementation of the Briggs model and a long-standing
indel bug in the bundled read simulator, makes a whole simulation reproducible
from a single seed, and ships a patched art_illumina that is several times
faster and can read and write compressed streams.

**This release changes the reads you get.** Two corrections are responsible,
and both are deliberate:

* the damage at the terminal positions was too high by a factor of two under
  `-damage`, and is now roughly half what it was for the same parameters.
  Earlier simulations can still be reproduced exactly with `-damagelegacy`;
* sequencing indels were essentially absent — 0.003% of reads instead of the
  ~1.5% the ART parameters imply — and now appear at the rate asked for.

Both are switchable: `-damagelegacy` restores the old damage model and
`--noindel` turns the sequencing indels back off, so passing the two together
puts 1.1.5 back on the code path 1.1.4 used, and its output is comparable with
what you measured before. Note that this is not bit-for-bit reproduction of a
particular old run: nothing before 1.1.5 was seedable, so the random stream
behind an existing pre-1.1.5 dataset cannot be recovered.


### The Briggs model is now implemented as described in the paper

`-damage v,l,d,s` simulates the model of Briggs et al. (2007). Two aspects of
it were implemented incorrectly up to 1.1.4:

* **Overhangs were drawn at both ends unconditionally.** Briggs et al. assume
  an overhang is equally likely to leave the 5' or the 3' strand protruding,
  and that the blunt-end repair step of the library preparation fills in the 3'
  overhangs while leaving the 5' ones, so each end of a molecule carries an
  observable single-stranded region only half of the time. gargammel drew a
  geometric overhang at both ends every time, which doubled the rate of C->T
  and G->A at the terminal positions. With the maximum likelihood estimates of
  Briggs et al. (`-damage 0.024,0.36,0.0097,0.68`) the 5'-most C->T rate came
  out at 44% instead of the ~21% reported in that paper.

* **The nick was placed geometrically, and looked for inside the overhangs.**
  Briggs et al. note that molecules carrying a second nick on the opposite
  strand are lost during the nick repair, which "causes the distribution of
  first nicks in the sequenced fragments to be uniform rather than geometric".
  A nick falling inside a single-stranded overhang merely shortens it and is
  not observable. Placing it geometrically and scanning across the overhangs
  shifted the C->T/G->A crossover in the interior of the molecule towards the
  5' end. The size of this effect is bounded by `d`, so it is much smaller than
  the one above.

Simulated with the estimates of Briggs et al., the C->T rate by distance from
the 5' end is now:

    position from 5' end     1      2      3      4      5      6
    1.1.5                    0.215  0.143  0.099  0.067  0.043  0.033
    1.1.4 and earlier        0.440  0.277  0.186  0.119  0.078  0.056

The first column is the ~21% of the paper. The 3' G->A rates are the mirror
image of these, as they should be.

`doc/briggs_model_note.tex` derives both corrections step by step, and the
README now has a section describing the model itself: what the four parameters
mean, why the damage concentrates at the ends, and why a double-stranded
library shows C->T at the 5' end and G->A at the 3' end.

**Reproducing older simulations.** `deamSim -damagelegacy v,l,d,s` takes the
same four parameters and restores the previous behavior exactly.
`gargammel.pl --damagelegacy` switches every `-damage*` option at once. This
exists only for reproducing published runs; use `-damage` for new work.


### Reproducible simulations from a single seed

`gargammel.pl --seed [int]` makes a whole run byte-reproducible: two runs with
the same seed and the same arguments produce identical output. Without it,
every run is seeded from the clock, exactly as before.

The wrapper seeds its own draws — it splits the requested number of fragments
over the input genomes at random — and hands each of fragSim, deamSim, adptSim
and art a *separate* seed derived from the master one, so the sub-programs do
not share a random stream. Each of them also takes its own `--seed` (`-rs` for
art) if you drive it directly.

Making this hold required two changes:

* **adptSim now takes `--seed`.** It pads fragments shorter than the read
  length with random bases, and that padding came from a clock-seeded
  generator, which was on its own enough to make a run irreproducible.

* **art_illumina now carries its own random number generator** rather than
  calling the one in the C library. It reproduces glibc's `rand()` exactly, so
  runs match results from earlier versions on Linux, and art_illumina on its
  own now gives the same reads from the same seed on Linux and on macOS.

That cross-platform guarantee covers art_illumina only. fragSim, deamSim and
adptSim still draw through `rand`, `drand48` and `std::default_random_engine`,
all of which differ between implementations, so a whole gargammel run with a
fixed seed reproduces on the same machine and toolchain, not across platforms.


### A faster art_illumina, with gzip and pipe support

ART is the slowest stage of the pipeline. The copy gargammel builds is now
patched — see `patches/art_illumina_gargammel.patch`, applied by the Makefile
when ART is unpacked — and runs several times faster than the stock version.
Measured against a stock art_illumina built from the same tarball:

| run | stock | patched |
|---|---|---|
| 200k amplicons, paired-end, 75bp, HS25 | 7.3s | 0.9s |
| 200k amplicons, single-end, 75bp, HS25 | 4.0s | 0.5s |
| 100k amplicons, paired-end, 250bp, MSv3 | 9.2s | 1.5s |

Every part of the patch except the indel fix below leaves the reads untouched:
run the patched and the stock version with the same seed and `-ir 0 -dr 0 -ir2 0
-dr2 0` and the FASTQ files are byte-identical.

The patch also gives art_illumina compressed and non-seekable I/O:

* gzipped FASTA input is detected and decompressed with no flag;
* `-gz` (and `-gzl [1-9]` for the level) compresses the FASTQ/ALN/SAM output;
* `-i` and the new `--fq1`, `--fq2`, `--aln1`, `--aln2` and `--samFile` options
  accept `-`, `/dev/stdin`, `/dev/stdout`, `/dev/fd/N` and `fd:N`, so ART can
  be put in the middle of a pipeline. When the reads go to stdout the run
  summary goes to stderr instead, so the two never mix.

Building an ALN or SAM header needs a second pass over the reference, which is
impossible on a pipe; ART now says so rather than writing a headerless file, so
use `-na` without `-sam` when reading from stdin.


### Sequencing indels are now simulated at the rate ART is asked for

art_illumina takes an insertion and a deletion rate per base (`-ir`, `-dr`, and
`-ir2`/`-dr2` for the second read; the defaults are 9e-5 and 1.1e-4). Those
rates were not being realized: at 75bp, 0.003% of reads carried an indel rather
than the ~1.5% the parameters imply, roughly 250x too few. In practice
gargammel simulated substitution errors and nothing else.

The cause is in `set_rate()` in ART's `seqRead.h`, which builds the table
`get_indel()` uses to decide how many indels a read gets. Reading that table
from the top down, index `i` places `i+1` indels, so index `i` has to hold
P(X >= i+1). The loop filling it started at `i=1` and stored
`gsl_cdf_binomial_Q(i, p, read_len)` = P(X > i), so index `i` actually held
P(X >= i+2): placing a *single* indel was gated on the probability of needing
*two*. The `i=0` term was computed, used to seed the loop's cutoff accumulator,
then overwritten without ever being stored. The patch starts the table at
`i=0`.

Measured on 200,000 amplicons at 75bp, reads carrying an indel:

| | rate |
|---|---|
| 1.1.4 and earlier | 0.003% |
| 1.1.5 | 1.277% |
| nominal, from `-ir`/`-dr` | ~1.5% |

As an independent check, `art_modern` 1.5.1 — a separate reimplementation of
ART by YU Zhejian, which does not have this bug — gives 1.275% on the same
input.

The rates are art_illumina's own, per base: 9e-5 insertions and 1.1e-4
deletions on the forward read, 1.5e-4 and 2.3e-4 on the reverse. The ART paper
says only that they "were derived from 35 bp reads aligned with our modified
ACANA alignment tool" and does not publish the values; they are hardcoded with
no comment. They are therefore not tied to the platform chosen with `-ss` — the
substitution errors are, since those come from the empirical quality profile —
and the chance of a read carrying one rises with `-rl`, the rate being per
base. Use `-ir`/`-dr`/`-ir2`/`-dr2` on art_illumina directly if you have an
estimate for your own data.

Two consequences worth knowing:

* **Reads from 1.1.5 are not byte-identical to reads from 1.1.4**, even with
  the same seed and the same damage settings, because roughly one read in
  eighty now carries an indel that it did not carry before. Everything else
  about the read is unchanged. The new `gargammel.pl --noindel` zeroes all four
  rates and reproduces the old substitution-only reads.
* Benchmarks built on gargammel output may get slightly harder. Aligners had
  been seeing reads that differed from the reference by substitutions only,
  which is easier than real data; mapping rates measured against earlier
  versions will not be directly comparable.

This is a defect in ART 2.5.8 itself, not something gargammel introduced, so it
affects other tools that wrap this version of art_illumina.


### A --noindel flag

`gargammel.pl --noindel` passes `-ir 0 -dr 0 -ir2 0 -dr2 0` to art_illumina, so
the only sequencing error is substitution. This is the escape hatch for the
indel change above: it gives the substitution-only reads earlier versions
produced, and is also useful when indels would confound whatever you are
measuring.


### No more separate gzip passes

gargammel.pl used to write the reads and the amplicons uncompressed and then
shell out to `gzip` once ART had finished. Both files are now written
compressed in one pass:

* the reads are compressed by art itself, at level 4 rather than gzip's default
  of 6 — on a simulated FASTQ, level 6 costs about five times the compression
  time of level 4 for 7% off the file size. Change the `-gzl 4` in
  `gargammel.pl` if you prefer the smaller files;
* the amplicons are written straight to `<prefix>_a.fa.gz` by adptSim and read
  as such by the patched art, so they never exist uncompressed. Any
  `-arts`/`-artp` destination ending in `.gz` is now compressed as it is
  written; any other name is written plain, as before.

The output file names are unchanged.


### Static binaries

    make static

builds everything the ordinary way, then relinks the six programs in `src/` and
`art_illumina` against the static libc, libstdc++, libz and libgsl, so the
binaries can be copied to a machine that does not have them. `gargammel.pl`
itself is a Perl script and still needs perl. A static build produces the same
reads as an ordinary one, seed for seed.

This needs the static system libraries, which on most distributions are a
separate package from the headers: on Debian/Ubuntu they come with `libc6-dev`,
`zlib1g-dev` and `libgsl-dev`. macOS does not ship a static libc, so use the
ordinary build there. Run `make clean` before going back to dynamic binaries —
a plain `make` will leave the static ones in place, since they are newer than
the sources.


### Documentation

* A new section shows how to run the whole simulation as **one command**,
  chaining fragSim, deamSim, adptSim and art_illumina through pipes with no
  intermediate files, for the common case of drawing from a single genome. It
  covers both paired-end and single-end, and shows how to drop a `tee` between
  any two stages to keep the intermediate files — the undamaged fragments, the
  damaged fragments, the amplicons — without interrupting the flow.
* A new section describes **the Briggs model** itself rather than only its
  options.
* New sections on reproducible simulations, on the speed and I/O of the read
  simulator, and on static binaries.


### Tests

`make test` now runs 299 checks over ten groups, up from 247 over nine. The new
`art` group covers the patched art_illumina — seeding, gzip in and out, the
pipe forms, and that a SAM run off a pipe is refused rather than silently
producing a headerless file. The `deamSim` group checks the Briggs model
against the rates published by Briggs et al. and that `-damagelegacy` still
reproduces the old ones; the `gargammel` group checks that a fixed seed
reproduces a run exactly, that every sub-program gets a distinct seed, and that
neither the reads nor the amplicons are gzipped in a pass of their own.

As before, the suite is deterministic, builds its own inputs, writes only to a
temporary directory and needs no data beyond this repository.


### Upgrading

* Simulations that use `-damage` will differ from 1.1.4: the terminal damage
  rates are now about half of what they were. This is the point of the release.
  Use `-damagelegacy` with the same parameters to reproduce an older run.
* Simulations that specify damage with `-mapdamage`, `-matfile` or `-profile`
  are unaffected *by the damage change*, but every simulation is affected by
  the indel fix, since that happens downstream in art_illumina.
* Roughly one read in eighty now carries a sequencing indel that it would not
  have carried before. If you are comparing mapping rates or error profiles
  against numbers measured with an earlier version, regenerate them.
* `<prefix>_a.fa.gz` is now written by adptSim rather than by a `gzip` pass, and
  is present while art is running rather than appearing at the end. Its name
  and contents are unchanged.
* Anything that called the bundled `art_illumina` directly still works. The
  patch only adds options, and the only change to its output is the indel fix,
  which `-ir 0 -dr 0 -ir2 0 -dr2 0` turns off.


### References

Briggs, Adrian W., et al. "Patterns of damage in genomic DNA sequences from a
Neandertal." *Proceedings of the National Academy of Sciences* 104.37 (2007):
14616-14621.
