
  gargammel: simulations of ancient DNA datasets
=====================================================================================

[![GitHub release](https://img.shields.io/github/v/release/grenaud/gargammel)](https://github.com/grenaud/gargammel/releases/latest)
[![install with bioconda](https://img.shields.io/conda/vn/bioconda/gargammel.svg?label=bioconda&color=brightgreen)](https://bioconda.github.io/recipes/gargammel/README.html)
[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/gargammel.svg?label=bioconda%20downloads)](https://anaconda.org/bioconda/gargammel)
[![License](https://img.shields.io/github/license/grenaud/gargammel)](LICENSE)
[![DOI](https://img.shields.io/badge/DOI-10.1093%2Fbioinformatics%2Fbtw670-blue.svg)](https://doi.org/10.1093/bioinformatics/btw670)


gargammel is a set of programs aimed at simulating ancient DNA fragments. For ancient hominin samples
our program can also simulate various levels of present-day human contamination and microbial contamination.

The website for gargammel can be found here: https://grenaud.github.io/gargammel/


## How to cite

If you use gargammel in your work, please cite:

> Renaud G, Hanghøj K, Willerslev E, Orlando L. gargammel: a sequence simulator for ancient DNA. *Bioinformatics* 2017;33(4):577–579. [doi:10.1093/bioinformatics/btw670](https://doi.org/10.1093/bioinformatics/btw670)

BibTeX:

```bibtex
@article{Renaud2017gargammel,
  author    = {Renaud, Gabriel and Hangh{\o}j, Kristian and Willerslev, Eske and Orlando, Ludovic},
  title     = {{{gargammel}: a sequence simulator for ancient {DNA}}},
  journal   = {Bioinformatics},
  year      = {2017},
  volume    = {33},
  number    = {4},
  pages     = {577--579},
  publisher = {{Oxford University Press}},
  doi       = {10.1093/bioinformatics/btw670},
  url       = {https://doi.org/10.1093/bioinformatics/btw670}
}
```


Questions/bug report/feature requests :
-------------------------------------------------------------------------------------

If you have Github account, consider creating an issue, you will help others who might have the same problem.

	contact: Gabriel Renaud   
	email:	 gabriel [dot] reno [ at sign ] gmail.com

I accept pull request for novel features.

Downloading:
-------------------------------------------------------------------------------------
Do a :

    git clone --recursive  --depth 1 https://github.com/grenaud/gargammel.git

or via (bio)conda

```bash
conda install -c bioconda gargammel
```

> Installing with conda will only provide the main gargammel program, for the additional scripts in the repository, please run `git clone` as above, and create the conda environment described below.


Requirements:
-------------------------------------------------------------------------------------
* git
* C++ compiler supporting C++11
* cmake, you can install on Ubuntu by typing: sudo apt install cmake
* zlib
* lib gsl, you can install on Ubuntu by typing: sudo apt-get install libgsl0-dev
  (needed by ART only, which is optional and built by `make art`; seqSim,
  which gargammel.pl uses by default instead, needs nothing beyond zlib)

If you plan on using ms2chromosomes.py to simulate chromosomes based on ms, you also need: 
 * Hudson's ms (see: http://home.uchicago.edu/rhudson1/source/mksamples.html)
 * seq-gen, you can install on Ubuntu by typing:   sudo apt install seq-gen

Both should be installed in your path.

Alternatively, you can use the supplied [conda](https://https://conda.io/) `environment.yml` file to download and set up all dependencies described in this README for you.


    conda env create -f environment.yml


Installation:
-------------------------------------------------------------------------------------

> If you are using the conda enviroment, you can skip this step and just load the environment with `conda activate gargammel`. All subsequent steps you can replace `gargammel.pl` with just `gargammel`.

In the main directory, simply type

  make 

This should install bamtools (C++ library to read/write BAM files) and build
the eight programs in `src/`: fragSim, deamSim, adptSim, fasta2fastas,
damage_patterns2prof and mapDamage2prof, seqSim (gargammel's own
re-implementation of the part of ART it uses, see the section on seqSim
below) and seqProf (which builds quality profiles from your own data).
gargammel.pl uses seqSim for the adapters and the sequencing errors by
default.

ART (the Illumina read simulator gargammel used before seqSim) is no longer
part of `make`, and nothing is downloaded from Dropbox. seqSim gives the same
reads as ART for the same seed, so you only need ART to compare the two or to
use it directly; to download, patch and build it (it needs lib gsl), type

  make art

after which `gargammel.pl --sim art` runs adptSim and art_illumina as before.
`--sim art` is kept for this release and may be removed in a later one.
`make noart`, which built everything but ART, still works and is now the same
as `make`.

seqSim on its own needs only a C++11 compiler and zlib: `make -C src seqSim`
(`make -C src seqSim STATIC=1` for a static binary).

For distribution packagers: seqSim is built with the `CPPFLAGS`, `CXXFLAGS`
and `LDFLAGS` of the environment (hardening flags, conda's `-I$PREFIX/include`
and `-L$PREFIX/lib`...), on top of its own `-std=c++11 -O3 -Wall`, so that
yours come later and win (an `-O2` of yours replaces the `-O3`). The one
exception is `-ffp-contract=off`, which is put last on purpose: it keeps the
floating point, and so the reads, the same on every architecture and with
every compiler, and a `-ffp-contract=fast` from the environment must not undo
it. Give these variables in the environment (`CXXFLAGS=... make`), not on the
make command line (`make CXXFLAGS=...`): the programs built with libgab and
bamtools add their own flags to `CXXFLAGS` and `LDFLAGS`, and a value given on
the command line would replace those instead.

### Static binaries

If you need binaries that can be copied to another machine, or to a cluster
where you cannot install libraries, type

  make static

instead. This builds everything as above, then relinks the eight programs in
`src/` against the static libc, libstdc++ and libz, so that they have no
shared library dependencies at all (`make static-art` also builds ART and
relinks `art_illumina` against the static libraries, libgsl included;
`make static-noart` still works and is the same as `make static`):

    $ ldd src/fragSim
    	not a dynamic executable

The eight binaries (nine with ART) are then self-contained; `gargammel.pl` itself is a Perl
script and still needs perl. The simulated reads are unaffected: a static build
gives the same output as an ordinary one, seed for seed.

This needs the static system libraries, which on most distributions are a
separate package from the headers. On Debian/Ubuntu they come with `libc6-dev`
and `zlib1g-dev` (and `libgsl-dev` for `make static-art`). The linker warns
that `getaddrinfo` in a static binary needs the glibc it was linked against;
this comes from a part of bamtools that gargammel never calls and can be
ignored. macOS does not ship a
static libc, so use the ordinary build there.

To go back to ordinary dynamic binaries, run `make clean` first: `make` on its
own will leave the static ones in place, since they are newer than the sources.

Tests:
-------------------------------------------------------------------------------------

To check that the individual subcomponents behave as expected, type

  make test

This runs fragSim, deamSim, adptSim, fasta2fastas, mapDamage2prof,
damage_patterns2prof and seqSim on small synthetic inputs, then runs
gargammel.pl itself, and verifies the output of each. When art_illumina is
built (`make art`), seqSim's reads are checked against it byte for byte, and
`gargammel.pl --sim art` against the default `--sim seqsim`; without it those
tests are skipped. When
`aarch64-linux-gnu-g++` and `qemu-aarch64` are installed, seqSim is also
cross-compiled for aarch64 and checked to write the same reads under qemu.
It takes a few seconds (about ten on a desktop machine), writes everything
to a temporary directory and needs no data beyond what is in this
repository.

seqProf has tests of its own, which need samtools (and use art_illumina
when it is built):

  bash tests/test_seqProf.sh

To run a single group of tests, or to keep the temporary directory around to
look at what was produced:

  make test TESTARGS="--only fragSim"
  bash tests/run_tests.sh --list
  bash tests/run_tests.sh --only 'deamSim|adptSim' --keep

Overview:
-------------------------------------------------------------------------------------

The main driver script, gargammel.pl calls the following programs in order to 
simulate the in vivo process by which ancient DNA fragments are retrieved:

* fragSim: simulation of ancient DNA fragments being retrieved at random from the genome
* deamSim: simulation of damage to the fragments selected by fragSim
* seqSim: adding of adapters and simulation of the Illumina sequencing, with
  ART's sequencing errors and quality scores, or an error model measured with
  seqProf (see the section on seqSim below)

Before seqSim, the last step was adptSim, which adds the adapters to create
raw Illumina reads (without errors and quality scores), followed by ART's
art_illumina, which adds the sequencing errors and quality scores. seqSim
writes the same reads as those two in one program (with art_illumina's error
model); `gargammel.pl --sim art` still runs them (after `make art`).

* seqProf builds an ART quality profile from your own aligned reads (with
  `src/makeTrustedBed.py` to prepare the regions it trusts), which
  `gargammel.pl --profile-prefix` then uses in place of a built-in `-ss`
  profile; see "Building a sequencing-error profile from your own data"
  below.

Input description:
-------------------------------------------------------------------------------------

The basic input is a directory with 3 subfolders named:
 * endo/
 * cont/
 * bact/

Which represent the endogenous ancient human, the present-day human contaminant and the microbial contamination respectively. Each file inside represents a genome (not simply a chromosome or scaffold). The endogenous ancient human can only contain more than 2 genomes since it is a diploid individual. For the microbial contamination, please add a representative set of microbes for your sample (see the section about the examples of microbial databases).



Example of usage:
-------------------------------------------------------------------------------------

This is an example of usage to simulate a slightly contaminated (8%) dataset. First, we will simulate chromosomes using ms and seq-gen:

    mkdir data
  
Next, we will create 1000 simulations of 2 lineages that are allowed to coalesce after 0.2 units of coalescence. The first one will represent our endogenous ancient human while the other, the present-day human contaminant. It will also generate an additional chromosome from the same population as the contaminant to be used as reference for alignment. We generate sequences for those using the following script:

    cd data/
    python ../ms2chromosomes.py  -s 0.2 -f . -n 1000 
    rm -rfv simul_* seedms #cleanup
  
This will create the following files:

    cont/cont.0.fa
    cont/cont.1.fa
    endo/endo.1.fa
    endo/endo.2.fa
    endo/segsites
    ref.fa

The segsites files correspond to heterozygous sites between both endogenous genomes.


Then we will create the aDNA fragments:

    cd ..
    ./gargammel.pl -c 3  --comp 0,0.08,0.92 -f src/sizefreq.size.gz  -matfile src/matrices/single-  -o data/simulation data/

This will simulate a dataset with 8% human contamination. The rate of misincorporation due to deamination that will be used will follow a single-strand deamination using the empirical rates measured from the Loschbour individual from:

    Lazaridis, Iosif, et al. "Ancient human genomes suggest three ancestral populations for present-day Europeans." Nature 513.7518 (2014): 409-413.


The size distribution of the aDNA fragments is a subset of:

    Fu, Qiaomei, et al. "Genome sequence of a 45,000-year-old modern human from western Siberia." Nature 514.7523 (2014): 445-449. 

The read size will be 2x75bp and the Illumina platform being simulated is the HiSeq 2500. The final reads will be found:

    data/out_s1.fq.gz
    data/out_s2.fq.gz


Here are further examples of usage:

* Low coverage 0.5X coverage with fragments of length 40:

`gargammel.pl -c 0.5  --comp 0,0,1 -l 40    -o data/simulation data/`

* Generating exactly 1M fragments of length with a log-normal distribution of location 4.106487474 and scale 0.358874723:

`gargammel.pl -n 1000000  --comp 0,0,1 --loc  4.106487474 --scale  0.358874723   -o data/simulation data/`

* High coverage (20X) with high amount of present-day contamination (40%) with fragments of length 45:

`gargammel.pl -c 20  --comp 0,0.4,0.6 -l 45 -o data/simulation data/`

* Evaluating the impact of mapping 1M fragments with length 40 without double-stranded deamination:

`gargammel.pl -n 1000000  --comp 0,0,1 -l 40    -o data/simulation data/`

* Evaluating the impact of mapping 1M fragments    with length 40 with double-stranded deamination:

`gargammel.pl -n 1000000  --comp 0,0,1 -l 40 -damage 0.03,0.4,0.01,0.3   -o data/simulation data/`

* Generate a single-end run of 96 cycles on a HiSeq 2500 Illumina run with 1M fragments of 40bp:

`gargammel.pl -n 1000000  --comp 0,0,1 -l 40 -rl 96  -se -ss HS25 -o data/simulation data/`

* Generate a paired-end run of 96 cycles on a HiSeq 2500 Illumina run with 1M fragments of 40bp:

`gargammel.pl -n 1000000  --comp 0,0,1 -l 40 -rl 96      -ss HS25 -o data/simulation data/`

* Reproduce a simulation exactly, by fixing the seed:

`gargammel.pl -n 1000000  --comp 0,0,1 -l 40 -rl 96      -ss HS25 --seed 31337 -o data/simulation data/`

The FASTA files of `endo/`, `cont/` and `bact/` are taken in the order of their
names, so the same `--seed` gives the same reads whatever the file system the
files are on, and in whichever order they were copied or created. Before
1.3.0 they were taken in the order the file system listed them, which is
neither alphabetical nor the same on every file system: the seed each genome
received, the genome each contaminant fragment came from and, with a diploid
`endo/`, which file became haplotype 1 followed that order. A run with a given
`--seed` and a directory of more than one file therefore does not give the same
reads as 1.2.1 and earlier.

`-ss` takes any of the sequencing systems whose quality profiles are built
into art_illumina (and seqSim): GA1 (Genome Analyzer I, up to 44bp), GA2
(Genome Analyzer II, 75bp), HS10 (HiSeq 1000, 100bp), HS20 (HiSeq 2000,
100bp), HS25 (HiSeq 2500, 150bp, the default), HSXn (HiSeq X PCR free,
150bp), HSXt (HiSeq X TruSeq, 150bp), MinS (MiniSeq TruSeq, 50bp,
single-end only), MSv1 (MiSeq v1, 250bp), MSv3 (MiSeq v3, 250bp) and NS50
(NextSeq 500 v2, 75bp). The length is the longest read the system allows,
single- or paired-end; when `-rl` is not given and the default of 75bp is
longer than that (GA1, MinS), the longest allowed length is used.

Five instruments that ART does not cover, whose profiles were measured with
seqProf on Genome in a Bottle data, are also available, each with an error
model measured in the same data (substitution types, indel rates and indel
lengths; `--sim seqsim` only): NOV6 (NovaSeq 6000, 151bp), NOVX (NovaSeq X,
150bp), AVTI (Element AVITI, 150bp), BGI5 (BGISEQ-500, 100bp) and G400
(DNBSEQ-G400, 150bp). See "Profiles measured on HG002" below.



Simulating ancient DNA in one line:
-------------------------------------------------------------------------------------

gargammel.pl exists to mix endogenous, present-day human and microbial sources
in a given proportion. If you only have one genome to draw from, the four
programs it drives can be chained directly: each stage reads what the previous
one writes, so the whole simulation is a single command that never touches the
disk in between:

    src/fragSim -n 1000000 -f src/sizefreq.size.gz --seed 1 ref.fa \
     | src/deamSim -damage 0.024,0.36,0.0097,0.68 --seed 2 /dev/stdin \
     | src/seqSim -ss HS25 -p -l 75 --adptseed 3 --seed 4 -i - \
        --fq1 sim_s1.fq.gz --fq2 sim_s2.fq.gz

That is the whole pipeline: fragSim draws the fragments, deamSim damages them,
and seqSim adds the adapters, splits each fragment into the two mates and adds
the sequencing errors and the quality scores. The result is `sim_s1.fq.gz` and
`sim_s2.fq.gz`, exactly what gargammel.pl would have produced for a single
source. No ART is needed (see the section on seqSim below).

The older way of doing the last stage, with adptSim followed by ART's
art_illumina (which `make art` builds), gives the same reads for the same
seeds:

    ... | src/adptSim -l 75 -artp /dev/stdout --seed 3 /dev/stdin \
     | art_src_MountRainier/art_illumina -ss HS25 -amp -na -p -l 75 -c 1 -rs 4 \
        -i - --fq1 sim_s1.fq.gz --fq2 sim_s2.fq.gz

`ref.fa` needs a `ref.fa.fai` next to it, which `samtools faidx ref.fa`
creates. Give each program its own `--seed` (`-rs` for art) if you want the run
to be reproducible; see the section on reproducible simulations. deamSim and
adptSim read their input as `/dev/stdin` rather than `-`.

For a single-end run, drop `-p` and name the output file (seqSim writes
`sim_s.fq.gz`; `-gz` compresses it):

    src/fragSim -n 1000000 -l 45 --seed 1 ref.fa \
     | src/deamSim -damage 0.024,0.36,0.0097,0.68 --seed 2 /dev/stdin \
     | src/seqSim -ss HS25 -l 75 --adptseed 3 --seed 4 -i - -gz -o sim_s

### Merging and trimming the simulated reads

[leeHom](https://github.com/grenaud/leeHom) merges and trims paired-end reads,
and is made for the adapters and the damage patterns that gargammel simulates.
When two mates disagree at a base with the same quality, leeHom picks one of
them at random, so its output differs between runs unless you give it
`--seed`. With `--seed` the output is the same whatever the number of threads
(`-t`).

### Keeping the intermediate files with tee

Piping everything means the intermediate stages are gone by the time the reads
are written, and those are usually what you want to compare the reads against:
the undamaged fragments tell you what each read should have been, and the
deflines carry the true coordinates. Add a `tee` between any two stages to keep
one without interrupting the flow:

    src/fragSim -n 1000000 -f src/sizefreq.size.gz --seed 1 ref.fa \
     | tee >(gzip -c > sim.e.fa.gz) \
     | src/deamSim -damage 0.024,0.36,0.0097,0.68 --seed 2 /dev/stdin \
     | tee >(gzip -c > sim_d.fa.gz) \
     | src/seqSim -ss HS25 -p -l 75 --adptseed 3 --seed 4 -i - \
        --fq1 sim_s1.fq.gz --fq2 sim_s2.fq.gz

This writes the same files gargammel.pl leaves behind (`.e.fa.gz` the
fragments and `_d.fa.gz` the damaged fragments; with `--sim art` there is also
an `_a.fa.gz` with the amplicons handed to ART) and the reads are unchanged: a `tee` only copies the stream. Keep the ones
you need and drop the rest; comparing `sim.e.fa.gz` with `sim_d.fa.gz` position
by position, for instance, gives you the exact set of deaminated bases.

`>(...)` is a bash process substitution, so run these under bash rather than a
plain POSIX shell. If your shell does not have it, `tee sim_d.fa` and gzipping
afterwards does the same thing at the cost of the uncompressed file. Note that
the shell reports the exit status of the last command in a pipeline only; use
`set -o pipefail` if you want a failure in fragSim or deamSim to be noticed.


Reproducible simulations:
-------------------------------------------------------------------------------------

Pass `--seed [int]` to gargammel.pl and two runs with the same seed and the
same arguments produce byte-identical output. Without it, every run is seeded
from the clock, as before.

The seed is spread over the whole pipeline: gargammel.pl seeds its own draws
(it splits the requested number of fragments over the input genomes at random)
and hands each of fragSim, deamSim and seqSim (two seeds, one for the adapter
padding and one for the reads), or adptSim and art with `--sim art`, a
separate seed derived from it, so the individual programs do not share a
random stream. Both `--sim` choices give the same reads for the same seed. Each of those
programs also accepts its own `--seed` (`-rs` for art) if you drive them
directly.

All four sub-programs had to be seedable for this to hold. adptSim in
particular pads fragments shorter than the read length with random bases, and
that padding used to come from a clock-seeded generator.

art_illumina now carries its own random number generator rather than using the
one from the C library. It reproduces glibc's `rand()` exactly, so runs match
earlier results on Linux, and art_illumina on its own gives the same reads from
the same seed on Linux and on macOS.

seqSim uses the same generator, and its reads are checked to be the same on
x86-64 and aarch64 Linux (`make test`, with a cross-compiler and qemu).

Note that this cross-platform guarantee covers art_illumina (and, as far as it
was checked, seqSim) only. fragSim,
deamSim and adptSim still draw through the C library (`rand`, `drand48`) and
`std::default_random_engine`, all of which differ between implementations, so a
whole gargammel run with a fixed seed reproduces exactly on the same machine and
toolchain, not between Linux and macOS.


Speed and I/O of the read simulator:
-------------------------------------------------------------------------------------

With `--sim art`, ART is the slowest stage of the pipeline. The copy `make art` builds is patched
(see `patches/art_illumina_gargammel.patch`, applied by the Makefile when ART is
unpacked) and runs several times faster than the stock version on
gargammel-style input. On 200,000 amplicons drawn with the size distribution in
`src/sizefreq.size.gz`, paired-end at 75bp, it takes 0.9s against 7.3s;
single-end at 75bp, 0.5s against 4.0s; and on 100,000 amplicons paired-end at
250bp on MSv3, 1.5s against 9.2s.

Apart from the indel fix described below, none of this changes the reads: given
the same seed and `-ir 0 -dr 0 -ir2 0 -dr2 0`, the patched and the stock
art_illumina produce byte-identical FASTQ.

The patch also gives art_illumina gzip and pipe support, which gargammel.pl now
uses to write the reads compressed in one pass instead of shelling out to gzip
afterwards. The same applies at the other end of that stage: because the
patched art reads a gzipped reference, adptSim writes the amplicons straight to
`<prefix>_a.fa.gz` (any `-arts`/`-artp` destination ending in `.gz` is
compressed as it is written) and art reads that file as it is. The amplicons
never exist uncompressed and are no longer gzipped in a pass of their own after
art has finished.

gargammel.pl asks for compression level 4 rather than gzip's
default of 6: on a simulated FASTQ, level 6 costs about five times the
compression time of level 4 for 7% off the file size (5.98s and 11.1MB against
1.22s and 12.0MB, on 200,000 reads here). The reads themselves are unaffected,
only the size of the container; change the `-gzl 4` in gargammel.pl if you want
the smaller files back.

* gzipped FASTA input is detected and decompressed with no flag;
* `-gz` (and `-gzl [1-9]` for the level) compresses the FASTQ/ALN/SAM output;
* `-i` and the new `--fq1`, `--fq2`, `--aln1`, `--aln2` and `--samFile` options
  accept `-`, `/dev/stdin`, `/dev/stdout`, `/dev/fd/N` and `fd:N`, so ART can be
  put in the middle of a pipeline:

`gzip -cd amplicons.fa.gz | art_illumina -ss HS25 -amp -na -p -l 75 -c 1 -i - --fq1 r1.fq.gz --fq2 r2.fq.gz`

When the reads go to stdout the run summary is written to stderr instead, so
the two never mix. Building the ALN or SAM header needs a second pass over the
reference, which is impossible on a pipe; ART says so rather than writing a
headerless file, so use `-na` without `-sam` when reading from stdin.



seqSim: adapters and sequencing errors without ART
-------------------------------------------------------------------------------------

`src/seqSim` does in one program what adptSim and art_illumina do at the end of
the pipeline: it takes the damaged fragments (the `_d.fa.gz` file deamSim
writes, gzipped or not, or `-` for stdin), adds the adapters the way adptSim
does, and simulates Illumina reads with ART's empirical quality profiles,
quality-dependent substitutions and insertions/deletions. It is a native C++11
re-implementation of art_illumina's amplicon mode and needs nothing but zlib:
no GSL, no bamtools, no libgab and no download. The ART quality profiles of
every `-ss` system are built into the binary, so a static seqSim is
self-contained.

With art_illumina's error model, it writes the same reads as adptSim followed
by the art_illumina that gargammel builds. seqSim follows art_illumina draw for
draw with the same random number generator, so for the same amplicons and seed
the FASTQ is byte-for-byte identical, with or without indels, single- or
paired-end, on all eleven of art_illumina's sequencing systems (and on NOV6,
NOVX, AVTI, BGI5 and G400 with `--art-errors`, when art_illumina is given
their profile files and rates). `--adptseed` stands in for adptSim's
`--seed`, which covers the random bases that pad fragments shorter than read
plus adapter. The reads match art_illumina exactly, not just statistically.
The five systems measured with seqProf use a measured error model instead
unless `--art-errors` is given (see "The measured error model" below), and so
does `--errmodel`.

gargammel.pl picks the last stage with `--sim`:

* `--sim seqsim` (the default): seqSim, straight from `_d.fa.gz`. No
  `_a.fa.gz` amplicon file is written.
* `--sim art`: adptSim, then art_illumina, which `make art` builds. This was
  the default before seqSim; it is kept for this release, and is used by
  default only if seqSim is not built.

seqSim takes its seeds in the order adptSim and art take theirs, so a run
with `--seed` gives the same reads with either choice, except where seqSim
uses a measured error model, which art_illumina does not have: `-ss NOV6`,
`NOVX`, `AVTI`, `BGI5` and `G400`, and `--profile-prefix` with an error model
file. With `--sim art` gargammel.pl warns that the reads do not follow it.

`--threads N` (default 2) is handed to seqSim as `-t N`, the number of
threads compressing each output file; the reads are the same whatever the
number. art_illumina compresses on one thread, so with `--sim art` this part
of `--threads` does not apply. `--threads` also bounds how many fragSim and
deamSim stages gargammel.pl runs at once, with or without `--sim art` (see
below).

The default of 2 means up to two compression threads for each output file, so
four for a paired-end run, on top of the simulation itself. If you start several
gargammel.pl runs on one machine, or inside one Slurm allocation, set `--threads`
to the share each run gets (for example `--threads 1`, or the value of
`--cpus-per-task` divided by the number of runs).

With `--threads` 2 or more, gargammel.pl runs the damage stage of each
source (deamSim, or the copy of the fragments when there is no damage)
alongside its fragSim stage instead of after it, so that the two gzip passes
over the fragments, which take most of the time before the sequencing, run at
the same time: up to four programs at once (fragSim, deamSim and two gzip),
one source at a time. `--threads 1` runs them one after the other. Every file
is the same either way, byte for byte.

On its own, the one-line pipeline above becomes:

    src/fragSim -n 1000000 -f src/sizefreq.size.gz --seed 1 ref.fa \
     | src/deamSim -damage 0.024,0.36,0.0097,0.68 --seed 2 /dev/stdin \
     | src/seqSim -ss HS25 -p -l 75 --adptseed 3 --seed 4 -gzl 4 -o sim_s -

This writes `sim_s1.fq.gz` and `sim_s2.fq.gz`, the same reads as the adptSim
and art_illumina version with seeds 3 and 4. Drop `-p` for single-end reads
(`sim_s.fq.gz`). With `-amp`, seqSim reads amplicons as adptSim
`-arts`/`-artp` writes them, as `art_illumina -amp` does. It also accepts
art_illumina's names for the options gargammel uses (`-ss`, `-l`, `-p`, `-c`,
`-qs`, `-qs2`, `-ir`, `-dr`, `-ir2`, `-dr2`, `-rs`, `-gzl`, `-o`, `--fq1`,
`--fq2`, `-i`, `-1`/`-2` for custom profiles), and adptSim's `-f`/`-s` for the
adapters. Run `src/seqSim --help` for the full list.

Speed, on 1M fragments drawn with `src/sizefreq.size.gz`, writing `-gzl 4`
FASTQ, one core unless stated (wall-clock seconds):

| run | adptSim + art_illumina | seqSim | seqSim `-t 4` | core only: art_illumina / seqSim |
|---|---|---|---|---|
| HS25, 75bp, paired-end  | 7.6 + 5.7 = 13.2 | 5.0  | 1.3 | 1.56 / 0.85 |
| HS25, 75bp, single-end  | 5.7 + 2.8 = 8.5  | 2.6  | 0.8 | 0.66 / 0.40 |
| HS25, 150bp, paired-end | 11.5 + 9.8 = 21.3 | 8.5 | 2.0 | 2.83 / 1.46 |
| MSv3, 250bp, paired-end | 24.4 + 17.9 = 42.3 | 15.0 | 3.3 | 5.10 / 2.55 |

"Core only" is the read simulation alone. Both programs read the same plain
amplicon file and write plain FASTQ, and the reads are identical.

Most of seqSim's gain comes from skipping adptSim's pass and the gzipped
amplicon file between the two programs. Compressing the FASTQ is most of
what remains, so `-t [n]` deflates each output file on n threads. The
output is a series of independent gzip members of 4MB of data each. That
is still a valid gzip file, and it is the same bytes whatever `-t` is.
gargammel.pl runs seqSim on one thread.

What seqSim does not do: art_illumina's non-amplicon modes (`-f`/`-m`/`-s`
fragment sampling, mate pairs), its ALN and SAM output, and the per-base
profiles of `-sp` are left out, since gargammel uses none of them. Without
`-ss` or `-1`, seqSim uses the HS25 profiles, where art_illumina picks one by
read length. A few corner cases where art_illumina aborts or never finishes
are handled rather than reproduced: an amplicon shorter than the read is
skipped with a warning in single-end mode too, a request for more
deletions than a read has room for is not drawn, and when the indels drawn
for a read leave its amplicon too short (more deletions than insertions on
an amplicon about as long as the read, after art_illumina's own second
draw), art_illumina stops with "the number of bases is not equal to the
number of quality scores" while seqSim draws the indels again and says how
many times it did so, on stderr and even with `-q`. From such a read on, the output has no art_illumina
counterpart. A read or pair dropped for its Ns (`-nf`) is dropped before
any such second draw, as art_illumina does, so the two stay in step there.
These cases are rarer than one read in a billion at the default rates and
with the amplicons adptSim writes. art_illumina also reads past
the end of its error-rate table for quality scores of 80 and above, which
take `-qs` shifts of about +40. seqSim uses 10^(-Q/10) there.

seqSim is derived from ART and distributed, like ART, under the GNU GPL version
3 or later. The algorithm (but for the measured error model below) and the ART quality profiles (`src/seqsim_profiles/`, embedded in
`src/seqSimProfiles.cpp` by `src/seqsim_profiles/embed_profiles.pl`) are those
of art_illumina (ART MountRainier 2016-06-05, Copyright (c) 2008-2016 Weichun
Huang). If you use seqSim, please cite ART as well as gargammel:

    Huang, Weichun, et al. "ART: a next-generation sequencing read simulator."
    Bioinformatics 28.4 (2012): 593-594.

### The measured error model

art_illumina's error model makes a base of quality Q wrong with probability
10^(-Q/10) and draws the wrong base uniformly among the three others, and its
indels are 1 bp each, at a per-base rate that is the same for every system.
What differs between real sequencing systems is more than the qualities: the
types of substitution, and the rates and lengths of the indels. seqSim can
follow an error model measured by seqProf for these, while the qualities
still come from the profile:

* **Substitutions.** A base of quality Q whose template base is `a` is wrong
  with probability f_a x 10^(-Q/10), where f_a is the measured error rate of
  reference base `a` divided by the mean error rate over all bases. The mean
  of f over the measured base composition is 1, so a quality keeps its meaning
  on average: Q40 is one error in 10,000 bases over a template of that
  composition, more on the bases that err more, less on the others. The wrong
  base is then `b` with the measured share of `a`>`b` among the substitutions
  of `a`. An N in the template is scored 1 and left as it is, as before.
* **Indels.** Insertion and deletion *events* come at their measured rates
  per base (the number of events in a read is binomial), each of a length
  drawn from the measured length distribution, at a uniform position (a
  deletion before a read position from the second on); events do not overlap
  or touch. Inserted bases are random, and go through the same substitution
  step. A read with deletions reads on past its usual end into the rest of the
  fragment and the adapter (with `-amp`, past the end of the amplicon), then
  into random bases, so the read keeps its length and nothing is drawn again.

The model is used by `-ss NOV6`, `NOVX`, `AVTI`, `BGI5` and `G400` (built in,
listed in the sixth column of `seqSim --profiles` and printed by
`--dumpprofile`), and by `--errmodel [file]` with any profile, e.g. seqProf's
`[prefix]errmodel.txt` with its `[prefix]R1.txt`/`R2.txt`. With a model,
`-ir`/`-dr`/`-ir2`/`-dr2` set the event rates per base (the lengths still come
from the model), `--noindel` sets them to 0 and `-k` caps the number of
insertion events, and of deletion events, per read. `--art-errors` goes back
to art_illumina's model, with the indel rates of `-ss`: the reads of earlier
versions, and of art_illumina. The summary on stderr names the model in use
and its event rates and mean lengths. Reads with the model take about as long
to simulate as without.

The model file is plain text (gzipped or not), its first line `#seqSim error
model 1`, then tab-separated lines in any order (lines starting with `#` are
comments, unknown keys are skipped), for `R1` and, for paired-end reads, `R2`:

    length  R1  150
    bases   R1  <A> <C> <G> <T>          reference bases compared
    subst   R1  <A>C> <A>G> <A>T> <C>A> <C>G> <C>T> <G>A> <G>C> <G>T> <T>A> <T>C> <T>G>
    ins     R1  <length> <events> <length> <events> ...
    del     R1  <length> <events> ...

All counts are in the orientation the sequencer read the bases. The rate of
insertion events is the sum of the `ins` events over the sum of `bases`, and
likewise for deletions.


Sequencing indels:
-------------------------------------------------------------------------------------

Besides substituting bases, art_illumina also inserts and deletes them, at a low
per-base rate, so that roughly one read in eighty at 75bp carries an indel. What
those rates are and where they come from is set out below, along with when you
might want to override them; `gargammel.pl --noindel` switches indels off
entirely.

Note that gargammel produced almost no indels before version 1.1.5, because of a
bug in ART:

art_illumina's `-ir`/`-dr` insertion and deletion rates were not being realized
in ART 2.5.8: the table in `set_rate()` (`seqRead.h`) was built from P(X > i)
starting at i=1, so index i held P(X >= i+2) and placing one indel was gated on
the probability of needing two. At the default rates, 0.003% of 75bp reads
carried an indel instead of the ~1.5% the parameters imply. The patch starts
that table at i=0, and the measured rate is now 1.277% on gargammel amplicons,
matching an independent reimplementation of ART (`art_modern` 1.5.1, 1.275% on
the same input).

This means reads simulated with gargammel 1.1.5 differ from those of 1.1.4 even
at the same seed: about one read in eighty now carries a sequencing indel.
`gargammel.pl --noindel` turns them off, which reproduces the
substitution-only reads earlier versions produced:

`gargammel.pl -n 1000000 --comp 0,0,1 -l 40 -rl 75 --noindel -o data/simulation data/`

### Where the indel rates come from, and when to change them

The rates are art_illumina's own defaults. They are per base, not per read, and
the reverse read is given roughly twice the rate of the forward one:

| | insertion | deletion |
|---|---|---|
| forward read (`-ir`, `-dr`) | 9e-5 | 1.1e-4 |
| reverse read (`-ir2`, `-dr2`) | 1.5e-4 | 2.3e-4 |

Since they apply per base, the chance that a read carries at least one indel
grows with the read length you ask for with `-rl`:

| read length | forward | reverse |
|---|---|---|
| 35bp | 0.70% | 1.32% |
| 75bp | 1.49% | 2.81% |
| 100bp | 1.98% | 3.73% |
| 150bp | 2.96% | 5.54% |
| 250bp | 4.88% | 9.06% |

Simulated runs land close to that: counting gapped alignments in art_illumina's
own ALN output gives 1.28% of forward reads at 75bp and 3.06% at 150bp, against
the 1.49% and 2.96% above. The small discrepancies are sampling, plus the fact
that art draws once per entry of its indel table rather than inverting the
distribution in one go.

The only published account of where these four numbers come from is one
sentence in the ART paper: "the built-in insertion and deletion error rates
were derived from 35 bp reads aligned with our modified ACANA alignment tool".
The values themselves do not appear in the paper, and they are hardcoded in
art_illumina with no comment or citation. Three things follow, and they matter
if the indel rate is something your analysis is sensitive to:

* they were estimated on **35bp reads on the Illumina chemistry of around
  2010**, so they are not a description of any current platform;
* they are the same **whichever of art_illumina's platforms you select with
  `-ss`** (seqSim's NOV6, NOVX, AVTI, BGI5 and G400 come with a measured
  error model of their own, with indel events of measured rates and lengths,
  see "The measured error model" above). This is
  unlike the substitution errors, which are drawn from the empirical quality
  profile of the platform you chose, and so do track it;
* the per-read numbers above follow from the per-base rate and nothing else.
  A 250bp run does not have a measured indel rate of 4.9%; that is simply what
  9e-5 and 1.1e-4 per base come to over 250 bases.

Treat them as a plausible default rather than a calibrated one. If you have an
estimate for the data you are emulating — mapping your real reads and counting
gapped alignments will give you one — pass it to art_illumina directly with
`-ir`, `-dr`, `-ir2` and `-dr2`, or switch indels off with
`gargammel.pl --noindel` if they would confound what you are measuring.
seqProf measures them for you, and its error model file gives seqSim the
event rates and lengths as well (`--errmodel`, or `gargammel.pl
--profile-prefix`; see "The measured error model" above).

    Huang, Weichun, et al. "ART: a next-generation sequencing read simulator."
    Bioinformatics 28.4 (2012): 593-594.


Profiles measured on HG002: NovaSeq 6000, NovaSeq X, Element AVITI, BGISEQ-500 and DNBSEQ-G400
----------------------------------------------------------------------------------------------------

ART's quality profiles stop at the instruments of 2016, and none of them is
from a DNA-nanoball (BGI/MGI) sequencer. `-ss NOV6` (NovaSeq 6000), `-ss NOVX`
(NovaSeq X), `-ss AVTI` (Element AVITI), `-ss BGI5` (BGISEQ-500) and `-ss G400`
(DNBSEQ-G400) give profiles measured with seqProf (next section) on public
paired-end runs (2x150; 2x151 on the NovaSeq 6000, 2x100 on the BGISEQ-500) of
the Genome in a Bottle sample HG002, over the 55.9 Mb of chr20 where the GIAB
v5.0q benchmark calls HG002 homozygous for the reference (GRCh38; GRCh37 for
the BGISEQ-500, whose alignment is on that build: 55.8 Mb). Every base of every
read counts: soft-clipped read ends are compared with the reference base for
base, and no read is dropped for having too many mismatches:

    gargammel.pl -ss AVTI --comp 0,0,1 -n 1000000 -l 40 -o data/simulation data/
    src/seqSim -ss NOVX -p -l 150 --seed 4 --adptseed 3 -o sim_s fragments.fa.gz

| -ss | instrument | read length | mean quality R1/R2, calibrated (reported) | substitutions R1/R2 | insertion events per base, mean length (R1) | deletion events per base, mean length (R1) |
|---|---|---|---|---|---|---|
| NOV6 | NovaSeq 6000 | 151 | 34.5 / 31.3 (35.9 / 35.5) | 0.0033 / 0.0061 | 3.1e-6, 2.0 bp | 5.2e-6, 1.5 bp |
| NOVX | NovaSeq X (25B) | 150 | 36.2 / 34.7 (38.8 / 38.8) | 0.0029 / 0.0040 | 4.5e-6, 1.8 bp | 6.0e-6, 1.5 bp |
| AVTI | Element AVITI (UltraQ) | 150 | 39.9 / 38.2 (43.7 / 42.8) | 0.00080 / 0.0018 | 6.6e-7, 3.6 bp | 6.6e-7, 3.1 bp |
| BGI5 | BGISEQ-500 (PCR-free) | 100 | 35.1 / 35.7 (34.7 / 34.0) | 0.0033 / 0.0036 | 3.9e-6, 1.6 bp | 1.8e-6, 2.0 bp |
| G400 | DNBSEQ-G400 | 150 | 34.3 / 30.2 (34.8 / 33.2) | 0.0040 / 0.0105 | 1.4e-5, 1.3 bp | 1.7e-5, 1.6 bp |

Each comes with an error model measured in the same data (see "The measured
error model" above): substitution types by reference base, and insertion and
deletion events with their rates and lengths, which seqSim (and gargammel.pl
with `--sim seqsim`) uses unless `--art-errors` is given;
`-ir`/`-dr`/`-ir2`/`-dr2` or `--noindel` set the event rates. With
`--art-errors`, and with `--sim art`, the measured rates of inserted and
deleted bases are art_illumina's per-base indel rates instead. They are 11 to 23
times lower than art_illumina's fixed defaults on the NovaSeqs, 14 to 48 times
lower on the BGISEQ-500, 4 to 7 times lower on the DNBSEQ-G400 and 38 to 130
times lower on the AVITI; every other
`-ss` keeps those defaults (see "Sequencing indels" above). art_illumina has
no built-in profile for these five systems, so with `--sim art` gargammel.pl
hands it the profile files and the rates, and warns that the reads do not
follow the measured error model; they are those of `seqSim -ss X --art-errors`.

The data, the trusted regions, the full statistics and the commands are in
`src/seqsim_profiles/README.md` and `src/seqsim_profiles/giab/`; figures of
every built-in profile (qualities, substitution matrices and rates along the
read, and for these five systems the calibration and the indels, observed and
simulated) are in `src/seqsim_profiles/figures/`. Real runs
have a skewed substitution spectrum (on the NovaSeq 6000, C>A, T>A, G>T, T>G
and A>C dominate; on the BGISEQ-500, errors on a reference A, A>G most of all,
on the second read; on the DNBSEQ-G400, C>G and G>C), which the error model
reproduces; with `--art-errors`, as with every ART profile, the substitutions
are drawn uniformly over the three other bases.

The qualities of these profiles are calibrated: a simulated base of Q40 is
wrong once in 10,000. The qualities the instruments report are not: they are
over-confident in these runs (all but the BGISEQ-500's second read; they
predict 49-86% of the measured substitution rate), mostly because of a small
set of error-dense reads (0.3-1.2%) whose high qualities are wrong. So the
profiles were made with `seqProf --recal`, which gives each quality of each
cycle the error rate measured for it, and `--no-ncalls`, which leaves out the
N calls (at most 0.11% of the bases, at the lowest quality; seqSim writes no N
and would turn them into substitutions). Their mean quality is lower than the
reported one (in brackets in the table), except on the BGISEQ-500. Reads
simulated with them from chr20 (1.5 million pairs per system), aligned and
profiled as the real reads were (the BGISEQ-500's on GRCh38), carry 100-104% of the measured substitution
rate, each of the 12 substitution types at 99-105% of its measured rate,
qualities within 0.02-0.13 Q of the error rate measured for them (the
instruments' own: 0.7-6.5 Q, as a base-weighted absolute difference), and 89-101% of the measured insertion and
deletion event rates (80-81% on the AVITI's first read, from about 100 simulated events of each kind),
with length distributions close to the measured ones (mean lengths within 15%). The aligner misses some of the
simulated indels, as it must miss some of the real ones, so the true indel
rates are probably up to about 10% higher than the measured ones.

**Trusted regions from conserved primate proteins.** A profile needs regions
where the sample matches the reference. For a sample without a truth set like
GIAB's, conserved proteins offer such regions: the coding sequence of the 1,919
human proteins that are identical over their full length in ten other primate
genomes (miniprot alignments of the Ensembl proteome, from our PrimateProteins
project). The NovaSeq and AVITI profiles were measured again over the coding sequence
(Ensembl 111, GRCh38) of the 1,378 of these proteins in that project's exon
set: 250 kb, of which 234 kb remain once restricted to its exons and to pieces
of at least 50 bp identical in both references. HG002 has 0.19 GIAB benchmark
variants per kb there, against 0.69 in coding sequence at large, 0.89 in the
UTRs of the same exons (measured apart, 531 kb) and 1.62 on chr20. This
comparison was made with the first version of the profiles (seqProf's
defaults on bwa-mem's local alignments: soft-clipped bases and reads with
more than 10% mismatches left out), on chr20 and on the coding sequence
alike, and was not repeated with the final method, which counts more errors
(on chr20, reported Q37 of the NovaSeq 6000 is then empirically Q35.0 on the
first read). On all three instruments:

* seqProf's variation mask is enough for a single-individual sample at this
  depth (30-80x; the mask needs 10 reads at a site to act). Over that coding
  sequence, the profile made with the mask alone equals the one made after
  also removing GIAB's variants: the mean quality of a cycle differs by 0.004
  at most on average, and the substitution rate of both reads together by 0.4%
  at most.
* The mask is needed. Counting every mismatch, HG002's own variants add 1.3e-4
  mismatches per base in the coding sequence, 3.6e-4 over whole exons and 5e-4
  in the UTRs, as its benchmark SNVs predict (within 5%). That alone caps the
  measurable quality near Q39 in the coding sequence and Q34.5 over whole
  exons, whatever the instrument; unmasked, the best bases of the three come
  out at Q36-38 and Q33-35.
* Masked, the conserved coding sequence gives the calibration of chr20 within
  a Phred unit in every quality bin with more than about 100 mismatches:
  reported Q37 of the NovaSeq 6000 is empirically Q40.1 there and Q39.3 on
  chr20, Q40 of the NovaSeq X 39.0 and 39.2, Q45 of the AVITI about 50.5 and
  50.0 (110 mismatches in the coding sequence). In the UTRs, masked, the error
  rate of bases of Q30 and above is that of the coding sequence within 12%;
  unmasked it is 2.4-3.2 times higher.
* The quality distributions themselves depend on the region: reads that touch
  this coding sequence carry 0.16-0.23 more in mean quality per cycle than
  chr20 reads on the NovaSeqs (on the AVITI they differ by 0.02-0.06),
  probably because of their sequence context. So the built-in profiles, which
  stand for whole-genome runs, were made over chr20, and conserved coding
  sequence is best used to measure error rates and calibration.


Building a sequencing-error profile from your own data:
-------------------------------------------------------------------------------------

The read simulator draws its base qualities from an Illumina profile and
turns each quality q into a substitution with probability 10^(-q/10). The
profiles that come with ART (`-ss HS25`, `MSv3`, ...) were measured on
instruments and chemistries from 2010-2016. `src/seqProf` builds a profile
from your own sequencing run, in ART's file format, so you can simulate reads
that look like the ones your instrument produces:

    src/seqProf -r reference.fa -b trusted.bed -o myrun sample.bam [more.bam ...]

It reads coordinate-sorted BAM files in a single pass (no index needed) and
the reference one contig at a time; the reference must be uncompressed, and
its `.fai` index, if there is one, is used only after a quick check that it
matches the FASTA (a stale one is ignored with a warning; empty contigs,
which `samtools faidx` leaves out of the index, do not make it stale). It
writes:

  * `myrunR1.txt`, and `myrunR2.txt` for paired-end data: the profiles, which
    art_illumina reads with `-1 myrunR1.txt -2 myrunR2.txt`. They have the
    same content as what ART's own `art_profiler_illumina` would derive from
    the FASTQ files: for every cycle, the distribution of the quality scores
    over all bases (the `.` rows, which ART uses by default) and for each
    called base (the `A`, `T`, `G`, `C` rows, used with `art_illumina -sp`).
  * `myrun.stats.tsv`: for every cycle, the mean quality, the substitution
    rate and the count of each of the 12 substitution types, insertions and
    deletions; for every reported quality, the error rate observed; and, in
    a last section (`#INDEL`: read, `ins` or `del`, length, events), the
    number of insertion and deletion events of each length.
  * `myrunerrmodel.txt`: the error model that `seqSim --errmodel` reads, from
    the same reads as the profiles (those of the profile length). For each
    read of the pair, tab-separated: `length` (the profile length), `bases`
    (the trusted reference bases compared, for reference A, C, G and T),
    `subst` (the count of each substitution type, reference>read, in the
    order A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G), and `ins` and
    `del` (length, number of events, for each length seen; an event is one
    CIGAR operation, and the rare ones longer than 1,000 bp are counted as
    1,000 bp). Everything is in the orientation the sequencer read the
    bases, and is the sum of the cycle rows of the statistics; lines
    starting with `#` are comments (the command line, among others). With
    `--no-damage`, C>T and G>A are left out of it as out of the statistics.
  * a summary on stderr: reads used and skipped (and why), bases examined,
    substitution rate by type, insertion and deletion rates and the mean
    length of the events, mean quality along the read, how well the
    qualities predict the errors, warnings, and the art_illumina command
    line to use, with the `-ir`/`-dr`/`-ir2`/`-dr2` values that reproduce the
    indel rates seen in the data.

Unlike `art_profiler_illumina`, seqProf knows where each read comes from, so
it can count real errors: reads aligned to the reverse strand are turned back
into the order the sequencer read them (cycle 1 is the first base sequenced),
first and second reads are profiled apart (flags 0x40/0x80; single-end data
gives only `R1`), and inside the trusted regions every difference from the
reference is taken as a sequencing error (soft-clipped bases are never
counted as errors). Aligners clip error-dense read ends, so a profile of
local alignments underestimates the errors; `src/seqsim_profiles/giab/unclip.py`
turns soft clips into ungapped matches first, which is how the HG002
profiles above were made, together with `--max-mm 1`, `--recal` and
`--no-ncalls`. The profile itself holds only qualities, which is all
ART's format can hold: ART draws its substitutions from them, with the three
other bases equally likely, and places its indels uniformly along the read.
The substitution types, their position dependence and the indel rates seen in
your data are reported, but ART cannot reproduce more than that. seqSim can
go further with the error model file: with `--errmodel myrunerrmodel.txt` it
draws the wrong base from the substitution types measured, with a per-base
factor that keeps the qualities calibrated on average, and the indels with
the event rates and lengths measured (the position dependence still comes
from the qualities only).

Options worth knowing about (`src/seqProf --help` lists them all):

  * `--qual-from overlap|all|region`: where the quality distributions come
    from. The default, `overlap`, takes every cycle of the reads that pass the
    filters and have at least one aligned base in a trusted region: the same
    reads the errors come from, but whole, so that every cycle is represented
    by the same reads. `all` takes every read that passes the filters,
    unmapped ones included, which is the closest to `art_profiler_illumina`
    and gives the most data. Unmapped reads have no mapping quality and no
    alignment, so they bypass `--mapq` and `--max-mm` (the duplicate, QC-fail,
    secondary and supplementary filters still apply): with `all`, the
    qualities of reads that failed to map, often the worst ones, are in the
    profile; `region` takes only the bases aligned in trusted
    regions, which leaves the read ends under-represented near region
    boundaries.
  * `--len N`: reads of other lengths are left out, and the profile is built
    for the most common length by default (the summary says how many were
    dropped). Hard-clipped reads are kept, without their clipped cycles.
    Reads longer than `--max-readlen` (10,000 bases, hard clips included)
    are skipped and counted, so that a corrupt CIGAR cannot exhaust the
    memory. Without `--len`, every length is counted but full statistics
    (about 5 kB per cycle) are kept for the lengths seen first only, up to
    48,000 cycles in all (every length from 1 to 300 bp fits); in the rare
    case where the most common length is not among them, seqProf stops,
    without writing anything, and asks for `--len`. When several lengths
    are equally common, the longest one whose statistics were kept is
    profiled.
  * `--mapq` (default 30), `--max-mm` (default 0.1: drop reads whose
    mismatches and indels exceed 10% of their aligned bases, probably
    misplaced; on well-mapped trusted regions many such reads are the run's
    worst reads rather than misplaced ones, and `--max-mm 1` keeps them),
    `--keep-dups`, `--keep-qcfail`. Secondary and supplementary
    alignments are never used.
  * The variation mask: a trusted site covered by at least `--mask-depth`
    reads (10) where one non-reference allele (a base, a deletion or an
    insertion) is carried by at least `--mask-frac` (0.2) of the reads and at
    least `--mask-alt` (3) of them is left out entirely. This removes the few
    true variants, paralog differences and reference errors that slip into the
    trusted regions; requiring three reads with the same allele keeps
    sequencing errors themselves from being masked. Below 10x it does nothing,
    so for low coverage the regions must be clean to start with.
    `--max-depth` leaves out sites with suspiciously high coverage (collapsed
    repeats). With `--no-mask` (and no `--max-depth`) the BAM files need not
    be sorted. Each time unsorted input moves to another contig, that contig
    has to be in memory: a contig met a second time is kept there when left,
    up to 1 GB in all, so a reference of up to about 1 GB costs one or two
    reads of the FASTA whatever the order. Beyond that, for a human genome
    for instance, each switch rereads a contig from the FASTA, which is slow
    (the summary counts these reads and warns): sort the BAM instead.
  * `--recal`: by default the profile keeps the qualities the sequencer
    reported, so the simulated reads have the same quality strings as yours,
    and ART's error rate is what those qualities claim. If they are not
    calibrated (the summary compares the predicted and observed rates, and
    the empirical quality of each reported value), `--recal` writes, for each
    cycle, the quality matching the error rate actually observed, so that ART
    reproduces your error rate instead. Values the data do not contradict are
    left alone.
  * `--no-ncalls`: leaves the N calls out of the quality distributions of the
    profiles (the statistics still count them). seqSim and art_illumina never
    write an N, so they would turn the low quality of an N call into a
    substitution, which the real N call is not. The built-in profiles of
    NOV6, NOVX, AVTI, BGI5 and G400 were made with `--recal --no-ncalls`.
  * `--no-damage`: leaves C>T and G>A out of the error counts (see the
    caveats).

Everything is deterministic: there is no random sampling, and the same input
gives the same output.

**Where do trusted regions come from?** The principle is to count errors only
where the sample is known to match the reference, so that every difference is
a sequencing error, and where reads are placed unambiguously. In rough order
of preference:

  * **PhiX174** spike-in. Most Illumina runs carry 1-5% PhiX (5,386 bp,
    NC_001422.1): haploid, clonal, and the classic control for this. Map the
    reads to your reference plus PhiX and give a BED covering the whole PhiX
    contig. Caveats: PhiX is GC-balanced but short, so with low spike-in you
    may have few reads, and its library was prepared differently from yours
    (no ancient DNA damage, a different insert size distribution); make sure
    the PhiX reads were not removed by the demultiplexing pipeline.
  * Other **clonal, haploid controls**: lambda phage (48.5 kb, used as a
    methylation control), E. coli or another bacterial isolate sequenced on
    the same run, or any haploid clonal genome whose exact sequence you have
    (assemble it from the same reads if needed). The whole genome is trusted,
    minus its repeats (rRNA operons, IS elements).
  * **Male chrX outside the pseudoautosomal regions** in a male human sample:
    one copy, so no heterozygous sites. Intersect it with a mappability track
    (Umap/Bismap k-mer uniqueness, https://bismap.hoffmanlab.org/, or GEM
    mappability for your read length), and remove segmental duplications
    (UCSC "genomicSuperDups"), the X-transposed region shared with chrY, and
    repeats if you want to be strict (UCSC RepeatMasker, simple repeats).
    Population variants (below) still matter for hemizygous sites, where the
    alternative allele is carried by every read; the mask removes them at
    10x or more.
  * **Mitochondrial DNA** is haploid and deeply covered, but heteroplasmy,
    nuclear copies (NUMTs) that attract reads, and its very high copy number
    (a different coverage regime, different library behavior) make it a
    second choice; mask known NUMT-like sequence and rely on the variation
    mask for heteroplasmies.
  * **Population panels**: regions where 1000 Genomes or gnomAD report no
    variant, intersected with high mappability. Useful for autosomes, but
    absence from a panel only means the variant is rare: private variants of
    your sample remain, which the mask must catch.
  * **Genome in a Bottle** reference samples (HG001-HG007): if you sequenced
    one of them, its benchmark regions minus its benchmark variants are
    confidently homozygous-reference, the best possible trusted set for a
    human sample.
  * **Ultra-conserved elements** (481 regions of at least 200 bp identical in
    human, mouse and rat, Bejerano et al. 2004): very rarely variable, but
    they add up to little more than 100 kb, so they give little data.

For human autosomes, heterozygous sites are the main contamination: at about
one per 1,000-1,500 bp in most humans, half the reads carry the other allele
there, which adds some 3-5 x 10^-4 mismatches per base, the same order as the
error rate of a good run. With enough coverage the mask removes them; at low
coverage, exclude the sample's own variant calls and a population panel.

`src/makeTrustedBed.py` combines such tracks into a trusted-region BED: the
intersection of the `--include` tracks minus the `--exclude` tracks and the
`--exclude-vcf` variants, each excluded feature padded by `--pad` bases (a few
bases around indels guard against alignment ambiguity), without pieces shorter
than `--min-len`. It uses bedtools when it is installed and the same
operations in pure Python otherwise (no dependency beyond Python 3). For
example, for chrX of a male sample (no data is downloaded, get the tracks
from the sites above; check that the contig names agree, chrX vs X):

    src/makeTrustedBed.py --contigs chrX \
        --include k100.umap.bed.gz \
        --exclude chrX_PAR_and_XTR.bed --exclude genomicSuperDups.bed.gz \
        --exclude rmsk.bed.gz --exclude-vcf gnomad.chrX.sites.vcf.gz \
        --pad 5 --min-len 200 -o trusted_chrX.bed
    src/seqProf -r hg38.fa -b trusted_chrX.bed -o myrun sample.bam

Genome-wide VCF panels are large: with the pure-Python code, restrict them to
the contigs you need with `--contigs`, or install bedtools.

To simulate with the result, give the profiles to seqSim (or art_illumina)
with the values seqProf printed, e.g.:

    src/seqSim -1 myrunR1.txt -2 myrunR2.txt \
        -ir 9e-05 -dr 0.00011 -ir2 0.00015 -dr2 0.00023 -p -l 150 ...

or, with seqSim only, the measured substitution types and indels of the
error model in place of art_illumina's uniform substitutions and 1 bp indels
(the indel rates then come from the model, no `-ir`/`-dr` needed):

    src/seqSim -1 myrunR1.txt -2 myrunR2.txt --errmodel myrunerrmodel.txt -p -l 150 ...

In a gargammel simulation, `--profile-prefix myrun` takes the place of `-ss`:
gargammel.pl then hands `-1 myrunR1.txt -2 myrunR2.txt` (`-1` alone with
`-se`) to seqSim or art_illumina, whichever `--sim` picks, and, if
`myrunerrmodel.txt` exists, `--errmodel myrunerrmodel.txt` to seqSim, which
then follows the measured substitution types and indels. art_illumina has no
error model: with `--sim art` gargammel.pl warns that the file is not used.
Without an error model file both give the same reads for the same `--seed`:

    gargammel.pl --profile-prefix myrun -n 1000000 --comp 0,0,1 -l 40 -o data/simulation data/

The profiles are as long as your reads, and so is the longest read length
they allow; without `-rl`, a profile shorter than the default of 75bp sets the
read length. Without an error model, gargammel.pl does not pass seqProf's
suggested indel rates on: it uses the default rates (or none with `--noindel`,
which also removes the error model's indels).
The indel rates seqProf suggests are for gargammel's art_illumina, whose indel
table is corrected (see "Sequencing indels" above); ART 2.5.8 as distributed
would produce far fewer indels with the same values.

**How it was validated.** Reads simulated by art_illumina with a built-in
profile come with their true alignments, so seqProf can be checked in a
closed loop: profile the simulated reads, simulate again with the learned
profile, and compare. On a 2 Mb synthetic genome at 30x (HiSeq 2500 2x150,
HiSeq 2000 2x100, MiSeq v3 2x250, HiSeq X 2x150, MiniSeq and HiSeq 2500
single-end), the learned profiles differ from the ones art_illumina uses
for `-ss` (the profiles compiled into it, which seqSim embeds too) only by
sampling noise (mean per-cycle difference in mean quality 0.004-0.019, total
variation distance 0.0003-0.004 per cycle), and the reads simulated with them
match the originals as closely as two runs with the built-in profile match
each other: same mean quality along the read, substitution rates within
1%, per-cycle error rates with no more outliers than between replicates, and
insertion and deletion rates within their counting noise. Realigning with bwa
mem gives the same profile and substitution rates (indels about 4% fewer,
from clipping near read ends). `tests/test_seqProf.sh` runs a small version of
this loop along with hand-made alignments covering the edge cases.

The comparison is with the compiled-in profiles, not with the files in ART's
`Illumina_profiles/` directory, and for one system they differ: `-ss HS25` at
150bp uses `HiSeq2500L150R1filter.txt`/`HiSeq2500L150R2filter.txt`, while
`HiSeq2500L150R1.txt`/`HiSeq2500L150R2.txt` next to them (commented out in
ART's source) have a mean quality lower by 1.0 (R1) and 1.9 (R2), up to 2.4
and 4.0 at some cycles. Every other shipped file holds exactly the
compiled-in profile of the same name.

**Caveats.**

  * Ancient DNA: deamination adds C>T at the 5' ends of reads (and G>A at the
    3' ends of double-stranded libraries), which the error counts would
    absorb; the summary warns when it sees that pattern. The profile itself
    only holds qualities, so this matters for `--recal` and for the reported
    rates. `--no-damage` leaves C>T and G>A out altogether, which also leaves
    out genuine C>T and G>A sequencing errors (about a sixth of them if
    errors were uniform), so the rates are slightly underestimated. Better:
    profile a modern library or the PhiX spike-in from the same run. Note also
    that ancient DNA reads are often adapter-trimmed and merged: only the
    reads of the profile length are used, so a profile from such data rests on
    the few untrimmed reads. Profile the raw, unmerged reads instead.
  * Library preparation adds errors that look like sequencing errors: PCR
    misincorporations, oxidative damage (8-oxoG, G>T on the first read with
    C>A on the second), end-repair artifacts. They end up in the error rates;
    the per-read and per-type columns of the stats file show such
    asymmetries, but ART cannot reproduce them.
  * Aligner bias: reads with many errors map worse or not at all, and aligners
    clip mismatches near read ends, so error rates from alignments tend to be
    underestimated, more so at the read ends and for indels; MAPQ and
    `--max-mm` filters add to this. Prefer a simple, well-mapped trusted
    reference, and keep the filters loose.
  * Overlapping mates of short inserts read the same bases twice; a PCR error
    is then counted once per mate.
  * ART's model has no sequence context: no homopolymer indels, no
    GGC-motif errors, no dependence between neighboring qualities (each cycle
    is drawn independently, so runs of low quality within a read are not
    reproduced), and substitution types are equally likely. Two quirks of ART
    itself show up when comparing profiles: with `-sp`, it draws the
    qualities of T bases from the G rows; and it cannot resolve a quality
    holding less than one millionth of a cycle's bases, which in its own HiSeq
    2500 150 bp R1 profile turns cycle 101's Q38 into Q41. seqProf merges
    such rare values into the quality below them, so its profiles are not
    affected.
    Also, art_illumina handles qualities up to 79 only, so higher ones (rare
    in Illumina data) are written as 79.
  * The profile is only as good as the trusted regions: too few reads give
    noisy distributions (the summary warns below 10,000 reads), and a high
    fraction of masked sites or of reads dropped for too many mismatches
    means the regions or the mapping should be checked.


Specifying damage/deamination:
-------------------------------------------------------------------------------------

If you use gargammel.pl or deamSim, you can speficiy deamination/damage using either:

1. Use Briggs model parametes (see Briggs, Adrian W., et al. "Patterns of damage in genomic DNA sequences from a Neandertal." Proceedings of the National Academy of Sciences 104.37 (2007): 14616-14621.)

    -damage v,l,d,s

The four parameters and what they do to a molecule are described in the section
on the Briggs model below.

2. Use a misincorporation matrix computed by mapDamage (https://ginolhac.github.io/mapDamage). This matrix is in the results directory created by mapDamage and is called "misincorporation.txt". There are 2 examples of such files:

    examplesMapDamage/results_LaBrana/misincorporation.txt
    examplesMapDamage/results_Ust_Ishim/misincorporation.txt

The first is from a  double-stranded library and the second a single-stranded one. To use either, you can use the wrapper script or deamSim as such:

    -mapdamage examplesMapDamage/results_LaBrana/misincorporation.txt double
    -mapdamage examplesMapDamage/results_Ust_Ishim/misincorporation.txt single

We suggest that you run mapDamage on the empirical data that you are trying to emulate and use the resulting misincorporation.txt file.

3. Specify a matrix of deamination rates, we use the following format, the first line is the header:

    	A->C	A->G	A->T	C->A	C->G	C->T	G->A	G->C	G->T	T->A	T->C	T->G
    	pos	rate_{A->C}	rate_{A->G}	rate_{A->T}	rate_{C->A}	rate_{C->G}	rate_{C->T}	rate_{G->A}	rate_{G->C}	rate_{G->T}	rate_{T->A}	rate_{T->C}	rate_{T->G}

The pos. is the position 0,1... after the fragment beginning/end. The rate is specified using the following: estimate  [estimate_low estimate_high]. For example, 0.3 [0.2 0.4] means that the rate of deamination is 0.3 or 30%.

example of a format:

	A->C	A->G	A->T	C->A	C->G	C->T	G->A	G->C	G->T	T->A	T->C	T->G
	0	1.853e-3 [1.726e-3..1.989e-3]	4.064e-3 [3.875e-3..4.263e-3]	3.269e-3 [3.099e-3..3.448e-3]	6.661e-3 [6.254e-3..7.094e-3] 3.057e-3 [2.785e-3..3.355e-3] 8.004e-2 [7.865e-2..8.145e-2] 1.236e-2 [    1.183e-2..1.292e-2] 4.131e-3 [3.828e-3..4.459e-3] 6.703e-3 [6.314e-3..7.116e-3] 3.845e-3 [3.624e-3..4.079e-3] 4.581e-3 [4.339e-3..4.836e-3] 2.169e-3 [2.005e-3..2.347e-3]
	1	1.986e-3 [1.849e-3..2.134e-3]	4.273e-3 [4.070e-3..4.487e-3]	3.030e-3 [2.859e-3..3.211e-3]	5.357e-3 [5.001e-3..5.738e-3] 3.188e-3 [2.916e-3..3.485e-3] 1.427e-2 [1.369e-2..1.488e-2] 9.514e-3 [    9.075e-3..9.974e-3]	3.316e-3 [3.061e-3..3.593e-3] 5.061e-3 [4.743e-3..5.400e-3] 3.421e-3 [3.216e-3..3.639e-3] 4.865e-3 [4.620e-3..5.124e-3]	2.201e-3 [2.038e-3..2.377e-3]

This follows the output of https://bitbucket.org/ustenzel/damage-patterns.git

4. You can use one of the precalculated rates of deamination in src/matrices/. There is a damage from single-strand and a double-strand libraries from the following study: 

    Lazaridis, Iosif, et al. "Ancient human genomes suggest three ancestral populations for present-day Europeans." Nature 513.7518 (2014): 409-413.

See the methylation question for adding different rates of deamination for methylated/unmethylated cytosine.


The Briggs model:
-------------------------------------------------------------------------------------

    -damage v,l,d,s

This is the model of:

    Briggs, Adrian W., et al. "Patterns of damage in genomic DNA sequences from a Neandertal." Proceedings of the National Academy of Sciences 104.37 (2007): 14616-14621.

Rather than giving a rate of C->T per position, it describes the physical state
of an ancient molecule and lets the damage pattern follow from it. Four
parameters are needed:

| parameter | meaning |
|---|---|
| `v` | probability that the molecule carries a nick |
| `l` | geometric parameter for the length of the single-stranded overhangs |
| `d` | probability that a cytosine in a double-stranded region is deaminated |
| `s` | probability that a cytosine in a single-stranded region is deaminated |

The maximum likelihood estimates of Briggs et al. for their Neandertal data are
`-damage 0.024,0.36,0.0097,0.68`, which is a reasonable starting point for a
double-stranded library.

### What the model says about one molecule

An ancient molecule is double-stranded in the middle and frayed at the ends,
where one strand extends past the other. Cytosine deaminates to uracil far more
readily when it is not paired, which is why the damage concentrates at the
ends: the single-stranded overhangs deaminate at `s`, the double-stranded
interior only at the much lower `d`. The uracils are read as thymine, so a
deaminated C appears as T.

The length of each overhang is drawn from a geometric distribution with
parameter `l`: `l` is the probability of stopping at each base, so a larger `l`
means shorter overhangs, and an overhang of length zero has probability `l`.
An overhang is as likely to leave the 5' strand protruding as the 3' one, and
the blunt-end repair step of the library preparation fills in the 3' overhangs
while leaving the 5' ones. Each end of the molecule therefore shows a
single-stranded region only half of the time.

Which substitution you see depends on which end you are at. A 5' overhang is
sequenced as it is, so its deaminated cytosines show up as C->T. A 3' overhang
is read on the complementary strand, where the same deamination appears as
G->A. That asymmetry — C->T at the 5' end, G->A at the 3' end — is the
signature of a double-stranded library, and it is what the model produces
without being told to.

Nicks are the second ingredient. A molecule with a nick, which happens with
probability `v`, is copied from the nick onwards along the other strand, so
everything downstream of the nick is read in the opposite orientation: the
double-stranded interior after the nick shows G->A instead of C->T. The nick
sits uniformly within the double-stranded region. A nick inside an overhang
would merely shorten it and is not observable, and Briggs et al. note that
molecules with a second nick on the opposite strand are lost during the repair,
which "causes the distribution of first nicks in the sequenced fragments to be
uniform rather than geometric".

Molecules so short that the two overhangs meet are single-stranded over their
whole length and deaminate at `s` everywhere.

### The rate you should expect at the first base

For the estimates above, the 5'-most base is inside a 5' overhang with
probability 0.5*(1-l) = 0.32 and deaminates there with probability s = 0.68;
the rest of the time it is double-stranded and deaminates with probability
d = 0.0097, which works out at about 22%. Simulated fragments come out at
21-22% C->T at the first position and the same G->A at the last one, which is
the ~21% reported by Briggs et al. The rate then falls off geometrically with
the distance from the end, by a factor of about (1-l) per base:

    position from 5' end     1      2      3      4      5      6
    C->T                     0.215  0.143  0.099  0.067  0.043  0.033

For comparison, the pre-1.1.5 behavior kept by `-damagelegacy` starts at 0.440
for the same parameters.

### Note on versions before 1.1.5

Two aspects of this model were implemented incorrectly up to gargammel 1.1.4 and were corrected afterwards:

  * The factor of one half above was missing: gargammel drew a geometric overhang at both ends unconditionally, as though the blunt-end repair never removed one. This doubled the rate of C->T and G->A at the terminal positions. With the parameters of Briggs et al. the 5'-most C->T rate came out at 44% instead of the 21% reported in that paper.

  * The nick was placed geometrically rather than uniformly, and it was looked for across the single-stranded overhangs as well, where a nick is not observable. This shifted the C->T/G->A crossover in the interior of the molecule towards the 5' end. The effect is bounded by `d` and is therefore much smaller than the one above.

If you need to reproduce a simulation made with an earlier version, use `-damagelegacy` instead of `-damage` (or pass `--damagelegacy` to gargammel.pl, which switches every `-damage*` option at once). It takes the same four parameters and restores the previous behavior exactly.


Can I specify different rates of misincorporation due to deamination for the endogenous/bacterial/human contaminant sources?
-------------------------------------------------------------------------------------

Yes, please refer to the options of the wrapper script gargammel.pl


Is it possible to specify different rates of deamination for methylated and unmethylated bases?
-------------------------------------------------------------------------------------

Yes. In the endogenous genome, specify methylated cytosine as 'c' (lowercase c) and unmethylated cytosine as 'C' (uppercase C). You can specify multiple cells using the following directory structure:

    input/
    input/endo
    input/endo/C0
    input/endo/C0/chr20_0_split1.fa
    input/endo/C0/chr20_0_split1.fa.fai
    input/endo/C0/chr20_0_split2.fa
    input/endo/C0/chr20_0_split2.fa.fai
    input/endo/C1
    input/endo/C1/chr20_1_split1.fa
    input/endo/C1/chr20_1_split1.fa.fai
    input/endo/C1/chr20_1_split2.fa
    input/endo/C1/chr20_1_split2.fa.fai
    input/endo/C2
    input/endo/C2/chr20_2_split1.fa
    input/endo/C2/chr20_2_split1.fa.fai
    input/endo/C2/chr20_2_split2.fa
    input/endo/C2/chr20_2_split2.fa.fai

Where C0 reprensents the first cell, C1 the second and so forth. A lower case C 'c' is a methylated C and an uppercase 'C' is a an unmethylated C. To create these files from a reference and a methylation map, please see the script src/addMethyl.pl which needs to be modified (hardcoded paths).

Methylated and unmethylated cytosines on the - strand can be specified using 'g' and 'G'. Once this is done, you can specify the option:  --methyl for gargammel.pl.  When using --methyl, you can then specify different matrix files for rates of deamination for nonmethylated and methylated cytosines:

    -matfilenonmeth    [matrix file prefix] Read the matrix file of substitutions for non-methylated Cs
    -matfilemeth       [matrix file prefix] Read the matrix file of substitutions for methylated Cs


How can I get an ancient DNA composition profile for gargammel?
-------------------------------------------------------------------------------------

By composition we mean the base frequency at the breaks. You could generate it manually, the format is as follows:

    # comment
    Chr	End	Std	Pos	A	C	G	T	Total
    [chr]	['5p' or '3p']	['+' or '-']	[pos wrt the 5p/3p end]	[count A]	[count C]	[count G]	[count T]	[sum of counts]
 
For instance:

	# table produced by mapDamage version 2.0.5-1-ge06bd84
	# using mapped file Ust_Ishim.hg19_1000g.bam and human_g1k_v37.fasta as reference file
	# Chr: reference from sam/bam header, End: from which termini of DNA sequences, Std: strand of reads
	Chr	End	Std	Pos	A	C	G	T	Total
	21	3p	+	-4	177086	83624	114115	150943	525768
	21	3p	+	-3	191241	80099	104155	150269	525764
	21	3p	+	-2	197747	63995	127660	136360	525762
	21	3p	+	-1	180637	49770	79519	215833	525759
	21	3p	+	1	188505	79678	204246	53417	525846
	21	3p	+	2	156848	74009	128222	166767	525846
	21	3p	+	3	188608	75382	113613	148243	525846
	21	3p	+	4	173245	84205	117226	151170	525846

The lines above specify the base count close +/- 4 bases to the 3p end for fragments mapping to the + strand. An example of this type of file is found here: src/dnacomp.txt

Such a file can be generated using mapDamage2.0: 

	Jonsson, Hakon, et al. "mapDamage2.0: fast approximate Bayesian estimates of ancient DNA damage parameters." Bioinformatics (2013): btt193.

It is normally called "dnacomp.txt" in the output directory, you can filter a single chromosome (in this case 21) using this command:

	grep "^21\|^#\|^Chr"  /path to mapDamage output/results_[sample name]/dnacomp.txt >  dnacomp.txt


Empirical damage and insert size profiles:
-------------------------------------------------------------------------------------

`examples_damage_inserts/` holds ready-made damage profiles and fragment length
distributions measured from seven published ancient human genomes, so that a
simulation can be given the damage and the fragment sizes of a real sample
rather than parameters picked by hand. For each sample there are five files:

| file | what it is | used by |
|---|---|---|
| `[sample].5p.prof` | substitution rates over the first 20 bases of the 5' end | deamSim `-profile` |
| `[sample].3p.prof` | the same for the 3' end | deamSim `-profile` |
| `[sample].isize.gz` | the fragment length distribution, as `length[TAB]count` | fragSim `-f` or gargammel.pl `-f`, as is |
| `[sample].pdf` | a plot of that length distribution | for looking at |
| `[sample].damage.pdf` | a plot of the damage profiles | for looking at |

The samples span a wide range of damage and fragment lengths, which is the
point of having several: pick the one closest to the data you want to emulate.
The rates below are C->T at the first 5' base and G->A at the first 3' base,
the two numbers that most immediately characterize a double-stranded library:

| sample | 5' C->T | 3' G->A | median length | site / study |
|---|---|---|---|---|
| `cth842` | 0.409 | 0.412 | 52 | Çatalhöyük, Anatolia — Yaka et al. 2021 |
| `ATP2` | 0.313 | 0.314 | 56 | El Portalón, Atapuerca — Günther et al. 2015 |
| `I1072` | 0.228 | 0.219 | 41 | ancient Near East — Lazaridis et al. 2016 |
| `prs012` | 0.096 | 0.197 | 89 | Primrose Grange, Ireland — Sánchez-Quinto et al. 2019 |
| `sf12` | 0.022 | 0.292 | 63 | Stora Förvar, Gotland — Günther et al. 2018 |
| `irk034` | 0.027 | 0.026 | 90 | Lake Baikal, northeast Asia — Kılınç et al. 2021 |
| `Ust_Ishim` | 0.022 | 0.039 * | 53 | Ust'-Ishim, western Siberia — Fu et al. 2014 |

\* Ust'-Ishim came from a **single-stranded** library, and its profile shows it:
C->T at *both* ends and no G->A at all, where the six double-stranded libraries
show C->T at the 5' end and the mirror-image G->A at the 3' end. The starred
number is therefore 3' C->T. If you want a single-stranded library, this is the
one to use.

### Using them

deamSim's `-profile` takes a *prefix* to which it appends `5p.prof` and
`3p.prof`, so the prefix here ends in a dot:

    src/deamSim -profile examples_damage_inserts/ATP2. frags.fa.gz > damaged.fa

Note that `gargammel.pl` itself has no `-profile` option: the wrapper takes
damage as `-matfile` (a substitution matrix, `5.dat`/`3.dat`), `-mapdamage` or
`-damage`, none of which reads the `.prof` format. To simulate with these
profiles, drive the programs yourself, which is what the one-liner near the top
of this README is for:

    src/fragSim -n 1000000 -f examples_damage_inserts/ATP2.isize.gz --seed 1 ref.fa \
     | src/deamSim -profile examples_damage_inserts/ATP2. --seed 2 /dev/stdin \
     | src/adptSim -l 75 -artp /dev/stdout --seed 3 /dev/stdin \
     | art_src_MountRainier/art_illumina -ss HS25 -amp -na -p -l 75 -c 1 -rs 4 \
        -i - --fq1 sim_s1.fq.gz --fq2 sim_s2.fq.gz

That gives one source with the damage and the fragment lengths of the chosen
sample. For a run that mixes endogenous, contaminant and microbial sources you
need gargammel.pl, and therefore a matrix rather than a profile.

The length distributions need no conversion: `-f` takes `length[TAB]count` as
well as `length[TAB]frequency` (since version 1.2.1) and normalizes the second
column itself.

    ./gargammel.pl -n 1000000 --comp 0,0,1 \
        -f examples_damage_inserts/ATP2.isize.gz -o data/simulation data/

The files work with `gargammel.pl -f` as well as `fragSim -f`; it is only the
damage profiles that gargammel.pl cannot take.

### Something to check before using these

* **`prs012` and `sf12` are strongly asymmetric between their two ends**
  (0.096 against 0.197, and 0.022 against 0.292), rather than showing the
  near-equal 5' C->T and 3' G->A of the other double-stranded libraries. Look
  at the profiles before assuming they behave like the rest.

### How they were made

The damage profiles come from
[bam2prof](https://github.com/grenaud/bam2prof) over the first 20 bases,
`-double` for every sample except Ust'-Ishim, which used `-single`:

    bam2prof -length 20 -double -5p ATP2.5p.prof -3p ATP2.3p.prof [sample].bam

and the length distributions from
[insertsize](https://github.com/grenaud/insertsize):

    insize [sample].bam | sort -n | uniq -c \
     | awk '{ print $2 "\t" $1 }' | gzip > ATP2.isize.gz

To add a sample of your own, run those two programs over your BAM.

### Sources of the samples

    Fu, Qiaomei, et al. "Genome sequence of a 45,000-year-old modern human from
    western Siberia." Nature 514.7523 (2014): 445-449.

    Günther, Torsten, et al. "Ancient genomes link early farmers from Atapuerca
    in Spain to modern-day Basques." PNAS 112.38 (2015): 11917-11922.

    Lazaridis, Iosif, et al. "Genomic insights into the origin of farming in the
    ancient Near East." Nature 536.7617 (2016): 419-424.

    Günther, Torsten, et al. "Population genomics of Mesolithic Scandinavia:
    Investigating early postglacial migration routes and high-latitude
    adaptation." PLoS Biology 16.1 (2018): e2003703.

    Sánchez-Quinto, Federico, et al. "Megalithic tombs in western and northern
    Neolithic Europe were linked to a kindred society." PNAS 116.19 (2019):
    9469-9474.

    Kılınç, Gülşah Merve, et al. "Human population dynamics and Yersinia pestis
    in ancient northeast Asia." Science Advances 7.2 (2021): eabc4587.

    Yaka, Reyhan, et al. "Variable kinship patterns in Neolithic Anatolia
    revealed by ancient genomes." Current Biology 31.11 (2021): 2455-2468.


How can I specify the size distribution?
-------------------------------------------------------------------------------------

Ancient DNA molecules tend to be fragmented and can be very short but tend to have a specific shape. Both for the wrapper script (gargammel.pl) and the fragment simulation program (fragSim), there are are 4 ways to specify the :

1) Specify a fixed length using -l 
------------

2) Open a file containing the size distribution using -s, one empirical fragment length per line eg:
------------
~~~~
82
95
66
144
87
68
74
48
77
43
~~~~
------------
3) Open a file containing the size frequencies using -f in the format "size[TAB]freq" eg:
------------
~~~~
40	0.017096
41	0.01832
42	0.0201954
43	0.018399
44	0.0195637
45	0.0198993
46	0.0196822
47	0.0209456
48	0.0203929
49	0.0199783
50	0.0204323
~~~~

------------
4) Specify the size distribution using parameters from a log-normal distribution, using options --loc and --scale.
------------


How can I get parameters for the size distribution?
-------------------------------------------------------------------------------------

If you wish to specify the aDNA fragment size distribution as a log-normal, you can use the following script to infer the location and scale parameters:

	#!/usr/bin/env Rscript-3.2.0
	library(fitdistrplus)
	library(MASS)
		
	args=(commandArgs(TRUE))
	
	data <- read.table(args[1]);
		
	df<-fitdistr(data$V1, "lognormal")
	
	print(df);

You can change the header to suit the version of R that you have.

Bacterial databases:
-------------------------------------------------------------------------------------

For the input/bact/ directory which represent the microbial contamination, gargammel needs a set of fasta files that represent the different microbes. **Each file corresponds to exactly one microbial species.** Each fasta file must contain the genome of the microbial species, multiple scaffolds and plasmids are allowed. Each fasta file must also be faidx indexed. This directory must also contain a file called "list".  This file contains the list of every fasta files in that directory along with their relative abundance in the desired bacterial contamination. For example:

    bacteria1.fa	0.5
    bacteria2.fa	0.3
    bacteria3.fa	0.2

The abundance will be printed on the console when the program is launched. Some users have reported discrepancies between the original bacterial abundance and the printed one. Make sure that they are equal and that the bacterial abundance file uses UNIX carriage returns (use dos2unix or mac2unix to transform from DOS/MAC to Unix format).

Examples of bacterial databases:
-------------------------------------------------------------------------------------

If you wish to download an example of a suitable bacterial database, you can simply type:
   
     make bacterialex

this will create a directory called bactDBexample/ which contains clovis/ and k14/, the profiled microbial communities from Rasmussen et al. "The genome of a Late Pleistocene human from a Clovis burial site in western Montana." Nature 506.7487 (2014): 225-229. and Seguin-Orlando et al. "Genomic structure in Europeans dating back at least 36,200 years." Science 346.6213 (2014): 1113-1118, respectively.

You can copy the files from the fasta/ directory into the input's bact/ directory as such
    
    cp -v bacterialex/clovis/fasta/* [path to input]/bact/

Creating bacterial databases from a metaBIT:
-------------------------------------------------------------------------------------

metaBIT [https://bitbucket.org/Glouvel/metabit] is a metagenomic profiler from high-throughput sequencing shotgun data. To download the fasta files based on a profile obtained using metaBIT's output, simply supply the "all_taxa.tsv" file, which details the different species and their abundances, make sure you are connected to the internet and use the retrieveFromMetabit script in as such:

    mkdir exampleBacteriaDB
    cd exampleBacteriaDB
    [copy the all_taxa.tsv in the current directory]
    src/microbial_fetcher/retrieveFromMetabit all_taxa.tsv

If you wish, you can enter your email for the ftp from NCBI (to avoid getting banned from the FTP):

   src/microbial_fetcher/retrieveFromMetabit all_taxa.tsv anonymous@server.net


This will download the necessary files from NCBI to create a database suitable for gargammel to simulate microbial species in the exampleBacteriaDB/fasta and run samtools faidx on each file. You need standard UNIX utilities such as awk/sed/python/curl/wget/gzip to be installed as well as samtools. Please move the fasta/ directory produced (exampleBacteriaDB/fasta in the example above) to the input/bact/. The file named "exampleBacteriaDB/fastafasta/list" is the list of bacterial species along with their abundance. Another file, "exampleBacteriaDB/Microbial_ID.log" details the strain/ID and ftp link used. retrieveFromMetabit uses GNU parallel (see O. Tange (2011): GNU Parallel - The Command-Line Power Tool, ;login: The USENIX Magazine, February 2011:42-47.), please make sure that it is installed.

If you want to use a uniform probability instead of a weighted list, go to "input/bact" and type (if fasta files end with .fa):

    total=`ls -1  input/bact/*fa |wc -l ` && ls -1 input/bact/*fa  | awk -v total="$total" ' {print $1"\t"(1/total)}' > input/bact/list


metaBIT ref: Louvel et al. "metaBIT, an integrative and automated metagenomic pipeline for analyzing microbial profiles from high-throughput sequencing shotgun data." Molecular ecology resources (2016).




Tutorial using empirical sequences for simulations:
-------------------------------------------------------------------------------------

To provide an example of using empirical VCF files to create sequences for the simulation, there is a folder exampleSeq/ with a Makefile. This makefile provides a simple example of creating 2 chromosomes (2 endogenous sequences + 2 contaminant sequences for a diploid genome) from VCF files. This makefile needs the following commands to be installed in the path:

* bedtools
* bgzip
* tabix
* samtools
* bcftools, must support "consensus" command

Make sure that you are connected to the internet and type:

    cd  exampleSeq/ 
    make

This will download the VCF files from the Altai Neanderthal (endogenous) and a present-day human of European descent (contaminant) create 4 files:
         
    inputfolder/endo/endo.2.fa
    inputfolder/endo/endo.1.fa
    inputfolder/cont/cont.1.fa
    inputfolder/cont/cont.2.fa

along with their respective fasta index. If you wish to add bacterial sequences to the mix, please see the section above about "Examples of bacterial databases" and you can copy some files to cont/ directory: cp -v  ../bactDBexample/k14/fasta/* inputfolder/bact/ 

To create a sample with say 10% present-day human contamination with fragment length of 40bp, run:
      
./gargammel.pl -c 0.5  --comp 0,0.1,0.9 -l 40    -o exampleSeq/simulationc10 exampleSeq/inputfolder/

If you have some microbial sequences, to create a sample with say 70% bacterial content, 5% present-day human contamination and 25% endogenous, run:
      
./gargammel.pl -c 0.5  --comp 0.7,0.05,0.25 -l 40    -o exampleSeq/simulationb70c5 exampleSeq/inputfolder/

FAQ and issues 
-------------------------------------------------------------------------------------

* I am getting:

    ./art_illumina: error while loading shared libraries: libgsl.so.0: cannot open shared object file: No such file or directory

Make sure you have libgsl installed and create a symbolic link:

     sudo ln -s  /usr/lib/x86_64-linux-gnu/libgsl.so.23.0.0   /usr/lib/libgsl.so.0 

* Can I know where on the genome of origin the fragment was sampled?

    Yes! fragSim, which generates the original fragments uses the following format: [CHROMOSOME NAME]:[STRAND]:[START]:[END]:[LENGTH]
    The overall wrapper (gargammel.pl) will add e1_ to endogenous fragments from the first reference and e2_ to endogenous fragments from the second reference. It will add c_X to the fragments from present-day human contaminants where X is the # of the genome and b_X to the fragments from bacterial contaminants where X is the # of the genome.

* Can gargammel simulate indels?

   Yes and no. gargammel does not currently insert indels as a result of sequencing errors. However, if you add indels in your input genome, it will handle them without any problems. 
