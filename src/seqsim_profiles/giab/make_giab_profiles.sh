#!/bin/bash
#
# How the NOV6 (NovaSeq 6000), NOVX (NovaSeq X), AVTI (Element AVITI), BGI5
# (BGISEQ-500) and G400 (DNBSEQ-G400) profiles of seqSim were made: seqProf on
# reads of the Genome in a Bottle sample HG002 (NA24385), over the regions of
# chr20 where the GIAB v5.0q benchmark says HG002 is homozygous for the
# reference (GRCh38; GRCh37 for the BGISEQ-500, whose reads were aligned to
# hs37d5).  Every base of every read is counted: soft clips become ungapped
# matches (unclip.py) and seqProf keeps reads with many mismatches (--max-mm 1).
#
# This is a record of the commands rather than a polished tool.  It downloads
# about 4 GB of BAM slices (NOV6, AVTI) and about 44 GB (NOVX), 113 GB (BGI5)
# and 54 GB (G400) of FASTQ; the baited FASTQ reads and the selected chr20
# pairs are aligned with bwa mem, a few hours each on 4 threads.
#
# Needs: samtools (with network support), bwa 0.7.17, BBMap's bbduk.sh,
# python3, curl, and seqProf, makeTrustedBed.py, pairsel.py and unclip.py from
# this repository.
#
#   bash src/seqsim_profiles/giab/make_giab_profiles.sh [work dir]
#
set -euo pipefail
SRC=$(cd "$(dirname "$0")/../.." && pwd)        # src/ of this repository
GIABDIR=$SRC/seqsim_profiles/giab
W=${1:-giab_profiles}
THREADS=${THREADS:-4}
mkdir -p "$W"/{ref,giab,bams,fastq,prof,tmp}
cd "$W"

GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
NOV6_BAM=https://storage.googleapis.com/deepvariant/case-study-testdata/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam
AVTI_BAM=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.bam
NOVX_FQ=https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseqx/HG002.novaseqX.30x
BGI5_FQ=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/BGISEQ500/BGISEQ500_PCRfree_NA24385_CL100076190_L01_read
G400_FQ=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/NIST_BGIseq_2x150bp_100x/reads
G400_LIBS="211109_M024_V350038332_L01_HUMuarfR092940-606 211109_M024_V350038332_L03_HUMuarfR092940-607"

# References: every selected pair is realigned to GRCh38-GIABv3 (hs37d5 for the
# BGISEQ-500, see below).
[ -s ref/GRCh38_GIABv3.fa ] || { curl -sSf $GIAB/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz | gzip -cd > ref/GRCh38_GIABv3.fa; samtools faidx ref/GRCh38_GIABv3.fa; }

# GIAB v5.0q HG002 benchmark (small variants and SVs).
V5=$GIAB/release/AshkenazimTrio/HG002_NA24385_son/v5.0q
for f in HG002_GRCh38_v5.0q_smvar.benchmark.bed HG002_GRCh38_v5.0q_smvar.vcf.gz HG002_GRCh38_v5.0q_stvar.vcf.gz; do
  [ -s giab/$f ] || curl -sSf -o giab/$f $V5/$f
done

# Trusted regions: benchmark regions of chr20 minus every benchmark small
# variant and SV, padded by 10 bp, pieces of at least 50 bp (55.9 Mb).
# (When making the shipped profiles, the primate-conserved exons used for the
# validation described in the README were also left out of this set with
# --exclude; they cover 30 kb of chr20, which makes no measurable difference.)
python3 "$SRC/makeTrustedBed.py" --contigs chr20 \
    --include giab/HG002_GRCh38_v5.0q_smvar.benchmark.bed \
    --exclude-vcf giab/HG002_GRCh38_v5.0q_smvar.vcf.gz \
    --exclude-vcf giab/HG002_GRCh38_v5.0q_stvar.vcf.gz \
    --genome ref/GRCh38_GIABv3.fa.fai --pad 10 --min-len 50 -o trusted_chr20.bed

# Download with resume: GIAB's server drops long transfers (curl error 18).
# The file gets its name only when complete (the shipped runs also checked the
# md5 sums of GIAB's md5.in files).
fetch(){ # fetch URL FILE
  local n=0
  until curl -sSf --retry 5 -C - -o "$2.part" "$1"; do
    n=$((n+1)); [ $n -lt 200 ] || { echo "giving up on $1" >&2; exit 1; }; sleep 10
  done
  mv "$2.part" "$2"
}

# NovaSeq 6000 and AVITI: the BAMs are indexed, so only chr20 is downloaded.
[ -s bams/NOV6.chr20.bam ] || { samtools view -@$((THREADS-1)) -b -o bams/NOV6.chr20.bam "$NOV6_BAM" chr20; samtools index bams/NOV6.chr20.bam; }
[ -s bams/AVTI.chr20.bam ] || { samtools view -@$((THREADS-1)) -b -o bams/AVTI.chr20.bam "$AVTI_BAM" chr20; samtools index bams/AVTI.chr20.bam; }

# The FASTQ runs: keep the pairs sharing a 31-mer with the parts of chr20
# outside repeats (uppercase in UCSC's soft-masked hg38), and align those to the
# whole genome so that their mapping qualities mean what they would in a
# whole-genome alignment.  (For the shipped profiles the bait also held the
# primate-conserved exons, +-300 bp, so that the same alignment served the
# validation in the README; this can only add reads that align to them.)
[ -s bait_chr20.fa ] || curl -sSf https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz | gzip -cd \
  | python3 -c 'import sys,re
s="".join(l.strip() for l in sys.stdin if not l.startswith(">"))
for m in re.finditer(r"[ACGT]{50,}",s): print(">chr20_%d\n%s"%(m.start(),m.group()))' > bait_chr20.fa
bait_align(){ # bait_align SYS REF R1.fq.gz R2.fq.gz: baited pairs, bwa mem, sorted BAM
  local S=$1 REF=$2
  if [ ! -s bams/$S.bait.bam.bai ]; then
    bbduk.sh -Xmx40g t=$THREADS k=31 ref=bait_chr20.fa in1=$3 in2=$4 \
        outm1=fastq/$S.bait.R1.fq.gz outm2=fastq/$S.bait.R2.fq.gz
    [ -s $REF.sa ] || bwa index $REF
    bwa mem -t $THREADS $REF fastq/$S.bait.R1.fq.gz fastq/$S.bait.R2.fq.gz \
      | samtools sort -@$((THREADS-1)) -o bams/$S.bait.bam -
    samtools index bams/$S.bait.bam
  fi
}
for r in R1 R2; do [ -s fastq/NOVX.$r.fastq.gz ] || fetch $NOVX_FQ.$r.fastq.gz fastq/NOVX.$r.fastq.gz; done
bait_align NOVX ref/GRCh38_GIABv3.fa fastq/NOVX.R1.fastq.gz fastq/NOVX.R2.fastq.gz

# DNBSEQ-G400: two library-lane pairs of the run, raw base calls (GIAB's BAM of
# this run has recalibrated qualities, so it is not used).
for L in $G400_LIBS; do for r in 1 2; do
  [ -s fastq/${L}_$r.fq.gz ] || fetch $G400_FQ/${L}_$r.fq.gz fastq/${L}_$r.fq.gz
done; done
if [ ! -s fastq/G400.R2.fq.gz ]; then
  for r in 1 2; do for L in $G400_LIBS; do cat fastq/${L}_$r.fq.gz; done > fastq/G400.R$r.fq.gz; done
fi
bait_align G400 ref/GRCh38_GIABv3.fa fastq/G400.R1.fq.gz fastq/G400.R2.fq.gz

# BGISEQ-500: 2x100, aligned to hs37d5 (GRCh37), so the trusted regions are
# made again from the GRCh37 benchmark (55.8 Mb; for the shipped profile the
# conserved exons of chromosome 20, in GRCh37 coordinates, were also left out
# with --exclude, as for the others, which removes 31 kb).  The reads are used
# as delivered: no adapter trimming or quality filter (fastp's default filter
# would drop 2% of the reads, the worst ones).  The GRCh38 bait catches the
# chromosome 20 reads of GRCh37 just as well.
V537=$GIAB/release/AshkenazimTrio/HG002_NA24385_son/v5.0q
for f in HG002_GRCh37_v5.0q_smvar.benchmark.bed HG002_GRCh37_v5.0q_smvar.vcf.gz HG002_GRCh37_v5.0q_stvar.vcf.gz; do
  [ -s giab/$f ] || curl -sSf -o giab/$f $V537/$f
done
[ -s ref/hs37d5.fa ] || { curl -sSf https://ftp-trace.ncbi.nlm.nih.gov/1000genomes/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz | gzip -cd > ref/hs37d5.fa; samtools faidx ref/hs37d5.fa; }
python3 "$SRC/makeTrustedBed.py" --contigs 20 \
    --include giab/HG002_GRCh37_v5.0q_smvar.benchmark.bed \
    --exclude-vcf giab/HG002_GRCh37_v5.0q_smvar.vcf.gz \
    --exclude-vcf giab/HG002_GRCh37_v5.0q_stvar.vcf.gz \
    --genome ref/hs37d5.fa.fai --pad 10 --min-len 50 -o trusted_20.grch37.bed
for r in 1 2; do [ -s fastq/BGI5.R$r.fq.gz ] || fetch ${BGI5_FQ}_$r.fq.gz fastq/BGI5.R$r.fq.gz; done
bait_align BGI5 ref/hs37d5.fa fastq/BGI5.R1.fq.gz fastq/BGI5.R2.fq.gz

# Every system the same way from here:
# 1. pairsel.py: the pairs with both mates on the contig, facing each other, with
#    an insert (between the unclipped 5' ends) of at least read length + 10 and
#    at most 2000 bp: no adapter read-through, chosen without looking at
#    mismatches, qualities or clips;
# 2. bwa mem (local, defaults) of those pairs to the whole genome, duplicates
#    marked;
# 3. unclip.py: soft clips become ungapped matches, so that seqProf compares
#    the clipped bases with the reference instead of skipping them;
# 4. seqProf with --max-mm 1 (keep the error-dense reads, which are mostly the
#    instrument's worst reads, not misplaced ones), --recal (each quality of
#    each cycle replaced by the error rate measured for it, so that the
#    simulated qualities are calibrated) and --no-ncalls (the N calls, which
#    seqSim never writes, left out of the quality distributions), otherwise
#    its defaults (--qual-from overlap, --mapq 30, variation mask on).  It
#    also writes the error model, prof/SYSerrmodel.txt.
profile(){ # profile SYS SOURCE.bam CONTIG REF BED
  local S=$1 SRCBAM=$2 CTG=$3 REF=$4 BED=$5
  if [ ! -s bams/$S.sel.bam.bai ]; then
    samtools view -u -F 0x900 $SRCBAM $CTG \
      | samtools collate -O -u - tmp/$S.coll \
      | samtools view - \
      | python3 "$GIABDIR/pairsel.py" fastq/$S.sel.R1.fq fastq/$S.sel.R2.fq
    [ -s $REF.sa ] || bwa index $REF
    bwa mem -t $THREADS -R "@RG\tID:$S\tSM:HG002" $REF fastq/$S.sel.R1.fq fastq/$S.sel.R2.fq \
      | samtools collate -@$((THREADS-1)) -O -u - tmp/$S.c \
      | samtools fixmate -@$((THREADS-1)) -m -u - - \
      | samtools sort -@$((THREADS-1)) -T tmp/$S.s -u - \
      | samtools markdup -@$((THREADS-1)) -T tmp/$S.m - bams/$S.sel.bam
    samtools index bams/$S.sel.bam
  fi
  if [ ! -s bams/$S.uc.bam ]; then
    samtools view -h bams/$S.sel.bam | python3 "$GIABDIR/unclip.py" \
      | samtools sort -@$((THREADS-1)) -T tmp/$S.u -o bams/$S.uc.bam -
  fi
  "$SRC/seqProf" --max-mm 1 --recal --no-ncalls -r $REF -b $BED -o prof/$S bams/$S.uc.bam 2> prof/$S.log
}
G38=ref/GRCh38_GIABv3.fa
[ -s $G38.sa ] || bwa index $G38
profile NOV6 bams/NOV6.chr20.bam chr20 $G38 trusted_chr20.bed
profile NOVX bams/NOVX.bait.bam  chr20 $G38 trusted_chr20.bed
profile AVTI bams/AVTI.chr20.bam chr20 $G38 trusted_chr20.bed
profile G400 bams/G400.bait.bam  chr20 $G38 trusted_chr20.bed
profile BGI5 bams/BGI5.bait.bam  20    ref/hs37d5.fa trusted_20.grch37.bed

# Only the "." rows of the profiles go into src/seqsim_profiles, with the
# error models (a comment line naming the system added after the first line)
for p in NOV6:NovaSeq6000L151 NOVX:NovaSeqXL150 AVTI:AVITIL150 BGI5:BGISEQ500L100 G400:DNBSEQG400L150; do
  S=${p%%:*}; N=${p#*:}
  for r in R1 R2; do grep -P '^\.\t' prof/$S$r.txt > prof/$N$r.txt; done
  { head -n 1 prof/${S}errmodel.txt; echo "#$S: HG002, chr20, see src/seqsim_profiles/README.md"
    tail -n +2 prof/${S}errmodel.txt; } > prof/${N}errmodel.txt
done
echo "Profiles and error models in $W/prof; the art_illumina indel rates (--art-errors, --sim art) are in the summaries prof/*.log (art_illumina rates line)."
