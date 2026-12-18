#!/bin/bash
#
# How the NOV6 (NovaSeq 6000), NOVX (NovaSeq X), AVTI (Element AVITI) and
# BGI5 (BGISEQ-500) profiles of seqSim were made: seqProf on reads of the
# Genome in a Bottle sample HG002 (NA24385), over the regions of chr20 where
# the GIAB v5.0q benchmark says HG002 is homozygous for the reference (GRCh38;
# GRCh37 for the BGISEQ-500, whose reads were aligned to hs37d5).
#
# This is a record of the commands rather than a polished tool.  It downloads
# about 4 GB of BAM slices (NOV6, AVTI) and 44 GB of FASTQ (NOVX), and the
# NovaSeq X reads must be aligned, which takes a few hours on 4 threads.
# The BGISEQ-500 lane is 106 GB of FASTQ and was aligned whole (by the
# PrimateProteins project); a bait as for the NovaSeq X would do as well.
#
# Needs: samtools (with network support), bwa, BBMap's bbduk.sh, fastp, python3,
# curl, and seqProf and makeTrustedBed.py from this repository.
#
#   bash src/seqsim_profiles/giab/make_giab_profiles.sh [work dir]
#
set -euo pipefail
SRC=$(cd "$(dirname "$0")/../.." && pwd)        # src/ of this repository
W=${1:-giab_profiles}
THREADS=${THREADS:-4}
mkdir -p "$W"/{ref,giab,bams,fastq,prof}
cd "$W"

GIAB=https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab
NOV6_BAM=https://storage.googleapis.com/deepvariant/case-study-testdata/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam
AVTI_BAM=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/Element_AVITI_20240920/HG002_Element-StdInsert_80x_GRCh38-GIABv3.bam
NOVX_FQ=https://storage.googleapis.com/brain-genomics-public/research/sequencing/fastq/novaseqx/HG002.novaseqX.30x
BGI5_FQ=$GIAB/data/AshkenazimTrio/HG002_NA24385_son/BGISEQ500/BGISEQ500_PCRfree_NA24385_CL100076190_L01_read

# References: each BAM is profiled against the reference it was aligned to.
[ -s ref/GRCh38_GIABv3.fa ] || { curl -sSf $GIAB/release/references/GRCh38/GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18.fasta.gz | gzip -cd > ref/GRCh38_GIABv3.fa; samtools faidx ref/GRCh38_GIABv3.fa; }
[ -s ref/GRCh38_no_alt.fa ]  || { curl -sSf https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz | gzip -cd > ref/GRCh38_no_alt.fa; samtools faidx ref/GRCh38_no_alt.fa; }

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

# NovaSeq 6000 and AVITI: the BAMs are indexed, so only chr20 is downloaded.
[ -s bams/NOV6.chr20.bam ] || samtools view -@$((THREADS-1)) -b -o bams/NOV6.chr20.bam "$NOV6_BAM" chr20
[ -s bams/AVTI.chr20.bam ] || samtools view -@$((THREADS-1)) -b -o bams/AVTI.chr20.bam "$AVTI_BAM" chr20

# NovaSeq X: FASTQ only.  Keep the pairs sharing a 31-mer with the parts of
# chr20 outside repeats (uppercase in UCSC's soft-masked hg38), and align
# those to the whole genome so that their mapping qualities mean what they
# would in a whole-genome alignment.  (For the shipped profile the bait also
# held the primate-conserved exons, +-300 bp, so that the same alignment served
# the validation in the README; this can only add reads that align to them.)
if [ ! -s bams/NOVX.chr20.bam ]; then
  for r in R1 R2; do [ -s fastq/NOVX.$r.fastq.gz ] || curl -sSf -o fastq/NOVX.$r.fastq.gz $NOVX_FQ.$r.fastq.gz; done
  curl -sSf https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/chr20.fa.gz | gzip -cd \
    | python3 -c 'import sys,re
s="".join(l.strip() for l in sys.stdin if not l.startswith(">"))
for m in re.finditer(r"[ACGT]{50,}",s): print(">chr20_%d\n%s"%(m.start(),m.group()))' > bait_chr20.fa
  bbduk.sh -Xmx40g t=$THREADS k=31 ref=bait_chr20.fa in1=fastq/NOVX.R1.fastq.gz in2=fastq/NOVX.R2.fastq.gz \
      outm1=fastq/NOVX.bait.R1.fq.gz outm2=fastq/NOVX.bait.R2.fq.gz
  [ -s ref/GRCh38_GIABv3.fa.sa ] || bwa index ref/GRCh38_GIABv3.fa
  bwa mem -t $THREADS -R '@RG\tID:NOVX\tSM:HG002\tPL:ILLUMINA' ref/GRCh38_GIABv3.fa fastq/NOVX.bait.R1.fq.gz fastq/NOVX.bait.R2.fq.gz \
    | samtools sort -@$((THREADS-1)) -o bams/NOVX.sorted.bam -
  # mark duplicates (the NovaSeq 6000 BAM comes duplicate-marked; seqProf skips flag 0x400)
  samtools collate -@$((THREADS-1)) -O -u bams/NOVX.sorted.bam bams/NOVX.collate \
    | samtools fixmate -@$((THREADS-1)) -m -u - - \
    | samtools sort -@$((THREADS-1)) -u - \
    | samtools markdup -@$((THREADS-1)) - bams/NOVX.all.bam
  samtools index bams/NOVX.all.bam
  samtools view -b -o bams/NOVX.chr20.bam bams/NOVX.all.bam chr20
fi

# BGISEQ-500: 2x100, aligned to hs37d5 (GRCh37), so the trusted regions are
# made again from the GRCh37 benchmark (55.8 Mb; for the shipped profile the
# conserved exons of chromosome 20, in GRCh37 coordinates, were also left out
# with --exclude, as for the others, which removes 31 kb).  Its reads were
# trimmed with fastp --detect_adapter_for_pe, re-paired (the files given to
# bwa were named *_repaired.fq.gz; the pairs fastp writes are already in step,
# so this step is left out here) and aligned with bwa mem 0.7.17; the
# duplicates are marked on the pairs with both mates on chromosome 20.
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
if [ ! -s bams/BGI5.chr20.bam ]; then
  for r in 1 2; do [ -s fastq/BGI5.R$r.fq.gz ] || curl -sSf -o fastq/BGI5.R$r.fq.gz ${BGI5_FQ}_$r.fq.gz; done
  fastp -w $THREADS --detect_adapter_for_pe -i fastq/BGI5.R1.fq.gz -I fastq/BGI5.R2.fq.gz \
      -o fastq/BGI5.trim.R1.fq.gz -O fastq/BGI5.trim.R2.fq.gz -j fastq/BGI5.fastp.json -h fastq/BGI5.fastp.html
  [ -s ref/hs37d5.fa.sa ] || bwa index ref/hs37d5.fa
  bwa mem -t $THREADS ref/hs37d5.fa fastq/BGI5.trim.R1.fq.gz fastq/BGI5.trim.R2.fq.gz \
    | samtools sort -@$((THREADS-1)) -o bams/BGI5.sorted.bam -
  samtools index bams/BGI5.sorted.bam
  samtools view -h bams/BGI5.sorted.bam 20 | awk -F'\t' '/^@/ || $7=="="' \
    | samtools collate -@$((THREADS-1)) -O -u - bams/BGI5.collate \
    | samtools fixmate -m -u - - \
    | samtools sort -@$((THREADS-1)) -u - \
    | samtools markdup -@$((THREADS-1)) - bams/BGI5.chr20.bam
  samtools index bams/BGI5.chr20.bam
fi

# Profiles, with seqProf's defaults (reported qualities, --qual-from overlap,
# --mapq 30, variation mask on).  Only the "." rows go into src/seqsim_profiles.
"$SRC/seqProf" -r ref/GRCh38_no_alt.fa -b trusted_chr20.bed -o prof/NOV6 bams/NOV6.chr20.bam 2> prof/NOV6.log
"$SRC/seqProf" -r ref/GRCh38_GIABv3.fa -b trusted_chr20.bed -o prof/AVTI bams/AVTI.chr20.bam 2> prof/AVTI.log
"$SRC/seqProf" -r ref/GRCh38_GIABv3.fa -b trusted_chr20.bed -o prof/NOVX bams/NOVX.chr20.bam 2> prof/NOVX.log
"$SRC/seqProf" -r ref/hs37d5.fa -b trusted_20.grch37.bed -o prof/BGI5 bams/BGI5.chr20.bam 2> prof/BGI5.log
for r in R1 R2; do
  grep -P '^\.\t' prof/NOV6$r.txt > prof/NovaSeq6000L151$r.txt
  grep -P '^\.\t' prof/NOVX$r.txt > prof/NovaSeqXL150$r.txt
  grep -P '^\.\t' prof/AVTI$r.txt > prof/AVITIL150$r.txt
  grep -P '^\.\t' prof/BGI5$r.txt > prof/BGISEQ500L100$r.txt
done
echo "Profiles in $W/prof; the indel rates are in the summaries prof/*.log (art_illumina rates line)."
