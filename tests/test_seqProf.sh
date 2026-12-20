#!/usr/bin/env bash
#
# Tests for seqProf.
#
# Hand-made alignments with known errors check the orientation of reverse
# reads, the error, indel and clip accounting, the read filters, the
# variation mask and the edge cases (empty BED, regions at contig ends,
# single-end data, unsorted input, several BAM files), and the error model
# (substitution counts and indel length histograms in [prefix]errmodel.txt
# and in the #INDEL section of the statistics).  If art_illumina has been
# built, a small closed loop follows: reads simulated with a built-in
# profile, profiled, and simulated again with the learned profile.
#
# Needs samtools to turn the SAM files into BAM (the tests are skipped
# without it).
#
# Usage:  tests/test_seqProf.sh [--keep] [--seqprof path/to/seqProf]
#                               [--art path/to/art_illumina]
#
# Returns 0 if every test passed, 1 otherwise.
#

export LC_ALL=C

TESTDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
GARGDIR="$( dirname "$TESTDIR" )"
SP="$GARGDIR/src/seqProf"
ART="$GARGDIR/art_src_MountRainier/art_illumina"
KEEP=""

while [ $# -gt 0 ]; do
    case "$1" in
	--keep)    KEEP=1; shift ;;
	--seqprof) SP="$2"; shift 2 ;;
	--art)     ART="$2"; shift 2 ;;
	-h|--help) sed -n '2,22p' "$0" | sed 's/^# \?//'; exit 0 ;;
	*)         echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

NPASS=0; NFAIL=0; NSKIP=0
pass() { NPASS=$((NPASS+1)); printf '  ok   %s\n' "$1"; }
fail() { NFAIL=$((NFAIL+1)); printf '  FAIL %s\n' "$1"; [ -n "${2:-}" ] && printf '       %s\n' "$2"; return 0; }
skip() { NSKIP=$((NSKIP+1)); printf '  skip %s (%s)\n' "$1" "$2"; }
eq()   { if [ "x$2" = "x$3" ]; then pass "$1"; else fail "$1" "expected [$2] but got [$3]"; fi; }
group() { printf '\n== %s\n' "$1"; }

if [ ! -x "$SP" ]; then echo "seqProf not built ($SP), run make first" >&2; exit 1; fi
if ! command -v samtools >/dev/null 2>&1; then
    echo "samtools not found: seqProf tests skipped"
    exit 0
fi

W=$(mktemp -d "${TMPDIR:-/tmp}/seqprof-test.XXXXXX") || exit 1
[ -z "$KEEP" ] && trap 'rm -rf "$W"' EXIT
[ -n "$KEEP" ] && echo "working directory: $W"

# A pseudo-random reference, the same on every machine: chr1 (2000 bp) and chr2 (500 bp)
awk 'BEGIN{ s=12345; split("A C G T",b," ");
    n["chr1"]=2000; n["chr2"]=500;
    for(c=1;c<=2;c++){ name="chr" c; printf(">%s\n",name); line="";
        for(i=0;i<n[name];i++){ s=(s*1103515245+12345)%2147483648; line=line b[int(s/65536)%4+1];
            if(length(line)==60){ print line; line="" } }
        if(line!="") print line } }' > "$W/ref.fa"
R1=$(awk '/^>/{c++; next} c==1' "$W/ref.fa" | tr -d '\n')
R2=$(awk '/^>/{c++; next} c==2' "$W/ref.fa" | tr -d '\n')

# other(b): a different base; comp(b): its complement
other() { case "$1" in A) echo C;; C) echo G;; G) echo T;; T) echo A;; esac; }
comp()  { case "$1" in A) echo T;; C) echo G;; G) echo C;; T) echo A;; esac; }

HDR=$'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:2000\n@SQ\tSN:chr2\tLN:500'
QI="IIIIIIIIII"          # Q40
QR="+,-./01234"          # Q10..Q19 in SEQ order
# sam NAME FLAG CHR POS MAPQ CIGAR SEQ QUAL
sam() { printf '%s\t%s\t%s\t%s\t%s\t%s\t*\t0\t0\t%s\t%s\n' "$@"; }

#########################################################################
group "orientation, errors, indels and clips"
# (1-based positions; every read is 10 bp unless said otherwise)
s=${R1:200:10}; m=${s:2:1}; x=$(other "$m")
r_mm="${s:0:2}$x${s:3}"               # mismatch at SEQ index 2 of a reverse read
s=${R1:300:10}; mf=${s:2:1}; xf=$(other "$mf")
f_mm="${s:0:2}$xf${s:3}"              # mismatch at SEQ index 2 of a forward read
{
echo "$HDR"
sam fwd      0 chr1 101 60 10M  "${R1:100:10}" "$QR"
sam rev     16 chr1 201 60 10M  "$r_mm"        "$QR"
sam fmm      0 chr1 301 60 10M  "$f_mm"        "$QI"
sam soft     0 chr1 401 60 2S8M "$(other ${R1:398:1})$(other ${R1:399:1})${R1:400:8}" "$QI"
sam hard     0 chr1 501 60 2H8M "${R1:500:8}"  "IIIIIIII"
sam ins      0 chr1 601 60 5M1I4M "${R1:600:5}A${R1:605:4}" "$QI"
sam del      0 chr1 701 60 5M2D5M "${R1:700:5}${R1:707:5}" "$QI"
sam lowmq    0 chr1 801 10 10M  "${R1:800:10}" "$QI"
sam second 256 chr1 801 60 10M  "${R1:800:10}" "$QI"
sam supp  2048 chr1 801 60 10M  "${R1:800:10}" "$QI"
sam dup   1024 chr1 801 60 10M  "${R1:800:10}" "$QI"
sam qcf    512 chr1 801 60 10M  "${R1:800:10}" "$QI"
sam long     0 chr1 901 60 12M  "${R1:900:12}" "IIIIIIIIIIII"
s=${R1:1000:10}
sam twomm    0 chr1 1001 60 10M "$(other ${s:0:1})${s:1:4}$(other ${s:5:1})${s:6}" "$QI"
sam outside  0 chr2 101 60 10M  "${R2:100:10}" "$QI"
sam unmapped 4 '*' 0 0 '*' "${R1:100:10}" "$QI"
} > "$W/hand.sam"
samtools view -b -o "$W/hand.bam" "$W/hand.sam" 2>/dev/null
printf 'chr1\t0\t2000\n' > "$W/chr1.bed"

# --max-mm 0.15: the read with one insertion has 9 aligned bases (1/9 > 10%),
# the one with two mismatches still goes (2/10)
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/h" "$W/hand.bam" 2> "$W/h.log"
eq "runs on the hand-made BAM" 0 $?
eq "R1 profile written" yes "$( [ -s "$W/hR1.txt" ] && echo yes || echo no)"
eq "no R2 profile for single-end data" no "$( [ -e "$W/hR2.txt" ] && echo yes || echo no)"
eq "profile has 6 symbols x 10 cycles x 2 lines" 120 "$(wc -l < "$W/hR1.txt" | tr -d ' ')"
for k in "secondary alignment:1" "supplementary alignment:1" "failed QC:1" "duplicate:1" \
	 "unmapped:1" "mapping quality below:1" "too many mismatches:1" "no aligned base in a trusted region:1"; do
    eq "skipped: ${k%%:*}" "${k##*:}" "$(grep "    ${k%%:*}" "$W/h.log" | awk '{print $NF}')"
done
eq "the 12 bp read is dropped (modal length 10)" "1 longer" "$(grep -o '[0-9]* longer' "$W/h.log")"
eq "soft-clipped bases reported" 2 "$(grep -o 'soft-clipped bases (never counted as errors): [0-9]*' "$W/h.log" | awk '{print $NF}')"
eq "hard-clipped read kept" 1 "$(grep -o 'reads with hard clips (kept, clipped cycles not counted): [0-9]*' "$W/h.log" | awk '{print $NF}')"

# Cycle 1 of the profile: Q10 from the forward read, Q19 from the reverse
# read (its last SEQ quality), Q40 from the others (the hard-clipped read
# has no cycle 1; the soft-clipped one does).
eq "cycle 1 qualities (reverse read reoriented)" "10 19 40" "$(awk -F'\t' '$1=="." && $2==0 {print; exit}' "$W/hR1.txt" | cut -f3- | tr '\t' ' ')"
eq "cycle 1 counts" "1 2 6" "$(awk -F'\t' '$1=="." && $2==0 {n++} n==2 {print; exit}' "$W/hR1.txt" | cut -f3- | tr '\t' ' ')"
eq "cycle 10 qualities" "10 19 40" "$(awk -F'\t' '$1=="." && $2==9 {print; exit}' "$W/hR1.txt" | cut -f3- | tr '\t' ' ')"
eq "cycle 10 counts: Q10 from the reverse read" "1 2 7" "$(awk -F'\t' '$1=="." && $2==9 {n++} n==2 {print; exit}' "$W/hR1.txt" | cut -f3- | tr '\t' ' ')"
eq "cycle 1 has no data from the hard-clipped read (6 reads, not 7)" 6 "$(awk -F'\t' '$1=="." && $2==0 {n++} n==2 {print $NF; exit}' "$W/hR1.txt")"
eq "cycle 3 has the hard-clipped read (7 reads)" 7 "$(awk -F'\t' '$1=="." && $2==2 {n++} n==2 {print $NF; exit}' "$W/hR1.txt")"
eq "per-base rows: N rows are empty" "N	0" "$(grep "^N$(printf '\t')0" "$W/hR1.txt" | head -n 1)"

# stats: columns 2 read, 3 cycle, 7 mismatches; substitution columns 9-20
col() { head -n 1 "$W/h.stats.tsv" | tr '\t' '\n' | grep -n -x "$1" | cut -d: -f1; }
cyc() { awk -F'\t' -v c="$1" -v k="$2" '$1=="CYCLE" && $3==c {print $k}' "$W/h.stats.tsv"; }
# forward mismatch at SEQ index 2 = cycle 3, type mf>xf
eq "forward mismatch at cycle 3, type $mf>$xf" 1 "$(cyc 3 "$(col "$mf>$xf")")"
# reverse mismatch at SEQ index 2 = cycle 8, type comp(m)>comp(x)
cm=$(comp "$m"); cx=$(comp "$x")
eq "reverse mismatch at cycle 8, type $cm>$cx (complemented)" 1 "$(cyc 8 "$(col "$cm>$cx")")"
eq "no other mismatch" 2 "$(awk -F'\t' '$1=="CYCLE"{s+=$7} END{print s}' "$W/h.stats.tsv")"
eq "insertion after cycle 5, at cycle 6" 1 "$(cyc 6 "$(col ins_bases)")"
eq "deletion of 2 bases after cycle 5" 2 "$(cyc 5 "$(col del_bases)")"
eq "soft-clipped and hard-clipped reads not compared at cycle 1" "5" "$(cyc 1 "$(col bases_compared)")"

#########################################################################
group "qualities from the trusted regions only, BED at a contig end"
printf 'chr1\t0\t105\nchr1\t1995\t2500\n' > "$W/ends.bed"   # past the end: clipped
"$SP" -r "$W/ref.fa" -b "$W/ends.bed" --qual-from region -o "$W/e" "$W/hand.bam" 2> "$W/e.log"
eq "runs with a BED reaching past the contig end" 0 $?
eq "trusted bp after clipping to the contig" "110" "$(grep -o '[0-9]* bp after merging and clipping' "$W/e.log" | awk '{print $1}')"
# only the first 5 bases of the forward read (cycles 1-5) are trusted
eq "region mode: cycle 1 has only the trusted base" "10" "$(awk -F'\t' '$1=="." && $2==0 {print $3; exit}' "$W/eR1.txt")"
eq "region mode: cycle 6 borrows from the nearest cycle with data" "14" "$(awk -F'\t' '$1=="." && $2==5 {print $3; exit}' "$W/eR1.txt")"
grep -q "had no quality data" "$W/e.log" && pass "warns about cycles without data" || fail "warns about cycles without data"
# reads on the first and the last 10 bases of chr1, BED on the first and last 5
{ echo "$HDR"
  sam first 0  chr1 1    60 10M "${R1:0:10}"    "$QI"
  sam last  16 chr1 1991 60 10M "${R1:1990:10}" "$QR"
} > "$W/ends.sam"
samtools view -b -o "$W/ends.bam" "$W/ends.sam" 2>/dev/null
printf 'chr1\t0\t5\nchr1\t1995\t2000\n' > "$W/ends2.bed"
"$SP" -r "$W/ref.fa" -b "$W/ends2.bed" -o "$W/e2" "$W/ends.bam" 2> "$W/e2.log"
eq "reads at both contig ends: 10 trusted bases compared" 10 "$(awk -F'\t' '$1=="CYCLE"{s+=$6} END{print s}' "$W/e2.stats.tsv")"
# forward read: SEQ 0-4 = cycles 1-5; reverse read: SEQ 5-9 = cycles 5-1
eq "  ... all at cycles 1-5" "2 2 2 2 2 0 0 0 0 0" "$(awk -F'\t' '$1=="CYCLE"{printf "%s%s", (n++?" ":""), $6}' "$W/e2.stats.tsv")"

#########################################################################
group "reference index"
mkdir -p "$W/fai"
cp "$W/ref.fa" "$W/fai/ref.fa"
samtools faidx "$W/fai/ref.fa" 2>/dev/null
"$SP" -r "$W/fai/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fi" "$W/hand.bam" 2> "$W/fi.log"
eq "a matching .fai is used silently, same profile" "0 $(cksum < "$W/hR1.txt")" "$(grep -c 'does not match' "$W/fi.log") $(cksum < "$W/fiR1.txt")"
# the index of the same sequences at 70 bases per line: every offset but the first is wrong
awk '/^>/{if(s!="")print s; print; s=""; next}{s=s $0} END{print s}' "$W/ref.fa" | fold -w 70 > "$W/fai/ref70.fa"
samtools faidx "$W/fai/ref70.fa" 2>/dev/null
cp "$W/fai/ref70.fa.fai" "$W/fai/ref.fa.fai"
"$SP" -r "$W/fai/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fs" "$W/hand.bam" 2> "$W/fs.log"
eq "a stale .fai is detected and ignored" 1 "$(grep -c 'does not match' "$W/fs.log")"
eq "  ... and the profile is the right one" "$(cksum < "$W/hR1.txt")" "$(cksum < "$W/fsR1.txt")"
# a contig added to the FASTA after indexing
cp "$W/ref.fa" "$W/fai/ref.fa"; samtools faidx "$W/fai/ref.fa" 2>/dev/null
printf '>chr3\nACGTACGT\n' >> "$W/fai/ref.fa"
"$SP" -r "$W/fai/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fa" "$W/hand.bam" 2> "$W/fa.log"
eq "a .fai missing a contig of the FASTA is ignored" 1 "$(grep -c 'does not match' "$W/fa.log")"
# an empty contig between chr1 and chr2: samtools leaves it out of the index,
# which still matches
awk '/^>chr2/{print ">empty"} {print}' "$W/ref.fa" > "$W/fai/ref.fa"; rm -f "$W/fai/ref.fa.fai"
samtools faidx "$W/fai/ref.fa" 2>/dev/null
eq "  (samtools indexes chr1 and chr2 only)" "chr1 chr2" "$(cut -f1 "$W/fai/ref.fa.fai" | tr '\n' ' ' | sed 's/ $//')"
"$SP" -r "$W/fai/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fe" "$W/hand.bam" 2> "$W/fe.log"
eq "a .fai without the empty contigs of the FASTA is used silently, same profile" "0 $(cksum < "$W/hR1.txt")" \
   "$(grep -c 'does not match' "$W/fe.log") $(cksum < "$W/feR1.txt")"
# ... and an index that lists it, with length 0
awk -F'\t' 'BEGIN{OFS="\t"} {print} $1=="chr1"{print "empty",0,$3+$2+int(($2+$4-1)/$4)+7,$4,$5}' "$W/fai/ref.fa.fai" > "$W/fai/e.fai"
eq "  (the hand-made entry points after >empty)" "chr2" \
   "$(tail -c +"$(awk -F'\t' '$1=="empty"{print $3+1}' "$W/fai/e.fai")" "$W/fai/ref.fa" | head -1 | tr -d '>')"
cp "$W/fai/e.fai" "$W/fai/ref.fa.fai"
"$SP" -r "$W/fai/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fe2" "$W/hand.bam" 2> "$W/fe2.log"
eq "a .fai listing the empty contig with length 0 is used silently too" "0 $(cksum < "$W/hR1.txt")" \
   "$(grep -c 'does not match' "$W/fe2.log") $(cksum < "$W/fe2R1.txt")"
# the empty contig given a sequence after indexing: stale
samtools faidx "$W/fai/ref.fa" 2>/dev/null
awk '/^>chr2/{print ">empty"; print "ACGTACGTAC"} {print}' "$W/ref.fa" > "$W/fai/ref2.fa"
cp "$W/fai/ref.fa.fai" "$W/fai/ref2.fa.fai"
"$SP" -r "$W/fai/ref2.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/fe3" "$W/hand.bam" 2> "$W/fe3.log"
eq "a .fai made when a contig was empty is stale once it has a sequence" 1 "$(grep -c 'does not match' "$W/fe3.log")"

#########################################################################
group "numeric options"
for o in "--mapq abc" "--mapq 30x" "--max-depth 1e3" "--len 0" "--max-mm none" "--mask-frac 2" "--mask-depth ten" "--max-readlen -5"; do
    "$SP" -r "$W/ref.fa" -b "$W/chr1.bed" $o -o "$W/opt" "$W/hand.bam" > /dev/null 2> "$W/opt.log"
    eq "$o is refused" 1 $?
done
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --mapq 5 --max-depth 0 --max-mm 0.15 -o "$W/opt" "$W/hand.bam" > /dev/null 2> "$W/opt.log"
eq "--mapq 5 --max-depth 0 accepted; the MAPQ 10 read is kept" "0 0" "$? $(grep -c 'mapping quality below' "$W/opt.log")"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --mask-alt 0 --mask-depth -2 -o "$W/opt" "$W/hand.bam" > /dev/null 2> "$W/opt.log"
eq "--mask-alt 0 and --mask-depth -2 are raised to 1, with a warning each" "0 2" "$? $(grep -c 'is taken as 1' "$W/opt.log")"

#########################################################################
group "empty BED"
: > "$W/empty.bed"
"$SP" -r "$W/ref.fa" -b "$W/empty.bed" -o "$W/n" "$W/hand.bam" 2> "$W/n.log"
eq "empty BED is an error by default" 1 $?
"$SP" -r "$W/ref.fa" -b "$W/empty.bed" --qual-from all -o "$W/n" "$W/hand.bam" 2> "$W/n.log"
eq "empty BED with --qual-from all: qualities only" 0 $?
eq "  ... profile written" yes "$( [ -s "$W/nR1.txt" ] && echo yes || echo no)"

#########################################################################
group "unsorted input, several inputs, paired reads"
{ echo "$HDR"; sam b 0 chr1 501 60 10M "${R1:500:10}" "$QI"; sam a 0 chr1 101 60 10M "${R1:100:10}" "$QI"; } > "$W/unsorted.sam"
samtools view -b -o "$W/unsorted.bam" "$W/unsorted.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/u" "$W/unsorted.bam" 2> "$W/u.log"
eq "unsorted BAM refused while masking" 1 $?
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --no-mask -o "$W/u" "$W/unsorted.bam" 2> "$W/u.log"
eq "unsorted BAM accepted with --no-mask" 0 $?
# reads alternating between the two contigs: each is read from the FASTA
# twice, then kept in memory; the result is that of the sorted reads
printf 'chr1\t0\t2000\nchr2\t0\t500\n' > "$W/both.bed"
{ echo "$HDR"
  for i in 0 1 2 3 4 5; do
      s=${R1:$((100*i+50)):10}; [ $i = 2 ] && s="$(other ${s:0:1})${s:1}"
      sam alt1_$i 0 chr1 $((100*i+51)) 60 10M "$s" "$QI"
      sam alt2_$i 0 chr2 $((50*i+11)) 60 10M "${R2:$((50*i+10)):10}" "$QR"
  done
} > "$W/alt.sam"
samtools view -b -o "$W/alt.bam" "$W/alt.sam" 2>/dev/null
samtools sort -o "$W/alts.bam" "$W/alt.bam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/both.bed" --no-mask -o "$W/alt" "$W/alt.bam" 2> "$W/alt.log"
"$SP" -r "$W/ref.fa" -b "$W/both.bed" --no-mask -o "$W/alts" "$W/alts.bam" 2> "$W/alts.log"
eq "unsorted, alternating contigs: same profile as sorted" "$(cksum < "$W/altsR1.txt")" "$(cksum < "$W/altR1.txt")"
eq "  ... and same statistics" "$(cksum < "$W/alts.stats.tsv")" "$(cksum < "$W/alt.stats.tsv")"
eq "  ... each contig read from the FASTA twice, then from memory" "4 2 8" \
   "$(grep -o 'read from the FASTA: [0-9]* times for [0-9]* contig(s), [0-9]*' "$W/alt.log" | grep -o '[0-9][0-9]*' | tr '\n' ' ' | sed 's/ $//')"

# Splitting a BAM in two and giving both gives the same profile as the whole
samtools view -h "$W/hand.bam" 2>/dev/null | awk '/^@/ || NR%2==0' | samtools view -b -o "$W/half1.bam" - 2>/dev/null
samtools view -h "$W/hand.bam" 2>/dev/null | awk '/^@/ || NR%2==1' | samtools view -b -o "$W/half2.bam" - 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --max-mm 0.15 -o "$W/two" "$W/half1.bam" "$W/half2.bam" 2> "$W/two.log"
eq "two inputs merged: same profile as one" "$(cksum < "$W/hR1.txt")" "$(cksum < "$W/twoR1.txt")"

# Paired reads: R1 and R2 profiled apart, R2 from flag 0x80
{ echo "$HDR"
  sam p 99  chr1 101 60 10M "${R1:100:10}" "$QI"
  sam p 147 chr1 151 60 10M "${R1:150:10}" "$QR"
} > "$W/pair.sam"
samtools view -b -o "$W/pair.bam" "$W/pair.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/p" "$W/pair.bam" 2> "$W/p.log"
eq "paired: R2 profile written" yes "$( [ -s "$W/pR2.txt" ] && echo yes || echo no)"
eq "paired: R2 cycle 1 is the last SEQ quality of the reverse mate" "19" "$(awk -F'\t' '$1=="." && $2==0 {print $3; exit}' "$W/pR2.txt")"

# Qualities above 79 would be read past the end of art_illumina's table
{ echo "$HDR"; sam hiq 0 chr1 101 60 10M "${R1:100:10}" "~~~~~~~~~~"; } > "$W/hiq.sam"
samtools view -b -o "$W/hiq.bam" "$W/hiq.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/hq" "$W/hiq.bam" 2> "$W/hq.log"
eq "Q93 written as 79, the highest art_illumina handles" 79 "$(awk -F'\t' '$1=="." && $2==0 {print $3; exit}' "$W/hqR1.txt")"
grep -q "quality above 79" "$W/hq.log" && pass "  ... with a warning" || fail "  ... with a warning"

# --no-ncalls: an N call (Q2 here) stays out of the quality distributions
s=${R1:100:10}
{ echo "$HDR"
  sam nc1 0 chr1 101 60 10M "N${s:1}" "#IIIIIIIII"
  sam nc2 0 chr1 101 60 10M "$s"      "IIIIIIIIII"
} > "$W/nc.sam"
samtools view -b -o "$W/nc.bam" "$W/nc.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/nc" "$W/nc.bam" 2> "$W/nc.log"
eq "N call counted in cycle 1 by default (Q2 and Q40)" "2 40" "$(awk -F'\t' '$1=="." && $2==0 {print; exit}' "$W/ncR1.txt" | cut -f3- | tr '\t' ' ')"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --no-ncalls -o "$W/nn" "$W/nc.bam" 2> "$W/nn.log"
eq "--no-ncalls: cycle 1 has only the Q40 base call" "40" "$(awk -F'\t' '$1=="." && $2==0 {print; exit}' "$W/nnR1.txt" | cut -f3- | tr '\t' ' ')"
eq "--no-ncalls: cycle 2 keeps both reads" "2" "$(awk -F'\t' '$1=="." && $2==1 {n++} n==2 {print $NF; exit}' "$W/nnR1.txt")"
grep -q "N calls left out" "$W/nn.log" && pass "  ... said in the summary" || fail "  ... said in the summary"
cmp -s "$W/nc.stats.tsv" "$W/nn.stats.tsv" && pass "  ... statistics unchanged" || fail "  ... statistics unchanged"

# A hard clip of 200M bases (a corrupt record) must not size the statistics
{ echo "$HDR"
  sam huge 0 chr1 101 60 200000000H10M "${R1:100:10}" "$QI"
  sam fine 0 chr1 201 60 10M "${R1:200:10}" "$QI"
  sam long50 0 chr1 301 60 50M "${R1:300:50}" "$(printf 'I%.0s' $(seq 50))"
} > "$W/hclip.sam"
samtools view -b -o "$W/hclip.bam" "$W/hclip.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/hc" "$W/hclip.bam" 2> "$W/hc.log"
eq "a read with a 200M base hard clip is skipped, not allocated" 0 $?
eq "  ... and counted as longer than --max-readlen" 1 "$(grep '    longer than --max-readlen' "$W/hc.log" | awk '{print $NF}')"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --max-readlen 20 -o "$W/hc2" "$W/hclip.bam" 2> "$W/hc2.log"
eq "--max-readlen 20 skips the 50 bp read too" 2 "$(grep '    longer than --max-readlen' "$W/hc2.log" | awk '{print $NF}')"

# Statistics are kept for the lengths seen first, up to 48,000 cycles: of
# 48 reads of 1000 to 1047 bp, those of 1000 to 1045 bp.  Reads of 1100 bp
# come last.
manylen() { # manylen N1100: the 48 reads, then N1100 reads of 1100 bp
    echo "$HDR"
    local i n
    for i in $(seq 0 47); do n=$((1000+i)); sam "len$n" 0 chr1 $((i+1)) 60 ${n}M "${R1:$i:$n}" "$(printf 'I%.0s' $(seq $n))"; done
    for i in $(seq 1 "$1"); do sam "len1100_$i" 0 chr1 $((800+i)) 60 1100M "${R1:$((799+i)):1100}" "$(printf 'I%.0s' $(seq 1100))"; done
}
manylen 2 > "$W/ml2.sam"; samtools view -b -o "$W/ml2.bam" "$W/ml2.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/ml2" "$W/ml2.bam" 2> "$W/ml2.log"
eq "the most common length without statistics is an error" 1 $?
grep -q "run seqProf again with --len 1100" "$W/ml2.log" && pass "  ... that asks for --len 1100" || fail "  ... that asks for --len 1100" "$(tail -n 1 "$W/ml2.log")"
eq "  ... and writes nothing, not even the stats" "no no" \
   "$([ -e "$W/ml2.stats.tsv" ] && echo yes || echo no) $([ -e "$W/ml2R1.txt" ] && echo yes || echo no)"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --len 1100 -o "$W/ml2l" "$W/ml2.bam" 2> "$W/ml2l.log"
eq "  ... and with --len 1100 the profile is written" "0 1100" "$? $(awk -F'\t' '$1=="."{n++} END{print n/2}' "$W/ml2lR1.txt")"
manylen 1 > "$W/ml1.sam"; samtools view -b -o "$W/ml1.bam" "$W/ml1.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/ml1" "$W/ml1.bam" 2> "$W/ml1.log"
eq "among equally common lengths, the longest with statistics is profiled" "0 1045" \
   "$? $(awk -F'\t' '$1=="."{n++} END{print n/2}' "$W/ml1R1.txt")"

#########################################################################
group "variation mask"
# 20 reads over position 1101; in 10 of them the base there is changed:
# a heterozygous site, masked; with --no-mask its 10 differences count.
{ echo "$HDR"
  for i in $(seq 0 19); do
      p=$((1092+i/4)); o=$((p-1)); off=$((1100-o))
      s=${R1:$o:10}
      if [ $((i%2)) = 0 ]; then s="${s:0:$off}$(other ${s:$off:1})${s:$((off+1))}"; fi
      sam het$i 0 chr1 $p 60 10M "$s" "$QI"
  done
} > "$W/het.sam"
samtools view -b -o "$W/het.bam" "$W/het.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/m" "$W/het.bam" 2> "$W/m.log"
eq "heterozygous site masked" 1 "$(grep -o '([0-9]* of' "$W/m.log" | tr -d '(' | awk '{print $1}')"
eq "no error counted at the masked site" 0 "$(awk -F'\t' '$1=="CYCLE"{s+=$7} END{print s}' "$W/m.stats.tsv")"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --no-mask -o "$W/m2" "$W/het.bam" 2> "$W/m2.log"
eq "--no-mask counts them" 10 "$(awk -F'\t' '$1=="CYCLE"{s+=$7} END{print s}' "$W/m2.stats.tsv")"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --mask-depth 21 -o "$W/m3" "$W/het.bam" 2> "$W/m3.log"
eq "not masked below --mask-depth" 10 "$(awk -F'\t' '$1=="CYCLE"{s+=$7} END{print s}' "$W/m3.stats.tsv")"

#########################################################################
group "error model and indel length histograms"
# model_check PREFIX: the counts of PREFIXerrmodel.txt agree with the CYCLE
# rows of PREFIX.stats.tsv (substitutions and bases summed over the cycles,
# indel events and bases), and its ins/del lines with the INDEL rows.
# Prints "ok" or what disagrees.
model_check() {
    [ -s "$1errmodel.txt" ] || { echo "no $1errmodel.txt"; return; }
    [ "$(head -n 1 "$1errmodel.txt")" = "#seqSim error model 1" ] || { echo "bad first line"; return; }
    awk -F'\t' '
	FNR==1 { f++ }
	f==1 && $1=="CYCLE" { r=$2; rd[r]=1; if($3+0>mc[r]) mc[r]=$3+0; bc[r]+=$6
	    for(k=9;k<=20;k++) sb[r,k-8]+=$k
	    ce[r,"ins"]+=$22; cb[r,"ins"]+=$23; ce[r,"del"]+=$24; cb[r,"del"]+=$25 }
	f==1 && $1=="INDEL" { st[$2,$3,$4]=$5; nst++ }
	f==2 && /^#/ { next }
	f==2 && $1=="length" { ml[$2]=$3; sn[$2]=1; if(NF!=3) e=e " bad length line;" }
	f==2 && $1=="bases" { for(k=3;k<=6;k++) mb[$2]+=$k; if(NF!=6) e=e " bad bases line;" }
	f==2 && $1=="subst" { for(k=3;k<=14;k++) ms[$2,k-2]=$k; if(NF!=14) e=e " bad subst line;" }
	f==2 && ($1=="ins" || $1=="del") {
	    if(NF%2) e=e " odd " $1 " line;"
	    for(k=3;k<NF;k+=2){ ev[$2,$1]+=$(k+1); lb[$2,$1]+=$k*$(k+1); nm++
		if(k>3 && $k<=$(k-2)) e=e " " $1 " lengths not increasing;"
		if(st[$2,$1,$k]!=$(k+1)) e=e " no INDEL row " $2 " " $1 " " $k ";" } }
	END {
	    for(r in rd){
		if(!sn[r]){ e=e " no " r " lines;"; continue }
		if(ml[r]!=mc[r]) e=e " " r " length " ml[r] " vs " mc[r] " cycles;"
		if(mb[r]!=bc[r]) e=e " " r " bases " mb[r] " vs " bc[r] ";"
		for(k=1;k<=12;k++) if(ms[r,k]!=sb[r,k]) e=e " " r " subst column " k ": " ms[r,k] " vs " sb[r,k] ";"
		split("ins del",T," ")
		for(i=1;i<=2;i++){ t=T[i]
		    if(ev[r,t]+0!=ce[r,t]) e=e " " r " " t " events " ev[r,t]+0 " vs " ce[r,t] ";"
		    if(lb[r,t]+0!=cb[r,t]) e=e " " r " " t " bases " lb[r,t]+0 " vs " cb[r,t] ";" }
	    }
	    for(r in sn) if(!rd[r]) e=e " " r " in the model but not in the CYCLE rows;"
	    if(nm+0!=nst+0) e=e " " nst+0 " INDEL rows, " nm+0 " histogram entries;"
	    print (e=="" ? "ok" : e)
	}' "$1.stats.tsv" "$1errmodel.txt"
}
mline() { awk -F'\t' -v k="$2" -v r="$3" '$1==k && $2==r' "$1errmodel.txt" | cut -f3- | tr '\t' ' '; }

eq "hand-made BAM: model agrees with the statistics" ok "$(model_check "$W/h")"
eq "  ... single-end: R1 lines only" "R1" "$(awk -F'\t' '!/^#/{print $2}' "$W/herrmodel.txt" | sort -u | tr '\n' ' ' | sed 's/ $//')"
eq "  ... the 1 bp insertion" "1 1" "$(mline "$W/h" ins R1)"
eq "  ... the 2 bp deletion" "2 1" "$(mline "$W/h" del R1)"
eq "  ... the two mismatches, types $mf>$xf and $cm>$cx" 2 "$(mline "$W/h" subst R1 | tr ' ' '\n' | awk '{s+=$1} END{print s}')"
eq "  ... profile length" 10 "$(mline "$W/h" length R1)"
eq "  ... reported once on stderr" 1 "$(grep -c "^error model written to $W/herrmodel.txt\$" "$W/h.log")"
eq "  ... mean event lengths on stderr" "  insertion events: 1, mean length 1.00 bp; deletion events: 1, mean length 2.00 bp" \
   "$(grep '^  insertion events:' "$W/h.log")"
eq "  ... INDEL section after the other sections" yes \
   "$(awk -F'\t' '/^#INDEL/{h=NR} $1=="CYCLE"||$1=="QUAL"{l=NR} $1=="INDEL"&&NR<h{bad=1} END{print (h>l && !bad) ? "yes" : "no"}' "$W/h.stats.tsv")"
eq "  ... INDEL header" "#INDEL	read	type	length	events" "$(grep '^#INDEL' "$W/h.stats.tsv")"
eq "paired: model agrees with the statistics, R1 and R2" "ok R1 R2" \
   "$(model_check "$W/p") $(awk -F'\t' '$1=="length"{print $2}' "$W/perrmodel.txt" | tr '\n' ' ' | sed 's/ $//')"
eq "  ... no indel: bare ins/del lines" "ins	R1|del	R1|ins	R2|del	R2" "$(grep -E '^(ins|del)' "$W/perrmodel.txt" | tr '\n' '|' | sed 's/|$//')"
eq "masked site: model agrees with the statistics" ok "$(model_check "$W/m")"
eq "--no-mask: model agrees with the statistics" ok "$(model_check "$W/m2")"
eq "  ... with its 10 differences" 10 "$(mline "$W/m2" subst R1 | tr ' ' '\n' | awk '{s+=$1} END{print s}')"

# Reads of 20 bp with indels of known lengths, on both strands:
# insertions of 1, 2, 3, 3 bp, deletions of 1, 2, 4, 4 bp
insr() { local p=$(($1-1)); echo "${R1:$p:$2}$3${R1:$((p+$2)):$4}"; }       # pos, M before, inserted, M after
delr() { local p=$(($1-1)); echo "${R1:$p:$2}${R1:$((p+$2+$3)):$4}"; }      # pos, M before, deleted, M after
Q20="IIIIIIIIIIIIIIIIIIII"
{ echo "$HDR"
  sam i1  0  chr1 1101 60 8M1I11M  "$(insr 1101 8 A 11)"   "$Q20"
  sam i3  0  chr1 1151 60 8M3I9M   "$(insr 1151 8 TTT 9)"  "$Q20"
  sam i3r 16 chr1 1201 60 5M3I12M  "$(insr 1201 5 GGC 12)" "$Q20"
  sam d1  0  chr1 1251 60 10M1D10M "$(delr 1251 10 1 10)"  "$Q20"
  sam d4r 16 chr1 1301 60 6M4D14M  "$(delr 1301 6 4 14)"   "$Q20"
  sam d4  0  chr1 1351 60 12M4D8M  "$(delr 1351 12 4 8)"   "$Q20"
  sam di  0  chr1 1401 60 5M2D5M2I8M "${R1:1400:5}${R1:1407:5}AC${R1:1412:8}" "$Q20"
} > "$W/indel.sam"
samtools view -b -o "$W/indel.bam" "$W/indel.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --max-mm 0.2 -o "$W/il" "$W/indel.bam" 2> "$W/il.log"
eq "known indel lengths: runs" "0 7" "$? $(grep -o 'reads passing the filters: *[0-9]*' "$W/il.log" | awk '{print $NF}')"
eq "  ... model agrees with the statistics" ok "$(model_check "$W/il")"
eq "  ... insertion lengths" "1 1 2 1 3 2" "$(mline "$W/il" ins R1)"
eq "  ... deletion lengths" "1 1 2 1 4 2" "$(mline "$W/il" del R1)"
eq "  ... INDEL rows" "R1 ins 1 1|R1 ins 2 1|R1 ins 3 2|R1 del 1 1|R1 del 2 1|R1 del 4 2" \
   "$(awk -F'\t' '$1=="INDEL"{print $2, $3, $4, $5}' "$W/il.stats.tsv" | tr '\n' '|' | sed 's/|$//')"
eq "  ... mean event lengths on stderr" "  insertion events: 4, mean length 2.25 bp; deletion events: 4, mean length 2.75 bp" \
   "$(grep '^  insertion events:' "$W/il.log")"
eq "  ... no substitution" "0 0 0 0 0 0 0 0 0 0 0 0" "$(mline "$W/il" subst R1)"
# the same reads as pairs: R1 ins 3, del 4; R2 ins 1, del 2 and 4
{ echo "$HDR"
  sam i1  147 chr1 1101 60 8M1I11M  "$(insr 1101 8 A 11)"   "$Q20"
  sam i3  99  chr1 1151 60 8M3I9M   "$(insr 1151 8 TTT 9)"  "$Q20"
  sam d2  163 chr1 1251 60 10M2D10M "$(delr 1251 10 2 10)"  "$Q20"
  sam d4r 83  chr1 1301 60 6M4D14M  "$(delr 1301 6 4 14)"   "$Q20"
  sam d4  147 chr1 1351 60 12M4D8M  "$(delr 1351 12 4 8)"   "$Q20"
} > "$W/indelp.sam"
samtools view -b -o "$W/indelp.bam" "$W/indelp.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --max-mm 0.2 -o "$W/ip" "$W/indelp.bam" 2> "$W/ip.log"
eq "paired, known indel lengths: model agrees with the statistics" ok "$(model_check "$W/ip")"
eq "  ... R1" "3 1 / 4 1" "$(mline "$W/ip" ins R1) / $(mline "$W/ip" del R1)"
eq "  ... R2" "1 1 / 2 1 4 1" "$(mline "$W/ip" ins R2) / $(mline "$W/ip" del R2)"
eq "  ... one mean-length line per read" 2 "$(grep -c '^  insertion events:' "$W/ip.log")"
# a deletion of 1500 bp is counted as 1000 in the histograms, not in del_bases
{ echo "$HDR"; sam big 0 chr1 101 60 10M1500D10M "${R1:100:10}${R1:1610:10}" "$Q20"; } > "$W/bigdel.sam"
samtools view -b -o "$W/bigdel.bam" "$W/bigdel.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/bd" "$W/bigdel.bam" 2> "$W/bd.log"
eq "a 1500 bp deletion: histogram entry 1000, del_bases 1500" "1000 1 / 1500" \
   "$(mline "$W/bd" del R1) / $(awk -F'\t' '$1=="CYCLE"{s+=$25} END{print s}' "$W/bd.stats.tsv")"
grep -q "longer than 1000 bp were counted as 1000 bp" "$W/bd.log" && pass "  ... with a warning" || fail "  ... with a warning"
grep -q "^#indels longer than 1000 bp counted as 1000 bp" "$W/bderrmodel.txt" && pass "  ... and a comment in the model" || fail "  ... and a comment in the model"

# --no-damage: C>T (and G>A on the reverse strand) left out, with their bases
p=1500; while [ "${R1:$p:1}" != C ]; do p=$((p+1)); done   # a C of the reference
s=${R1:$((p-4)):10}; ct="${s:0:4}T${s:5}"                   # C>T at SEQ index 4
p2=1600; while [ "${R1:$p2:1}" != C ]; do p2=$((p2+1)); done
s=${R1:$((p2-4)):10}; ga="${s:0:4}T${s:5}"                  # reverse read: G>A in sequencing orientation
{ echo "$HDR"
  sam ct 0  chr1 $((p-3))  60 10M "$ct" "$QI"
  sam ga 16 chr1 $((p2-3)) 60 10M "$ga" "$QI"
} > "$W/dmg.sam"
samtools view -b -o "$W/dmg.bam" "$W/dmg.sam" 2>/dev/null
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" -o "$W/dm" "$W/dmg.bam" 2> "$W/dm.log"
eq "damage-like mismatches: model agrees with the statistics" ok "$(model_check "$W/dm")"
eq "  ... C>T 1, G>A 1" "0 0 0 0 0 1 1 0 0 0 0 0" "$(mline "$W/dm" subst R1)"
eq "  ... 20 bases" 20 "$(mline "$W/dm" bases R1 | tr ' ' '\n' | awk '{s+=$1} END{print s}')"
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --no-damage -o "$W/dn" "$W/dmg.bam" 2> "$W/dn.log"
eq "--no-damage: model agrees with the statistics" ok "$(model_check "$W/dn")"
eq "  ... C>T and G>A left out" "0 0 0 0 0 0 0 0 0 0 0 0" "$(mline "$W/dn" subst R1)"
eq "  ... and their 2 bases" 18 "$(mline "$W/dn" bases R1 | tr ' ' '\n' | awk '{s+=$1} END{print s}')"
grep -q "^#--no-damage" "$W/dnerrmodel.txt" && pass "  ... said in a comment" || fail "  ... said in a comment"

# no model when nothing is written
eq "no error model when no profile is written (--len 1100 needed)" no "$([ -e "$W/ml2errmodel.txt" ] && echo yes || echo no)"
# no read passes the filters: the statistics are written, the profile and
# the model are not (the run gets past the point where the model is written)
"$SP" -r "$W/ref.fa" -b "$W/chr1.bed" --mapq 99 -o "$W/mq" "$W/hand.bam" 2> "$W/mq.log"
eq "no read passes the filters (--mapq 99): exit 1, stats only, no profile, no model" "1 yes no no 1 0" \
   "$? $([ -s "$W/mq.stats.tsv" ] && echo yes || echo no) $([ -e "$W/mqR1.txt" ] && echo yes || echo no) $([ -e "$W/mqerrmodel.txt" ] && echo yes || echo no) $(grep -c 'no profile written' "$W/mq.log") $(grep -c 'error model written' "$W/mq.log")"

#########################################################################
group "closed loop with art_illumina"
if [ ! -x "$ART" ]; then
    skip "closed loop" "art_illumina not built"
else
    awk 'BEGIN{ s=777; split("A C G T",b," "); print ">big"; line="";
	for(i=0;i<200000;i++){ s=(s*1103515245+12345)%2147483648; line=line b[int(s/65536)%4+1];
	    if(length(line)==60){ print line; line="" } } if(line!="") print line }' > "$W/big.fa"
    printf 'big\t0\t200000\n' > "$W/big.bed"
    "$ART" -ss HS25 -sam -na -q -i "$W/big.fa" -p -l 100 -f 20 -m 300 -s 30 -rs 7 -o "$W/sa" >/dev/null 2>&1
    samtools sort -o "$W/sa.bam" "$W/sa.sam" 2>/dev/null
    "$SP" -r "$W/big.fa" -b "$W/big.bed" -o "$W/la" "$W/sa.bam" 2> "$W/la.log"
    eq "profiles learned from ART reads" 0 $?
    "$ART" -1 "$W/laR1.txt" -2 "$W/laR2.txt" -sam -na -q -i "$W/big.fa" -p -l 100 -f 20 -m 300 -s 30 -rs 8 -o "$W/sb" >/dev/null 2>&1
    eq "art_illumina accepts the learned profiles" 0 $?
    samtools sort -o "$W/sb.bam" "$W/sb.sam" 2>/dev/null
    "$SP" -r "$W/big.fa" -b "$W/big.bed" -o "$W/lb" "$W/sb.bam" 2> "$W/lb.log"
    # art_illumina's indels are 1 bp long; only two of them side by side
    # make a longer CIGAR operation, which is rare
    for x in la lb; do
	eq "$x: model agrees with the statistics" ok "$(model_check "$W/$x")"
	eq "$x: indels of R1 and R2, nearly all (>= 98%) of 1 bp" "ins R1 ok|del R1 ok|ins R2 ok|del R2 ok" \
	   "$(awk -F'\t' '$1=="ins" || $1=="del" {n=0; n1=($3==1) ? $4 : 0; for(k=4;k<=NF;k+=2) n+=$k
		print $1, $2, (n>100 && n1>=0.98*n) ? "ok" : "lengths " $0}' "$W/${x}errmodel.txt" | tr '\n' '|' | sed 's/|$//')"
    done
    # mean quality and substitution rate of both runs agree within 2%
    for r in R1 R2; do
	read qa ea <<< "$(awk -F'\t' -v r=$r '$1=="CYCLE" && $2==r {q+=$5; b+=$6; m+=$7; n++} END{printf "%.4f %.6f", q/n, m/b}' "$W/la.stats.tsv")"
	read qb eb <<< "$(awk -F'\t' -v r=$r '$1=="CYCLE" && $2==r {q+=$5; b+=$6; m+=$7; n++} END{printf "%.4f %.6f", q/n, m/b}' "$W/lb.stats.tsv")"
	ok=$(awk -v a=$qa -v b=$qb 'BEGIN{d=a-b; if(d<0)d=-d; print (d<0.02*a) ? "yes" : "no"}')
	eq "$r: mean quality $qa vs $qb" yes "$ok"
	ok=$(awk -v a=$ea -v b=$eb 'BEGIN{d=a-b; if(d<0)d=-d; print (d<0.1*a) ? "yes" : "no"}')
	eq "$r: substitution rate $ea vs $eb (within 10%)" yes "$ok"
    done
    rm -f "$W"/s[ab]*.fq "$W"/s[ab].sam
fi

printf '\n%d passed, %d failed, %d skipped\n' "$NPASS" "$NFAIL" "$NSKIP"
[ "$NFAIL" -eq 0 ]
