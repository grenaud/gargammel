#!/bin/bash
#
# Differential test for fragSim: runs a new and a baseline fragSim over a
# matrix of options, inputs and seeds and checks that everything they
# produce is byte-for-byte identical: stdout, stderr (after replacing the
# random mkstemp names of temporary files), the exit code, every output file
# (-o gzipped FASTA, -b BAM, compared with cmp, not after decompressing) and
# the .fai that fragSim leaves next to the temporary copy of a gzipped input.
#
# It builds nothing.
#
# usage: tests/speed/compare_fragSim.sh NEW BASELINE [WORKDIR]
#   NEW, BASELINE  fragSim binaries, or gargammel trees (then src/fragSim)
#   WORKDIR        scratch directory (default: a new directory under $TMPDIR
#                  or /tmp); removed at the end unless KEEP=1
# environment:
#   TESTDATA  directory with chr21.fa (+ .fai) and chr21.fa.gz for the
#             large-genome cases (default: testdata at the top of the repository);
#             skipped if absent
#   SEEDS     seeds to use (default "1 7 42 1234 99999")
#   QUICK=1   fewer and smaller cases
#
# Both binaries are run through a symlink called fragSim found in PATH, so
# that argv[0] (printed on stderr and stored in the BAM header) is the same,
# each in its own directory with the same relative output names.
#
# Exits 0 if all cases are identical, 1 otherwise.

set -u

if [ $# -lt 2 ]; then
    sed -n '2,30p' "$0"
    exit 2
fi

resolve_bin(){
    if [ -d "$1" ]; then
	echo "$(cd "$1" && pwd)/src/fragSim"
    else
	echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
    fi
}

NEW=$(resolve_bin "$1")
BASE=$(resolve_bin "$2")
for b in "$NEW" "$BASE"; do
    [ -x "$b" ] || { echo "not an executable: $b" >&2; exit 2; }
done

SCRIPTDIR=$(cd "$(dirname "$0")" && pwd)
GARGDIR=$(cd "$SCRIPTDIR/../.." && pwd)
TESTDATA=${TESTDATA:-$GARGDIR/testdata}
SEEDS=${SEEDS:-"1 7 42 1234 99999"}
QUICK=${QUICK:-0}

if [ $# -ge 3 ]; then
    W=$3
    mkdir -p "$W"
else
    W=$(mktemp -d "${TMPDIR:-/tmp}/compare_fragSim.XXXXXX")
fi
W=$(cd "$W" && pwd)

cleanup(){
    if [ "${KEEP:-0}" != "1" ]; then
	rm -rf "$W/run" "$W/bin_new" "$W/bin_base" "$W/data"
	rmdir "$W" 2>/dev/null
    fi
}
trap cleanup EXIT

mkdir -p "$W/bin_new" "$W/bin_base" "$W/data" "$W/run"
ln -sf "$NEW"  "$W/bin_new/fragSim"
ln -sf "$BASE" "$W/bin_base/fragSim"

D=$W/data
SIZEDIST=$GARGDIR/src/sizedist.size.gz
SIZEFREQ=$GARGDIR/src/sizefreq.size.gz
DNACOMP=$GARGDIR/src/dnacomp.txt

########################################################################
# test inputs
########################################################################

# gen_fasta OUT SEED CRLF "name:len:width:mode ..."
#   mode: a plain ACGT, l lowercase runs, n N runs, m both, U uppercase
#   with some IUPAC codes
gen_fasta(){
    LC_ALL=C awk -v x="$2" -v crlf="$3" -v specs="$4" 'BEGIN{
	eol = (crlf=="1") ? "\r\n" : "\n";
	n = split(specs, S, " ");
	for(k=1;k<=n;k++){
	    split(S[k], F, ":");
	    name=F[1]; len=F[2]+0; w=F[3]+0; mode=F[4];
	    if(k%3==0) printf(">%s some description\t%d%s", name, k, eol);
	    else       printf(">%s%s", name, eol);
	    line=""; lower=0; nrun=0;
	    for(i=0;i<len;i++){
		x=(16807*x)%2147483647;
		r=int(x/16)%1000;
		if((mode=="l"||mode=="m") && r<8) lower=!lower;
		if((mode=="n"||mode=="m") && r>=990) nrun=int(x/7)%40+1;
		x=(16807*x)%2147483647;
		b=substr("ACGT", int(x/1024)%4+1, 1);
		if(mode=="U" && int(x/3)%50==0) b=substr("RYSWKMBDHV", int(x/5)%10+1, 1);
		if(nrun>0){ b="N"; nrun--; }
		if(lower) b=tolower(b);
		line=line b;
		if(length(line)==w){ printf("%s%s", line, eol); line=""; }
	    }
	    if(length(line)>0) printf("%s%s", line, eol);
	}
    }' > "$1"
}

# make_fai FASTA: the samtools faidx index (uniform line lengths assumed)
make_fai(){
    LC_ALL=C awk 'function out(){ if(inrec) printf("%s\t%d\t%d\t%d\t%d\n", name, len, off, blen, llen); }
    {
	raw=$0; l=length(raw); s=raw; sub(/\r$/, "", s);
	if(substr(s,1,1)==">"){
	    out();
	    name=substr(s,2); sub(/[ \t].*/, "", name);
	    inrec=1; len=0; blen=0; llen=0; off=pos+l+1;
	}else if(inrec && length(s)>0){
	    if(blen==0){ blen=length(s); llen=l+1; }
	    len+=length(s);
	}
	pos+=l+1;
    }
    END{ out(); }' "$1" > "$1.fai"
}

# a multi-contig genome: contigs shorter than the fragments, exactly one
# line, partial last lines, several line widths, lowercase and N runs, a
# 16569 bp chrM for --circ
MULTISPEC="ctg01:5:60:a ctg02:20:60:a ctg03:49:60:m ctg04:50:50:a ctg05:74:70:l ctg06:75:75:a ctg07:76:60:n
ctg08:120:60:m ctg09:999:80:m ctg10:1000:60:l ctg11:1001:61:n ctg12:5000:60:m ctg13:20000:70:m
ctg14:60000:60:m ctg15:3000:60:U chrM:16569:70:m Zlast:7000:60:m aFirst:2500:80:l"
MULTISPEC=$(echo $MULTISPEC)
gen_fasta "$D/multi.fa" 12345 0 "$MULTISPEC"
make_fai "$D/multi.fa"
gzip -c "$D/multi.fa" > "$D/multi.fa.gz"

# the same with CRLF line ends, plain (with a matching .fai) and gzipped
gen_fasta "$D/crlf.fa" 777 1 "$MULTISPEC"
make_fai "$D/crlf.fa"
gzip -c "$D/crlf.fa" > "$D/crlf.fa.gz"

# many contigs (binary search over the chromosomes)
MANYSPEC=$(LC_ALL=C awk 'BEGIN{ x=99; for(i=1;i<=1500;i++){ x=(16807*x)%2147483647; printf("c%04d:%d:60:m ", (i*7919)%10007, 40+int(x/7)%3000); } }')
gen_fasta "$D/many.fa" 4242 0 "$MANYSPEC"
make_fai "$D/many.fa"
gzip -c "$D/many.fa" > "$D/many.fa.gz"

# N-rich genome
gen_fasta "$D/nrich.fa" 31 0 "nA:30000:60:n nB:20000:60:n"
# two lines in three entirely N, on top of the N runs
LC_ALL=C awk '/^>/{print;next}{ if(int(NR/5)%3!=0) gsub(/./, "N"); print }' "$D/nrich.fa" > "$D/nrich2.fa"
mv "$D/nrich2.fa" "$D/nrich.fa"
make_fai "$D/nrich.fa"

# a single short contig at the end of a file whose size is a multiple of
# the page size and without a final newline: fragments that run off its
# end read past the end of the file (as the original did)
{
    gen_fasta "$D/eof_a.fa" 5 0 "aa:2000:60:a"
    cat "$D/eof_a.fa"
    printf '>zz\n'
    size=$(( $(wc -c < "$D/eof_a.fa") + 4 ))
    LC_ALL=C awk -v r=$(( 8192 - size )) -v x=3 'BEGIN{
	while(r>0){
	    n = (r>=61) ? 60 : r; s="";
	    for(i=0;i<n;i++){ x=(16807*x)%2147483647; s=s substr("ACGT", int(x/1024)%4+1, 1); }
	    if(r>=61){ printf("%s\n", s); r-=61 } else { printf("%s", s); r=0 }
	}
    }'
} > "$D/eof.fa"
rm -f "$D/eof_a.fa"
make_fai "$D/eof.fa"

# a zero-length contig first in name order (division by its zero line
# length in the original when a coordinate falls on it)
printf '>a_empty\n>b\n' > "$D/zl.fa"
LC_ALL=C awk 'BEGIN{ x=11; s=""; for(i=0;i<50;i++){ x=(16807*x)%2147483647; s=s substr("ACGT", int(x/1024)%4+1, 1);} print s }' >> "$D/zl.fa"
make_fai "$D/zl.fa"

# a first contig shorter than --dist (unsigned wrap-around of its end bound)
gen_fasta "$D/wrap.fa" 77 0 "a1:1:60:a b2:3000:60:a c3:2000:60:a"
make_fai "$D/wrap.fa"

# a small genome, so that -uniq finds the same names again
gen_fasta "$D/small.fa" 8 0 "s1:80:60:a s2:95:70:l"
make_fai "$D/small.fa"

# a FASTA without its .fai
cp "$D/multi.fa" "$D/nofai.fa"

# empty genome
: > "$D/empty.fa"
: > "$D/empty.fa.fai"
: > "$D/empty.fa.gz.raw"; gzip -c "$D/empty.fa.gz.raw" > "$D/empty.fa.gz"

# fastq input for --fq
LC_ALL=C awk 'BEGIN{ x=5; for(i=1;i<=400;i++){ x=(16807*x)%2147483647; l=60+int(x/9)%90; s=""; q="";
    for(j=0;j<l;j++){ x=(16807*x)%2147483647; s=s substr("ACGTN", int(x/1024)%5+1, 1); q=q sprintf("%c", 35+int(x/77)%40); }
    printf("@read%d extra\n%s\n+\n%s\n", i, s, q); } }' | gzip -c > "$D/reads.fq.gz"

# size files
printf '30\n40\n50\n30\n40\n50\n120\n' > "$D/sizes.size"
printf '25\t0.5\n45\t0.25\n90 0.25\n' > "$D/sizes.freq"
printf '35\t10\n36\t0\n70\t30\n\n200\t5\n' > "$D/sizes.count"
: > "$D/empty.size"

########################################################################
# running and comparing
########################################################################

NCASES=0
NFAIL=0
FAILED=""

norm_err(){
    sed -E 's#tmpfile[A-Za-z0-9]{6}#tmpfileXXXXXX#g' "$1"
}

# run_case LABEL ARGS...  (LABEL starting with "merged" sends stderr into stdout)
run_case(){
    local label=$1; shift
    local v
    for v in base new; do
	local dir=$W/run/$v
	rm -rf "$dir"; mkdir -p "$dir/tmp"
	# (the outer redirection only hides the shell's report of a crash)
	if [ "${label#merged}" != "$label" ]; then
	    { ( ulimit -c 0; cd "$dir" && PATH="$W/bin_$v:$PATH" exec nice -n 19 timeout 300 fragSim "$@" > stdout 2>&1 < /dev/null ); echo $? > "$dir/rc"; } 2>/dev/null
	else
	    { ( ulimit -c 0; cd "$dir" && PATH="$W/bin_$v:$PATH" exec nice -n 19 timeout 300 fragSim "$@" > stdout 2> stderr < /dev/null ); echo $? > "$dir/rc"; } 2>/dev/null
	fi
	[ -f "$dir/stderr" ] && norm_err "$dir/stderr" > "$dir/stderr.norm" && rm -f "$dir/stderr"
	# the .fai left in the temp dir has a random name
	local fai
	for fai in "$dir"/tmp/tmpfile*.fai; do
	    [ -e "$fai" ] && mv "$fai" "$dir/tmp/left.fai"
	done
	# so has the temp copy, if a crash left it there
	for fai in "$dir"/tmp/tmpfile*; do
	    [ -e "$fai" ] && mv "$fai" "$dir/tmp/left.copy"
	done
    done
    NCASES=$((NCASES+1))
    local bad=""
    local fb=$( cd "$W/run/base" && find . -type f | sort )
    local fn=$( cd "$W/run/new"  && find . -type f | sort )
    if [ "$(cat "$W/run/base/rc")" = 124 ] || [ "$(cat "$W/run/new/rc")" = 124 ]; then
	bad="timeout"
    elif [ "$fb" != "$fn" ]; then
	bad="different sets of files: [$(echo $fb)] vs [$(echo $fn)]"
    else
	local f
	for f in $fb; do
	    if ! cmp -s "$W/run/base/$f" "$W/run/new/$f"; then
		bad="$bad $f"
	    fi
	done
    fi
    if [ -n "$bad" ]; then
	NFAIL=$((NFAIL+1))
	FAILED="$FAILED
  $label: fragSim $*: differs:$bad"
	echo "FAIL $label: fragSim $* :$bad (rc $(cat "$W/run/base/rc") vs $(cat "$W/run/new/rc"))"
    elif [ "${VERBOSE:-0}" = "1" ]; then
	echo "ok   $label: fragSim $* (rc $(cat "$W/run/base/rc"))"
    fi
}

# for every seed
run_seeds(){
    local label=$1; shift
    local s
    for s in $SEEDS; do
	run_case "$label" --seed "$s" "$@"
    done
}

if [ "$QUICK" = "1" ]; then N=500; NBIG=5000; else N=3000; NBIG=200000; fi

echo "comparing $NEW"
echo "     with $BASE"

M=$D/multi.fa

# every size option
run_seeds len-l          -n $N -l 40 "$M"
run_seeds len-l-long     -n $N -l 100 "$M"
run_seeds len-l-short    -n $N -l 1 "$M"
run_seeds len-s          -n $N -s "$SIZEDIST" "$M"
run_seeds len-s-plain    -n $N -s "$D/sizes.size" "$M"
run_seeds len-f          -n $N -f "$SIZEFREQ" "$M"
run_seeds len-f-plain    -n $N -f "$D/sizes.freq" "$M"
run_seeds len-f-counts   -n $N -f "$D/sizes.count" "$M"
run_seeds len-loc        -n $N --loc 4.1 --scale 0.3 "$M"
run_seeds len-loc-wide   -n $N --loc 4.5 --scale 1.2 "$M"
run_seeds len-default    -n $N "$M"
# -m / -M
run_seeds minmax-loc     -n $N -m 30 -M 80 --loc 4 --scale 0.5 "$M"
run_seeds minmax-s       -n $N -m 35 -M 60 -s "$SIZEDIST" "$M"
run_seeds minmax-f       -n $N -m 50 -f "$SIZEFREQ" "$M"
# --comp/--dist
run_seeds comp-d1        -n $N -l 60 --comp "$DNACOMP" --dist 1 "$M"
run_seeds comp-d3-f      -n $N -f "$SIZEFREQ" --comp "$DNACOMP" --dist 3 "$M"
run_seeds comp-nodist    -n $N --loc 4 --scale 0.4 --comp "$DNACOMP" "$M"
run_seeds comp-norev     -n $N -l 50 --comp "$DNACOMP" --dist 2 --norev "$M"
run_seeds comp-case      -n $N -l 50 --comp "$DNACOMP" --dist 2 --case "$M"
run_seeds comp-circ      -n $N -l 80 --comp "$DNACOMP" --dist 2 --circ chrM "$M"
# -gc (the 1,000,000 draws of the GC precomputation make these slower)
run_seeds gc             -n 300 -l 50 -gc 0.5 "$M"
run_seeds gc-comp        -n 300 -l 50 -gc 1 --comp "$DNACOMP" --dist 1 "$M"
run_seeds gc-norev-case  -n 300 -s "$SIZEDIST" -gc 2 --norev --case "$M"
# strands, case, circular
run_seeds norev          -n $N -l 40 --norev "$M"
run_seeds case           -n $N -l 40 --case "$M"
run_seeds case-f         -n $N -f "$SIZEFREQ" --case "$M"
run_seeds circ           -n $N -l 150 --circ chrM "$M"
run_seeds circ-loc       -n $N --loc 4.5 --scale 0.8 -M 3000 --circ chrM --case "$M"
run_seeds circ-missing   -n $N -l 50 --circ nosuchchr "$M"
# names
run_seeds uniq           -n $N -l 30 -uniq "$D/small.fa"
run_seeds uniq-tag       -n $N -l 20 -uniq -tag e1_0 "$M"
run_seeds tag            -n $N -l 40 -tag xyz "$M"
# output modes
run_seeds out-o          -n $N -f "$SIZEFREQ" -o out.fa.gz "$M"
run_seeds out-o-uniq     -n $N -l 25 -uniq -tag t -o out.fa.gz "$D/small.fa"
run_seeds out-o-comp     -n $N -l 60 --comp "$DNACOMP" --dist 1 -o out.fa.gz "$M"
run_seeds out-b          -n $N -s "$SIZEDIST" -b out.bam "$M"
run_seeds out-b-u        -n $N -l 50 -tag q -b out.bam -u "$M"
run_seeds out-b-comp     -n $N -l 60 --comp "$DNACOMP" --dist 2 -uniq -b out.bam "$M"
# fastq mode
run_seeds fq             --fq -l 50 "$D/reads.fq.gz"
run_seeds fq-trim        --fq -f "$D/sizes.freq" --trim5p 5 "$D/reads.fq.gz"
run_seeds fq-tooshort    --fq -l 100 --trim5p 10 "$D/reads.fq.gz"
# inputs
run_seeds gz             -n $N -l 70 -tmp tmp "$D/multi.fa.gz"
run_seeds gz-comp-o      -n $N -f "$SIZEFREQ" --comp "$DNACOMP" --dist 1 -tmp tmp -o out.fa.gz "$D/multi.fa.gz"
run_seeds crlf           -n $N -l 70 "$D/crlf.fa"
run_seeds crlf-gz        -n $N -l 70 -tmp tmp "$D/crlf.fa.gz"
run_seeds many           -n $N -s "$SIZEDIST" "$D/many.fa"
run_seeds many-comp      -n $N -l 60 --comp "$DNACOMP" --dist 2 "$D/many.fa"
run_seeds many-gz-circ   -n $N -l 60 -tmp tmp --circ c7919 "$D/many.fa.gz"
run_seeds nrich          -n $N -l 30 "$D/nrich.fa"
run_seeds nrich-loc      -n $N --loc 3.5 --scale 0.3 --case "$D/nrich.fa"
run_seeds eof-end        -n $N -l 50 "$D/eof.fa"
run_seeds eof-end-o      -n $N -l 50 -o out.fa.gz "$D/eof.fa"
run_seeds zero-length    -n $N -l 10 "$D/zl.fa"
run_seeds zero-length-o  -n $N -l 10 -o out.fa.gz "$D/zl.fa"
run_seeds wrap-dist      -n 200 -l 40 --comp "$DNACOMP" --dist 3 "$D/wrap.fa"
run_seeds wrap-gc        -n 100 -l 40 -gc 1 --comp "$DNACOMP" --dist 3 "$D/wrap.fa"
run_seeds empty-n0       -n 0 -l 40 "$D/empty.fa"
run_seeds empty          -n 5 -l 40 "$D/empty.fa"
run_seeds empty-gz       -n 5 -l 40 -tmp tmp "$D/empty.fa.gz"
run_seeds n0             -n 0 -l 40 "$M"
run_seeds negative-dist  -n 50 -l 40 --comp "$DNACOMP" --dist -1 "$M"
# progress messages interleaved with the output
run_seeds merged-progress -n 230000 -l 20 "$M"
run_seeds merged-zero-length -n $N -l 10 "$D/zl.fa"
run_seeds merged-eof     -n $N -l 50 "$D/eof.fa"

# errors (the seed does not matter, run once each)
run_case  err-usage
run_case  err-help       -h
run_case  err-option     -n 10 --nosuch 3 "$M"
run_case  err-missing    -n 10 -l 30 "$D/nosuch.fa"
run_case  err-missing-gz -n 10 -l 30 -tmp tmp "$D/nosuch.fa.gz"
run_case  err-nofai      -n 10 -l 30 "$D/nofai.fa"
run_case  err-o-b        -n 10 -l 30 -o a.fa.gz -b a.bam "$M"
run_case  err-loc        -n 10 --loc 3 "$M"
run_case  err-scale      -n 10 --scale 3 "$M"
run_case  err-loc-l      -n 10 --loc 3 --scale 1 -l 30 "$M"
run_case  err-s-f        -n 10 -s "$SIZEDIST" -f "$SIZEFREQ" "$M"
run_case  err-l-M        -n 10 -l 300 -M 200 "$M"
run_case  err-trim       -n 10 -l 30 --trim5p 3 "$M"
run_case  err-comp       -n 10 -l 30 --comp "$D/nosuch.txt" "$M"
run_case  err-size       -n 10 -s "$D/nosuch.size" "$M"
run_case  err-freq       -n 10 -f "$D/nosuch.size" "$M"
run_case  err-freq-empty -n 10 -f "$D/empty.size" "$M"
run_case  err-size-empty --seed 3 -n 10 -s "$D/empty.size" "$M"
run_case  err-fq-b       --fq -l 30 -b a.bam "$D/reads.fq.gz"
run_case  err-fq-gc      --fq -l 30 -gc 1 "$D/reads.fq.gz"
run_case  err-tmp        -n 10 -l 30 -tmp "$D/nosuchdir" "$D/multi.fa.gz"
run_case  err-o-dir      -n 10 -l 30 -o "$D/nosuchdir/x.fa.gz" "$M"
run_case  err-b-dir      -n 10 -l 30 -b "$D/nosuchdir/x.bam" "$M"

# a real chromosome (soft-masked, N runs), if available
if [ -r "$TESTDATA/chr21.fa" ] && [ -r "$TESTDATA/chr21.fa.fai" ]; then
    C=$TESTDATA/chr21.fa
    run_seeds chr21-l     -n $NBIG -l 75 "$C"
    run_seeds chr21-f-uniq -n $NBIG -f "$SIZEFREQ" -m 30 -M 120 -uniq -tag e1_1 "$C"
    run_seeds chr21-comp  -n $((NBIG/4)) -s "$SIZEDIST" --comp "$DNACOMP" --dist 1 --case "$C"
    run_seeds chr21-o     -n $((NBIG/4)) --loc 4.0 --scale 0.35 -o out.fa.gz "$C"
    run_seeds chr21-b     -n $((NBIG/10)) -l 60 -b out.bam "$C"
    run_seeds chr21-gc    -n 2000 -l 60 -gc 1 "$C"
    if [ -r "$TESTDATA/chr21.fa.gz" ]; then
	run_case chr21-gz --seed 5 -n $((NBIG/4)) -l 75 -tmp tmp "$TESTDATA/chr21.fa.gz"
    fi
else
    echo "note: $TESTDATA/chr21.fa not found, skipping the chr21 cases"
fi

echo "$NCASES cases, $NFAIL with differences"
if [ "$NFAIL" -ne 0 ]; then
    echo "failed:$FAILED"
    exit 1
fi
exit 0
