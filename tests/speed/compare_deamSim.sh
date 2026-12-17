#!/bin/bash
#
# compare_deamSim.sh: differential test of two deamSim binaries.
#
# Runs a new deamSim and a reference (baseline) deamSim over a matrix of
# damage models, options, inputs, output modes and seeds, and checks that
# stdout, stderr, the exit code and every output file (.fa.gz, .bam) are
# byte for byte identical (cmp). Builds nothing.
#
# usage: compare_deamSim.sh [new deamSim] [baseline deamSim] [work dir]
#
#   new deamSim        default: src/deamSim of this tree
#   baseline deamSim   default: $BASELINE_BIN/deamSim
#   work dir           default: a new temporary directory, removed at the
#                      end unless KEEP=1 or a difference was found
#
# environment:
#   FRAGSIM   fragSim used to make the input fragments (default: the one next
#             to the baseline deamSim)
#   REF       reference the fragments come from; it should have soft-masked
#             (lowercase) bases and N runs (default: hg38 chr21 of the test
#             data, or a random reference made here if it is missing)
#   NFRAG     number of fragments of the main inputs (default 20000)
#   SEEDS     seeds used for every configuration (default "1 2 3 17 4242")
#
# Run it under "nice -n 19": it starts one process at a time.
#
# Both binaries are copied to directories whose paths have the same length
# and are run from there as ./deamSim, with the same relative arguments.
# This matters: with -mat and -mapdamage (no -matfile), deamSim reads past
# the end of its substitution matrices for reads longer than them, so the
# output depends on the heap, which depends for instance on the length of
# the path of the binary. Identical heaps give identical outputs.

set -u

HERE=$(cd "$(dirname "$0")" && pwd)
REPO=$(cd "$HERE/../.." && pwd)
GARG=/net/kvasir/pool/projects1/MAAG/PrimateProteins/gargammel
BASELINE_BIN=${BASELINE_BIN:-$GARG/baseline_bin}

NEW=$(readlink -f "${1:-$REPO/src/deamSim}")
BASE=$(readlink -f "${2:-$BASELINE_BIN/deamSim}")
FRAGSIM=${FRAGSIM:-$(dirname "$BASE")/fragSim}
NFRAG=${NFRAG:-20000}
SEEDS=${SEEDS:-"1 2 3 17 4242"}

for f in "$NEW" "$BASE" "$FRAGSIM"; do
    [ -x "$f" ] || { echo "not an executable: $f" >&2; exit 2; }
done

if [ $# -ge 3 ]; then
    WORK=$3
    mkdir -p "$WORK" || exit 2
    CLEAN=0
else
    WORK=$(mktemp -d "${TMPDIR:-/tmp}/cmp_deamSim.XXXXXX") || exit 2
    CLEAN=1
fi
WORK=$(cd "$WORK" && pwd)
[ "${KEEP:-0}" = 1 ] && CLEAN=0

ulimit -c 0   # some cases crash on purpose, no core files

echo "new:      $NEW"
echo "baseline: $BASE"
echo "work dir: $WORK"

# b/ and n/ have paths of the same length
rm -rf "$WORK/b" "$WORK/n" "$WORK/in" "$WORK/diff"
mkdir -p "$WORK/b" "$WORK/n" "$WORK/in" "$WORK/diff"
cp "$BASE" "$WORK/b/deamSim"
cp "$NEW"  "$WORK/n/deamSim"
# -mat reads matrices/ next to the binary
cp -r "$REPO/src/matrices" "$WORK/b/matrices"
cp -r "$REPO/src/matrices" "$WORK/n/matrices"

IN="$WORK/in"

#####################################################################
# inputs
#####################################################################

if [ -z "${REF:-}" ]; then
    if [ -s "$GARG/testdata/chr21.fa" ]; then
	REF="$GARG/testdata/chr21.fa"
    else
	# a random reference with soft-masked stretches and N runs
	REF="$IN/ref.fa"
	awk 'BEGIN{ srand(7); print ">ref"; s="";
	    for(i=0;i<400000;i++){
		r=rand(); c=substr("ACGT",int(rand()*4)+1,1);
		if(int(i/5000)%7==3) c=tolower(c);
		if(int(i/3000)%41==5) c="N";
		s=s c; if(length(s)==60){ print s; s="" }
	    } if(s!="") print s }' > "$REF"
    fi
fi
echo "reference: $REF"

"$FRAGSIM" -n "$NFRAG" -f "$REPO/src/sizefreq.size.gz" --seed 11 "$REF" > "$IN/frag.fa" 2>/dev/null \
    || { echo "fragSim failed" >&2; exit 2; }
gzip -c "$IN/frag.fa" > "$IN/frag.fa.gz"
# lowercase (soft-masked) bases kept, for the methylation model
"$FRAGSIM" -n "$NFRAG" -f "$REPO/src/sizefreq.size.gz" --case --seed 12 "$REF" > "$IN/fragcase.fa" 2>/dev/null
# fixed short lengths, shorter than every matrix
"$FRAGSIM" -n 3000 -l 20 --seed 13 "$REF" > "$IN/frag20.fa" 2>/dev/null
# BAM input
"$FRAGSIM" -n 3000 -f "$REPO/src/sizefreq.size.gz" --seed 14 -b "$IN/frag.bam" "$REF" > /dev/null 2>&1
# a small one for -v
head -n 600 "$IN/fragcase.fa" > "$IN/small.fa"

grep -c '>' "$IN/frag.fa" > /dev/null || { echo "no fragments made" >&2; exit 2; }

# hand-made edge cases: empty records, lengths 1 to 3, N, lowercase, IUPAC,
# multi-line records, empty lines, CR, non-ASCII bytes, no final newline
printf '>empty\n>len1\nC\n>len2\nCG\n>len3\nGCG\n>Ns\nNNNNNNNNNNCCCCGGGGNNNNNCGCGCGCGNNN\n>lower\nacgtcgcgcgatcgatcgacgtnnnacgtCGCGcgcgccggccgg\n>iupac\nACGTRYSWKMNacgtrysykmCCGGCCGG\n>multiline\nCCCCCCCCCCGGGG\nGGGGGGGGGGCCCC\n\nCCCCCCCCCCGGGG\n>crlf\r\nCCGGCCGGCCGGTTAA\r\n>nonascii\nCC\351GGCC\377GG\n>blank-then-record\n\n\n>long\n' > "$IN/edge.fa"
awk 'BEGIN{ srand(3); s=""; for(i=0;i<1500;i++) s=s substr("ACGTCGacgtN",int(rand()*11)+1,1); print s }' >> "$IN/edge.fa"
printf '>nonewline\nCCCCGGGGCCCCGGGG' >> "$IN/edge.fa"
gzip -c "$IN/edge.fa" > "$IN/edge.fa.gz"

printf '\n>afterblank\nCCGGCCGG\n' > "$IN/blankfirst.fa"
printf 'ACGT\n>x\nACGT\n' > "$IN/bad.fa"
printf '>onlyheader\n' > "$IN/onlyheader.fa"
: > "$IN/empty.fa"
gzip -c "$IN/empty.fa" > "$IN/empty.fa.gz"
# a damaged and a truncated gzip file
sz=$(stat -c %s "$IN/frag.fa.gz")
head -c $(( sz / 2 )) "$IN/frag.fa.gz" > "$IN/trunc.fa.gz"
cp "$IN/frag.fa.gz" "$IN/corrupt.fa.gz"
printf 'XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX' | dd of="$IN/corrupt.fa.gz" bs=1 seek=$(( sz / 3 )) conv=notrunc 2>/dev/null
mkdir -p "$IN/adir"

# matrices
mkdir -p "$IN/mat"
cp "$REPO"/src/matrices/*.dat "$IN/mat/"
# only the header: an empty 5' matrix (deamSim then crashes, identically)
head -n 1 "$REPO/src/matrices/single-5.dat" > "$IN/mat/empty5-5.dat"
cp "$REPO/src/matrices/single-3.dat" "$IN/mat/empty5-3.dat"
# a short matrix, fewer rows than most reads
head -n 6 "$REPO/src/matrices/double-5.dat" > "$IN/mat/short-5.dat"
head -n 1 "$REPO/src/matrices/double-3.dat" > "$IN/mat/short-3.dat"
tail -n 5 "$REPO/src/matrices/double-3.dat" >> "$IN/mat/short-3.dat"
# rates whose sum exceeds 1: an error
awk 'NR==3{ $2="0.9 [0..1]"; $3="0.9 [0..1]" } { print }' OFS='\t' "$REPO/src/matrices/single-5.dat" > "$IN/mat/toohigh-5.dat"
cp "$REPO/src/matrices/single-3.dat" "$IN/mat/toohigh-3.dat"
cp "$REPO"/examples_damage_inserts/*.prof "$IN/mat/"
MD1="$REPO/examplesMapDamage/results_LaBrana/misincorporation.txt"
MD2="$REPO/examplesMapDamage/results_Ust_Ishim/misincorporation.txt"
cp "$MD1" "$IN/mat/md1.txt"
cp "$MD2" "$IN/mat/md2.txt"
gzip -c "$MD1" > "$IN/mat/md1.txt.gz"
head -n 3 "$MD1" > "$IN/mat/mdbad.txt"

#####################################################################
# running and comparing
#####################################################################

NCASES=0
NFAIL=0
NNONDET=0
RETRIES=${RETRIES:-10}

# run_in [b|n] [stdin] [args...]: one run in b/ or n/, leaves rc, stdout,
# stderr and out.* there
run_in() {
    local d=$1 stdin=$2
    shift 2
    (
	cd "$WORK/$d" || exit 99
	rm -f out.* stdout stderr rc
	case "$stdin" in
	    none)   ./deamSim "$@" < /dev/null > stdout 2> stderr ;;
	    file:*) ./deamSim "$@" < "${stdin#file:}" > stdout 2> stderr ;;
	    pipe:*) cat "${stdin#pipe:}" | ./deamSim "$@" > stdout 2> stderr ;;
	esac
	echo $? > rc
    )
}

# one checksum for everything a run left in b/ or n/
fingerprint() {
    (
	cd "$WORK/$1" || exit 99
	{
	    cat rc
	    md5sum stdout stderr
	    for f in $(ls out.* 2>/dev/null | sort); do
		echo "$f"
		md5sum < "$f"
	    done
	} | md5sum | cut -d' ' -f1
    )
}

# run_case [name] [stdin: none | file:PATH | pipe:PATH] [args...]
# PATHs and args are relative to the run directory (b/ or n/)
#
# When the outputs differ, both binaries are run RETRIES more times. With
# -mat or -mapdamage the baseline reads past the end of its matrices into
# the heap, including I/O buffers, and is then not reproducible from one run
# to the next (even with ASLR off). Such a case passes only if the baseline
# gave at least two different results and the new binary gave one of them.
# A difference against a reproducible baseline is always a failure.
run_case() {
    local name=$1 stdin=$2
    shift 2
    local d
    NCASES=$((NCASES+1))
    run_in b "$stdin" "$@"
    run_in n "$stdin" "$@"
    local bad=""
    cmp -s "$WORK/b/rc"     "$WORK/n/rc"     || bad="$bad exit-code($(cat "$WORK/b/rc") vs $(cat "$WORK/n/rc"))"
    cmp -s "$WORK/b/stdout" "$WORK/n/stdout" || bad="$bad stdout"
    cmp -s "$WORK/b/stderr" "$WORK/n/stderr" || bad="$bad stderr"
    local fb fn f
    fb=$(cd "$WORK/b" && ls out.* 2>/dev/null | sort | tr '\n' ' ')
    fn=$(cd "$WORK/n" && ls out.* 2>/dev/null | sort | tr '\n' ' ')
    if [ "$fb" != "$fn" ]; then
	bad="$bad output-files([$fb] vs [$fn])"
    else
	for f in $fb; do
	    cmp -s "$WORK/b/$f" "$WORK/n/$f" || bad="$bad $f"
	done
    fi
    [ -z "$bad" ] && return 0

    # keep the first differing outputs
    local keep="$WORK/diff/$NCASES"
    mkdir -p "$keep/b" "$keep/n"
    for d in b n; do
	cp "$WORK/$d"/stdout "$WORK/$d"/stderr "$WORK/$d"/rc "$keep/$d/" 2>/dev/null
	cp "$WORK/$d"/out.* "$keep/$d/" 2>/dev/null
    done
    echo "deamSim $* stdin=$stdin" > "$keep/cmd"

    local fpb fpn k
    fpb=$(cd "$keep" && WORK=$keep fingerprint b)
    fpn=$(cd "$keep" && WORK=$keep fingerprint n)
    local setb=" $fpb " setn=" $fpn "
    for k in $(seq "$RETRIES"); do
	run_in b "$stdin" "$@"; f=$(fingerprint b)
	case "$setb" in *" $f "*) ;; *) setb="$setb$f " ;; esac
	run_in n "$stdin" "$@"; f=$(fingerprint n)
	case "$setn" in *" $f "*) ;; *) setn="$setn$f " ;; esac
    done
    local nb common=""
    nb=$(echo $setb | wc -w)
    for f in $setn; do
	case "$setb" in *" $f "*) common="$common $f" ;; esac
    done
    if [ "$nb" -gt 1 ] && [ -n "$common" ]; then
	NNONDET=$((NNONDET+1))
	echo "nondeterministic baseline [$name] deamSim $*: $nb different baseline results in $((RETRIES+1)) runs, the new binary gave one of them"
	rm -rf "$keep"
	return 0
    fi
    NFAIL=$((NFAIL+1))
    echo "DIFF [$name] deamSim $*  stdin=$stdin :$bad (distinct results in $((RETRIES+1)) runs: baseline $nb, new $(echo $setn | wc -w), in common: $(echo $common | wc -w))"
}

M=../in/mat

# damage models: one per line, the arguments of deamSim
MODELS=(
    "-damage 0.03,0.4,0.01,0.7"
    "-damage 0.024,0.36,0.0097,0.68"
    "-damage 0.5,0.9,0.1,0.9"
    "-damage 0,0,0,0"
    "-damage 1,1,1,1"
    "-damage 0.2,0.05,0.5,0.3"
    "-damagelegacy 0.03,0.4,0.01,0.7"
    "-damagelegacy 0.5,0.9,0.1,0.9"
    "-damagess 0.01,0.5,0.7,0.6,0.7"
    "-mat single"
    "-mat double"
    "-matfile $M/single-"
    "-matfile $M/double-"
    "-matfile $M/double- -last"
    "-matfile $M/short-"
    "-matfile $M/short- -last"
    "-profile $M/ATP2."
    "-profile $M/I1072. -last"
    "-mapdamage $M/md1.txt single"
    "-mapdamage $M/md1.txt double"
    "-mapdamage $M/md2.txt single"
    "-mapdamage $M/md2.txt double"
    "-mapdamage $M/md1.txt.gz double"
    "-matfilenonmeth $M/single- -matfilemeth $M/double-"
    "-matfilenonmeth $M/double- -matfilemeth $M/single- -last"
    "-matfilenonmeth $M/short- -matfilemeth $M/double-"
    "-mapdamage $M/md2.txt single -matfile $M/double-"
    "-damage 0.03,0.4,0.01,0.7 -matfilenonmeth $M/single- -matfilemeth $M/double-"
    "-mat single -mapdamage $M/md1.txt double"
)

echo "== damage models x seeds x inputs and output modes"
for model in "${MODELS[@]}"; do
    read -r -a A <<< "$model"
    for s in $SEEDS; do
	run_case "fasta"        none "${A[@]}" --seed "$s" ../in/frag.fa
	run_case "fasta.gz"     none "${A[@]}" --seed "$s" -name ../in/frag.fa.gz
	run_case "lowercase"    none "${A[@]}" --seed "$s" -name ../in/fragcase.fa
	run_case "short reads"  none "${A[@]}" --seed "$s" ../in/frag20.fa
	run_case "edge"         none "${A[@]}" --seed "$s" -name ../in/edge.fa
	run_case "-o"           none "${A[@]}" --seed "$s" -o out.fa.gz ../in/fragcase.fa
	run_case "-o -name"     none "${A[@]}" --seed "$s" -name -o out.fa.gz ../in/edge.fa.gz
	run_case "stdin"        file:../in/frag.fa.gz "${A[@]}" --seed "$s" /dev/stdin
	run_case "-b"           none "${A[@]}" --seed "$s" -b out.bam ../in/frag.bam
	run_case "-b -u -name"  none "${A[@]}" --seed "$s" -name -u -b out.bam ../in/frag.bam
	run_case "-v"           none "${A[@]}" --seed "$s" -v -name ../in/small.fa
    done
    s=${SEEDS%% *}
    run_case "pipe"         pipe:../in/edge.fa "${A[@]}" --seed "$s" -name /dev/stdin
    run_case "-v -o"        none "${A[@]}" --seed "$s" -v -o out.fa.gz ../in/edge.fa
    run_case "-v -b"        none "${A[@]}" --seed "$s" -v -b out.bam ../in/frag.bam
    run_case "empty"        none "${A[@]}" --seed "$s" ../in/empty.fa
    run_case "empty.gz"     none "${A[@]}" --seed "$s" -o out.fa.gz ../in/empty.fa.gz
    run_case "only header"  none "${A[@]}" --seed "$s" ../in/onlyheader.fa
    run_case "blank first"  none "${A[@]}" --seed "$s" ../in/blankfirst.fa
    run_case "bad fasta"    none "${A[@]}" --seed "$s" ../in/bad.fa
    run_case "bad fasta -o" none "${A[@]}" --seed "$s" -o out.fa.gz ../in/bad.fa
    run_case "truncated gz" none "${A[@]}" --seed "$s" ../in/trunc.fa.gz
    run_case "corrupt gz"   none "${A[@]}" --seed "$s" ../in/corrupt.fa.gz
    run_case "corrupt gz -o" none "${A[@]}" --seed "$s" -o out.fa.gz ../in/corrupt.fa.gz
    run_case "missing input" none "${A[@]}" --seed "$s" ../in/nothere.fa
    run_case "dir input"    none "${A[@]}" --seed "$s" ../in/adir
    run_case "fasta as BAM" none "${A[@]}" --seed "$s" -b out.bam ../in/frag.fa
    run_case "seed 0"       none "${A[@]}" --seed 0 ../in/edge.fa
    run_case "big seed"     none "${A[@]}" --seed 4294967295 ../in/edge.fa
done

echo "== empty matrices (the baseline crashes; the crash must be the same)"
for s in $SEEDS; do
    run_case "empty 5p matrix"        none -matfile $M/empty5- --seed "$s" ../in/edge.fa
    run_case "empty 5p matrix -o"     none -matfile $M/empty5- --seed "$s" -o out.fa.gz ../in/edge.fa
    run_case "empty 5p matrix -last"  none -matfile $M/empty5- -last --seed "$s" ../in/edge.fa
    run_case "empty 5p matrix meth"   none -matfilenonmeth $M/empty5- -matfilemeth $M/double- --seed "$s" ../in/edge.fa
    run_case "empty 5p matrix meth -last" none -matfilenonmeth $M/empty5- -matfilemeth $M/double- -last --seed "$s" ../in/edge.fa
done

echo "== options and errors"
s=${SEEDS%% *}
run_case "no args"           none
run_case "-h"                none -h
run_case "-help"             none -help
run_case "--help"            none --help
run_case "only input"        none ../in/frag.fa
run_case "unknown option"    none -damage 0.03,0.4,0.01,0.7 -zzz ../in/frag.fa
run_case "3 Briggs params"   none -damage 0.03,0.4,0.01 ../in/frag.fa
run_case "v out of range"    none -damage 1.5,0.4,0.01,0.7 ../in/frag.fa
run_case "l out of range"    none -damage 0.03,-0.4,0.01,0.7 ../in/frag.fa
run_case "d out of range"    none -damage 0.03,0.4,2,0.7 ../in/frag.fa
run_case "s out of range"    none -damagelegacy 0.03,0.4,0.01,7 ../in/frag.fa
run_case "-damagess 4"       none -damagess 0.01,0.5,0.7,0.6 ../in/frag.fa
run_case "-damagess range"   none -damagess 0.01,0.5,0.7,1.6,0.7 ../in/frag.fa
run_case "-mat triple"       none -mat triple ../in/frag.fa
run_case "-damage and -mat"  none -damage 0.03,0.4,0.01,0.7 -mat single ../in/frag.fa
run_case "-damage and -mapdamage" none -damage 0.03,0.4,0.01,0.7 -mapdamage $M/md1.txt single ../in/frag.fa
run_case "-damage and -damagess" none -damage 0.03,0.4,0.01,0.7 -damagess 0.01,0.5,0.7,0.6,0.7 ../in/frag.fa
run_case "-mapdamage protocol" none -mapdamage $M/md1.txt triple ../in/frag.fa
run_case "-mapdamage missing" none -mapdamage $M/nothere.txt single ../in/frag.fa
run_case "-mapdamage bad"    none -mapdamage $M/mdbad.txt single ../in/frag.fa
run_case "-matfile missing"  none -matfile $M/nothere- ../in/frag.fa
run_case "-matfile sum > 1"  none -matfile $M/toohigh- ../in/frag.fa
run_case "-profile missing"  none -profile $M/nothere. ../in/frag.fa
run_case "-profile and -matfile" none -profile $M/ATP2. -matfile $M/single- ../in/frag.fa
run_case "meth only one"     none -matfilemeth $M/single- ../in/frag.fa
run_case "nonmeth only one"  none -matfilenonmeth $M/single- ../in/frag.fa
run_case "meth and matfile"  none -matfile $M/single- -matfilenonmeth $M/single- -matfilemeth $M/double- ../in/frag.fa
run_case "meth missing"      none -matfilenonmeth $M/nothere- -matfilemeth $M/double- ../in/frag.fa
run_case "-o and -b"         none -damage 0.03,0.4,0.01,0.7 -o out.fa.gz -b out.bam ../in/frag.bam
run_case "-o unwritable"     none -damage 0.03,0.4,0.01,0.7 --seed "$s" -o ../in/adir/no/out.fa.gz ../in/frag.fa
run_case "-b unwritable"     none -damage 0.03,0.4,0.01,0.7 --seed "$s" -b ../in/adir/no/out.bam ../in/frag.bam
run_case "-b missing input"  none -damage 0.03,0.4,0.01,0.7 --seed "$s" -b out.bam ../in/nothere.bam
run_case "options after input" none -damage 0.03,0.4,0.01,0.7 ../in/frag.fa --seed 3

# without --seed the output is random, but the errors are not
run_case "no seed, missing input" none -damage 0.03,0.4,0.01,0.7 ../in/nothere.fa
run_case "no seed, empty input"   none -damage 0.03,0.4,0.01,0.7 ../in/empty.fa
run_case "no seed, bad input"     none -mat double ../in/bad.fa

echo
echo "$NCASES cases, $NFAIL with differences ($NNONDET more where the baseline itself is not reproducible, see above)"
if [ "$NFAIL" -ne 0 ]; then
    echo "the differing outputs are kept in $WORK/diff"
    exit 1
fi
if [ "$CLEAN" = 1 ]; then
    rm -rf "$WORK"
fi
exit 0
