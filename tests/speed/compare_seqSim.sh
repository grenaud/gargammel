#!/usr/bin/env bash
#
# Differential test for seqSim: runs two seqSim builds over the same inputs,
# options and seeds and checks that they behave identically, byte for byte:
# standard output, standard error, the exit code and every file written
# (plain and gzip-compressed FASTQ alike, compared with cmp on the raw bytes).
#
# Usage:  tests/speed/compare_seqSim.sh [options] NEW BASELINE
#
#   NEW, BASELINE   a seqSim binary, or a gargammel tree (its src/seqSim is used)
#
#   --tools [dir]   Where fragSim and adptSim are, to make the inputs (default:
#                   the directory of the BASELINE binary)
#   --genome [fa]   The genome the fragments are cut from (default: the hg38
#                   chr21 of the test data if it is there, else a random one)
#   --seeds "s..."  Seeds to run every configuration with (default: 5 seeds)
#   --quick         A smaller matrix (for a fast check while working)
#   --keep          Keep the working directory
#
# Nothing is built: both binaries must exist.  Every command runs under
# "nice -n 19" and no seqSim is given more than -t 4.  The working directory
# is made under $TMPDIR (default /tmp).  Exits 0 if every comparison matched,
# 1 otherwise.

set -u
export LC_ALL=C

SCRIPTDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
GARGDIR="$( dirname "$( dirname "$SCRIPTDIR" )" )"

TOOLS=""
GENOME=""
SEEDS="1 7 42 1234 2147483647"
QUICK=""
KEEP=""
ARGS=()
while [ $# -gt 0 ]; do
    case "$1" in
	--tools)  TOOLS="$2"; shift 2 ;;
	--genome) GENOME="$2"; shift 2 ;;
	--seeds)  SEEDS="$2"; shift 2 ;;
	--quick)  QUICK=1; shift ;;
	--keep)   KEEP=1; shift ;;
	-h|--help) sed -n '2,24p' "$0" | sed 's/^# \?//'; exit 0 ;;
	-*) echo "unknown option $1" >&2; exit 2 ;;
	*)  ARGS+=("$1"); shift ;;
    esac
done
if [ ${#ARGS[@]} -ne 2 ]; then
    sed -n '2,24p' "$0" | sed 's/^# \?//' >&2
    exit 2
fi

resolve() {
    local p="$1"
    if [ -d "$p" ]; then p="$p/src/seqSim"; fi
    [ -x "$p" ] || { echo "not an executable seqSim: $p" >&2; exit 2; }
    echo "$(cd "$(dirname "$p")" && pwd)/$(basename "$p")"
}
NEW=$(resolve "${ARGS[0]}")
BASE=$(resolve "${ARGS[1]}")
[ -n "$TOOLS" ] || TOOLS=$(dirname "$BASE")
for t in fragSim adptSim; do
    [ -x "$TOOLS/$t" ] || { echo "$TOOLS/$t is missing (see --tools)" >&2; exit 2; }
done
if [ -z "$GENOME" ]; then
    for g in /net/kvasir/pool/projects1/MAAG/PrimateProteins/gargammel/testdata/chr21.fa; do
	[ -f "$g" ] && GENOME="$g"
    done
fi

W=$(mktemp -d "${TMPDIR:-/tmp}/cmp_seqSim.XXXXXX") || exit 2
if [ -z "$KEEP" ]; then trap 'rm -rf "$W"' EXIT; else echo "working directory: $W"; fi
IN="$W/in"
mkdir -p "$IN"

NICE="nice -n 19"
NCASE=0
NRUN=0
NFAIL=0

# ---------------------------------------------------------------------------
# inputs
# ---------------------------------------------------------------------------

if [ -z "$GENOME" ]; then
    # a random genome with a lowercase stretch and an N run
    awk 'BEGIN{srand(3); print ">rnd1"; for(l=0;l<4000;l++){s=""; for(i=0;i<60;i++){c=substr("ACGT",int(rand()*4)+1,1); if(l>1000&&l<1200)c=tolower(c); if(l>2000&&l<2010)c="N"; s=s c} print s}}' > "$IN/genome.fa"
    GENOME="$IN/genome.fa"
fi
SIZEFREQ="$GARGDIR/src/sizefreq.size.gz"
NFR=3000; NBIG=100000
[ -n "$QUICK" ] && { NFR=800; NBIG=30000; }

# fragments of the usual aDNA lengths, some lowercase (--case)
$NICE "$TOOLS/fragSim" -n $NFR --seed 5 --case -f "$SIZEFREQ" "$GENOME" > "$IN/frag.fa" 2>/dev/null
# the same with some N bases and N runs put in
awk 'NR%2==0 && (NR/2)%5==0 {s=$0; p=int(length(s)/3); s=substr(s,1,p) "N" substr(s,p+2)} NR%2==0 && (NR/2)%17==0 {s=$0; s="NNNNNNNN" substr(s,9)} NR%2==0 && !((NR/2)%5==0 || (NR/2)%17==0) {s=$0} NR%2==1 {print; next} {print s}' "$IN/frag.fa" > "$IN/fragN.fa"
gzip -c "$IN/fragN.fa" > "$IN/fragN.fa.gz"
# fragments longer than every read length
$NICE "$TOOLS/fragSim" -n 500 --seed 6 -l 320 "$GENOME" > "$IN/long.fa" 2>/dev/null
# many fragments: several 4 MB gzip blocks and 1 MB plain buffers
$NICE "$TOOLS/fragSim" -n $NBIG --seed 8 -f "$SIZEFREQ" "$GENOME" > "$IN/big.fa" 2>/dev/null
gzip -1 -c "$IN/big.fa" > "$IN/big.fa.gz"
# amplicons, as adptSim writes them for art_illumina
for L in 36 75 100 150 250; do
    $NICE "$TOOLS/adptSim" -l $L --seed 9 -artp "$IN/ampp$L.fa" "$IN/fragN.fa" 2>/dev/null
    $NICE "$TOOLS/adptSim" -l $L --seed 9 -arts "$IN/amps$L.fa" "$IN/fragN.fa" 2>/dev/null
done
gzip -c "$IN/ampp75.fa" > "$IN/ampp75.fa.gz"
# amplicons of mixed lengths, some shorter than the reads, with N runs
awk 'NR%2==1{print; next} {n=(NR/2)%4; if(n==0) print substr($0,1,30); else if(n==1) print $0; else if(n==2) print $0 "NNNNNNNNNNACGT" $0; else print tolower($0)}' "$IN/ampp100.fa" > "$IN/ampmix.fa"

# hand-made FASTA: multi-line records, CRLF line ends, empty records and
# names, white space in the defline, a name over 250 characters, text before
# the first '>', no newline at the end, lowercase, N, U
{
    printf 'junk before the first record\n'
    printf '>multi line record\nACGTACGTAC\nGGTTAACCGG\nacgtnnACGT\n'
    printf '>crlf\tname with tab\r\nACGTTGCAACGTTGCAAGGT\r\nCCATGGAT\r\n'
    printf '>empty_seq\n'
    printf '>\nACGTACGTACGTACGT\n'
    printf '>   leading_spaces  rest\nTTTTTTTTTTGGGGGGGGGGCCCCCCCCCCAAAAAAAAAA\n'
    printf '>%s\n' "$(printf 'x%.0s' $(seq 1 300))"
    printf 'ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n'
    printf '>allN\nNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNN\n'
    printf '>lower\nacgtacgtacgtacgtacgtacgtacgtacgtacgtnnnnacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgt\n'
    printf '>blank_lines\nACGTACGTAC\n\nGGTTAACCGG\n\n'
    printf '>last_no_newline\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT'
} > "$IN/hand.fa"
# the same as amplicons (which may hold anything)
{ cat "$IN/hand.fa"; printf '\n>uracil\nACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGUACGU\n>iupac\nACGTRYKMSWACGTRYKMSWACGTRYKMSWACGTRYKMSWACGTRYKMSWACGTRYKMSWACGTRYKMSWACGTRYKMSW\n'; } > "$IN/handamp.fa"
# a fragment with a base adptSim refuses
printf '>ok\nACGTACGTACGT\n>bad\nACGTRACGT\n>after\nACGT\n' > "$IN/badbase.fa"
: > "$IN/empty.fa"
gzip -c "$IN/empty.fa" > "$IN/empty.fa.gz"
printf '>only_header\n' > "$IN/onlyheader.fa"
printf 'no record at all\n' > "$IN/norecord.fa"
# a truncated gzip input
head -c 3000 "$IN/fragN.fa.gz" > "$IN/trunc.fa.gz"
# custom quality profiles (ART's format), one gzipped
$NICE "$BASE" --dumpprofile HiSeq2kL100R1 > "$IN/prof1.txt"
$NICE "$BASE" --dumpprofile HiSeq2kL100R2 > "$IN/prof2.txt"
gzip -c "$IN/prof2.txt" > "$IN/prof2.txt.gz"
$NICE "$BASE" --dumpprofile EmpR36R1 > "$IN/prof36.txt"
printf 'not a profile\n' > "$IN/badprof.txt"

# ---------------------------------------------------------------------------
# running and comparing
# ---------------------------------------------------------------------------

# run_one [dir] [binary] [args...]: runs in [dir], stdin from $STDIN_FILE
# (or /dev/null), stdout and stderr and the exit code kept as files there
run_one() {
    local d="$1" bin="$2"; shift 2
    mkdir -p "$d"
    ( cd "$d" && $NICE "$bin" "$@" < "${STDIN_FILE:-/dev/null}" > .stdout 2> .stderr; echo $? > .rc )
}

# compare [name] [args...]: one configuration, both binaries, compared
compare() {
    local name="$1"; shift
    NRUN=$((NRUN+1))
    local db="$W/run/b" dn="$W/run/n"
    rm -rf "$W/run"
    run_one "$db" "$BASE" "$@"
    run_one "$dn" "$NEW" "$@"
    local lb ln bad=""
    lb=$(cd "$db" && find . -type f | sort)
    ln=$(cd "$dn" && find . -type f | sort)
    if [ "$lb" != "$ln" ]; then
	bad="the files written differ: [$(echo $lb)] vs [$(echo $ln)]"
    else
	local f
	for f in $lb; do
	    if ! cmp -s "$db/$f" "$dn/$f"; then bad="$bad ${f#./}"; fi
	done
    fi
    if [ -n "$bad" ]; then
	NFAIL=$((NFAIL+1))
	echo "DIFF  $name: seqSim $*${STDIN_FILE:+ < $STDIN_FILE}: $bad"
	if [ -n "$KEEP" ]; then mv "$W/run" "$W/fail.$NFAIL"; fi
    fi
}

# case_seeds [name] [args...]: compare with every seed
case_seeds() {
    local name="$1"; shift
    NCASE=$((NCASE+1))
    local s
    for s in $SEEDS; do compare "$name/seed$s" "$@" --seed "$s"; done
    printf '.'
}
# case_once [name] [args...]: compare once (errors, no randomness involved)
case_once() {
    local name="$1"; shift
    NCASE=$((NCASE+1))
    compare "$name" "$@"
    printf '.'
}

echo "new:      $NEW"
echo "baseline: $BASE"
echo "seeds:    $SEEDS"
printf 'running'

# --- every sequencing system, its read lengths, single and paired end -------
# (system:read lengths it can do; MinS is single-end only)
SYSTEMS="GA1:36,44 GA2:36,50,75 HS10:75,100 HS20:36,100 HS25:36,75,100,125,150 HSXn:100,150 HSXt:75,150 MinS:36,50 MSv1:150,250 MSv3:100,250 NS50:36,75"
[ -n "$QUICK" ] && SYSTEMS="GA1:36 GA2:75 HS10:100 HS20:100 HS25:75,150 HSXn:150 HSXt:150 MinS:50 MSv1:250 MSv3:250 NS50:75"
for sl in $SYSTEMS; do
    sys=${sl%%:*}
    for L in $(echo ${sl#*:} | tr ',' ' '); do
	case_seeds "$sys-se-$L" -ss $sys -l $L -o out "$IN/fragN.fa"
	if [ $sys != MinS ]; then
	    case_seeds "$sys-pe-$L" -ss $sys -p -l $L -o out "$IN/fragN.fa"
	    case_seeds "$sys-pe-$L-gz" -ss $sys -p -l $L -gz -o out "$IN/fragN.fa.gz"
	else
	    case_once "MinS-pe-refused" -ss MinS -p -l $L -o out --seed 1 "$IN/fragN.fa"
	fi
    done
done

# --- longer fragments, lowercase, hand-made records, more reads per fragment -
for L in 36 75 150 250; do
    case_seeds "long-pe-$L" -ss MSv3 -p -l $L -o out "$IN/long.fa"
done
case_seeds "frag-lower-se" -ss HS25 -l 75 -o out "$IN/frag.fa"
case_seeds "hand-se" -ss HS25 -l 75 -o out "$IN/hand.fa"
case_seeds "hand-pe" -ss HS25 -p -l 100 -o out "$IN/hand.fa"
case_seeds "hand-pe-36" -ss GA1 -p -l 36 -nf 0 -o out "$IN/hand.fa"
case_seeds "count3-pe" -ss HS25 -p -l 75 -c 3 -o out "$IN/fragN.fa"
case_seeds "count0" -ss HS25 -p -l 75 -c 0 -o out "$IN/fragN.fa"
case_seeds "tag" -ss HS25 -l 75 -d tagX_ -o out "$IN/fragN.fa"

# --- amplicons (-amp) -------------------------------------------------------
for L in 36 75 100 150 250; do
    case $L in 36) sys=GA1;; 75) sys=NS50;; 100) sys=HS20;; 150) sys=HS25;; 250) sys=MSv3;; esac
    case_seeds "amp-pe-$L" -amp -ss $sys -p -l $L -o out "$IN/ampp$L.fa"
    case_seeds "amp-se-$L" -amp -ss $sys -l $L -o out "$IN/amps$L.fa"
done
case_seeds "amp-gzin" -amp -ss HS25 -p -l 75 -o out "$IN/ampp75.fa.gz"
case_seeds "amp-mixed-pe" -amp -ss HS25 -p -l 75 -o out "$IN/ampmix.fa"
case_seeds "amp-mixed-se" -amp -ss HS25 -l 100 -o out "$IN/ampmix.fa"
case_seeds "amp-mixed-indel" -amp -ss HS25 -p -l 100 -ir 0.05 -dr 0.08 -ir2 0.05 -dr2 0.1 -o out "$IN/ampmix.fa"
case_seeds "amp-hand-pe" -amp -ss HS25 -p -l 50 -nf 0 -o out "$IN/handamp.fa"
case_seeds "amp-hand-se" -amp -ss HS25 -l 50 -o out "$IN/handamp.fa"
case_seeds "amp-adapter-warning" -amp -ss HS25 -l 75 -f ACGT -s TTTT --adptseed 3 -o out "$IN/amps75.fa"

# --- quality shifts and limits ----------------------------------------------
for qs in "-qs -5" "-qs 3" "-qs2 -10" "-qs2 7" "-qs -40 -qs2 -40" "-qs 60 -qs2 60" "-qL 10" "-qU 30" "-qL 5 -qU 35 -qs -3 -qs2 2"; do
    case_seeds "q[$qs]" -ss HS25 -p -l 75 $qs -o out "$IN/fragN.fa"
done

# --- indel rates, including none and very high ones, and -k -------------------
for ir in "-ir 0 -dr 0 -ir2 0 -dr2 0" "--noindel" "-ir 0.001 -dr 0.002" "-ir2 0.01 -dr2 0.02" \
	  "-ir 0.05 -dr 0.05 -ir2 0.1 -dr2 0.1" "-ir 0.5 -dr 0.5 -ir2 0.5 -dr2 0.5" \
	  "-ir 1 -dr 1 -ir2 1 -dr2 1" "-ir 0.9 -dr 0 -ir2 0 -dr2 0.9" "-ir 0.02 -dr 0.02 -k 1" \
	  "-ir 0.2 -dr 0.2 -k 3" "-k 0" "-ir 1e-40 -dr 1e-12"; do
    case_seeds "indel[$ir]-pe" -ss HS25 -p -l 75 $ir -o out "$IN/fragN.fa"
    case_seeds "indel[$ir]-se" -ss MSv3 -l 250 $ir -o out "$IN/fragN.fa"
done
case_seeds "indel-high-36" -ss GA1 -p -l 36 -ir 0.8 -dr 0.8 -ir2 0.8 -dr2 0.8 -o out "$IN/fragN.fa"
case_seeds "indel-amp-short" -amp -ss HS25 -l 75 -ir 0.3 -dr 0.01 -o out "$IN/ampmix.fa"

# --- N masking ----------------------------------------------------------------
for nf in 0 1 2 5 36; do
    case_seeds "nf$nf" -ss HS25 -p -l 75 -nf $nf -o out "$IN/fragN.fa"
done
case_seeds "nf-amp" -amp -ss HS25 -p -l 75 -nf 3 -o out "$IN/ampmix.fa"

# --- custom profiles ----------------------------------------------------------
case_seeds "prof-pe" -1 "$IN/prof1.txt" -2 "$IN/prof2.txt" -p -l 100 -o out "$IN/fragN.fa"
case_seeds "prof-pe-gzprof" -1 "$IN/prof1.txt" -2 "$IN/prof2.txt.gz" -p -l 90 -qs -2 -o out "$IN/fragN.fa"
case_seeds "prof-se" -1 "$IN/prof36.txt" -l 36 -o out "$IN/fragN.fa"
case_seeds "prof-and-ss" -ss HS25 -1 "$IN/prof36.txt" -l 30 -o out "$IN/fragN.fa"

# --- adapters and the padding seed ----------------------------------------------
case_seeds "adapters" -ss HS25 -p -l 100 -f ACGTACGTAAAA -s ttttggggcccc -o out "$IN/fragN.fa"
case_seeds "adapters-empty" -ss HS25 -p -l 75 -f "" -s "" -o out "$IN/fragN.fa"
case_seeds "adapters-N" -ss HS25 -p -l 75 -s ACGTNNNNACGT -o out "$IN/fragN.fa"
case_seeds "adapters-se" -ss HS25 -l 150 -f AAAA -s CCCCCCCC -o out "$IN/fragN.fa"
for a in 0 1 99 4294967295; do
    case_seeds "adptseed$a" -ss HS25 -p -l 150 --adptseed $a -o out "$IN/fragN.fa"
done
case_seeds "rs" -ss HS25 -l 75 -o out "$IN/fragN.fa" -rs 77
case_seeds "seed-neg" -ss HS25 -l 75 -o out "$IN/fragN.fa" --seed -5
case_seeds "seed-big" -ss HS25 -l 75 -o out "$IN/fragN.fa" --seed 8589934597

# --- output forms ---------------------------------------------------------------
case_seeds "stdout-se" -ss HS25 -l 75 -o - "$IN/fragN.fa"
case_seeds "stdout-se-gz" -ss HS25 -l 75 -gzl 2 -o - "$IN/fragN.fa"
case_seeds "fq1-stdout-fq2-file" -ss HS25 -p -l 75 --fq1 - --fq2 r2.fq "$IN/fragN.fa"
case_seeds "fq-gz-suffix" -ss HS25 -p -l 75 --fq1 r1.fq.gz --fq2 r2.fq "$IN/fragN.fa"
case_seeds "fq-fd" -ss HS25 -l 75 --fq1 /dev/stdout "$IN/fragN.fa"
case_seeds "fq-fdspec" -ss HS25 -l 75 --fq1 fd:1 "$IN/fragN.fa"
case_seeds "devnull-pe" -ss HS25 -p -l 75 -o /dev/null "$IN/fragN.fa"
case_seeds "quiet" -ss HS25 -p -l 75 -q -o out "$IN/fragN.fa"
case_seeds "gz-quiet" -ss HS25 -p -l 75 -q -gz -o out "$IN/fragN.fa"
case_seeds "in-option" -ss HS25 -l 75 -o out -i "$IN/fragN.fa"
STDIN_FILE="$IN/fragN.fa" case_seeds "stdin-dash" -ss HS25 -p -l 75 -o out -
STDIN_FILE="$IN/fragN.fa.gz" case_seeds "stdin-gz" -ss HS25 -p -l 75 -gz -o out /dev/stdin
STDIN_FILE="$IN/fragN.fa" case_seeds "stdin-fd0" -ss HS25 -l 75 -o - fd:0

# --- gzip levels and threads, on enough reads for several gzip members ------------
for lvl in 1 2 3 4 5 6 7 8 9; do
    case_once "gzl$lvl-big-pe" -ss HS25 -p -l 75 -gzl $lvl -t 2 --seed 3 -o out "$IN/big.fa.gz"
done
for t in 1 2 3 4; do
    case_seeds "t$t-big-pe" -ss HS25 -p -l 75 -gzl 4 -t $t -o out "$IN/big.fa.gz"
    case_once "t$t-big-se-stdout" -ss HS25 -l 150 -gz -t $t --seed 5 -o - "$IN/big.fa"
    case_once "t$t-big-plain" -ss HS25 -p -l 100 -t $t --seed 6 -o out "$IN/big.fa"
done
case_once "big-se-plain-stdout" -ss HS25 -l 75 --seed 9 -c 2 -o - "$IN/big.fa"
case_once "big-gz-c2" -ss HS25 -p -l 125 -c 2 -gzl 1 -t 4 --seed 10 -o out "$IN/big.fa"

# --- empty and degenerate inputs ---------------------------------------------------
for f in empty.fa empty.fa.gz onlyheader.fa norecord.fa; do
    case_seeds "input-$f" -ss HS25 -p -l 75 -o out "$IN/$f"
    case_seeds "input-$f-gz" -ss HS25 -l 75 -gz -o out "$IN/$f"
done
STDIN_FILE="$IN/empty.fa" case_seeds "stdin-empty" -ss HS25 -l 75 -o - -

# --- errors -------------------------------------------------------------------------
case_once "err-noargs"
case_once "err-help" --help
case_once "err-profiles" --profiles
case_once "err-dump" --dumpprofile EmpR36R1
case_once "err-dump-bad" --dumpprofile nosuchprofile
case_once "err-noinput" -ss HS25 -l 75 -o out
case_once "err-nolen" -ss HS25 -o out "$IN/fragN.fa"
case_once "err-noout" -ss HS25 -l 75 "$IN/fragN.fa"
case_once "err-missing" -ss HS25 -l 75 -o out --seed 1 "$IN/does_not_exist.fa"
case_once "err-truncated" -ss HS25 -l 75 -o out --seed 1 "$IN/trunc.fa.gz"
case_once "err-badbase" -ss HS25 -l 75 -o out --seed 1 "$IN/badbase.fa"
case_once "err-badbase-pe" -ss HS25 -p -l 75 -gz -o out --seed 1 "$IN/badbase.fa"
case_once "err-badadapter" -ss HS25 -p -l 75 -s ACGTXACGT -o out --seed 1 "$IN/fragN.fa"
case_once "err-badadapter-se" -ss HS25 -l 75 -s ACGTXACGT -o out --seed 1 "$IN/fragN.fa"
case_once "err-unknown-opt" -ss HS25 -l 75 --bogus -o out "$IN/fragN.fa"
case_once "err-unknown-ss" -ss XX99 -l 75 -o out --seed 1 "$IN/fragN.fa"
case_once "err-toolong" -ss HS25 -l 200 -o out --seed 1 "$IN/fragN.fa"
case_once "err-l0" -ss HS25 -l 0 -o out "$IN/fragN.fa"
case_once "err-gzl10" -ss HS25 -l 75 -gzl 10 -o out "$IN/fragN.fa"
case_once "err-t0" -ss HS25 -l 75 -t 0 -o out "$IN/fragN.fa"
case_once "err-nf" -ss HS25 -l 75 -nf 76 -o out "$IN/fragN.fa"
case_once "err-qLqU" -ss HS25 -l 75 -qL 30 -qU 20 -o out "$IN/fragN.fa"
case_once "err-ir" -ss HS25 -l 75 -ir 2 -o out "$IN/fragN.fa"
case_once "err-pe-stdout" -ss HS25 -p -l 75 -o - --seed 1 "$IN/fragN.fa"
case_once "err-pe-nofq2" -ss HS25 -p -l 75 --fq1 r1.fq --seed 1 "$IN/fragN.fa"
case_once "err-prof-no2" -1 "$IN/prof1.txt" -p -l 75 -o out --seed 1 "$IN/fragN.fa"
case_once "err-prof-only2" -2 "$IN/prof2.txt" -l 75 -o out --seed 1 "$IN/fragN.fa"
case_once "err-prof-bad" -1 "$IN/badprof.txt" -l 75 -o out --seed 1 "$IN/fragN.fa"
case_once "err-prof-short" -1 "$IN/prof36.txt" -l 75 -o out --seed 1 "$IN/fragN.fa"
case_once "err-prof-mismatch" -1 "$IN/prof1.txt" -2 "$IN/prof36.txt" -p -l 30 -o out --seed 1 "$IN/fragN.fa"
case_once "err-outdir" -ss HS25 -l 75 -o /nonexistent/dir/out --seed 1 "$IN/fragN.fa"
case_once "err-two-inputs" -ss HS25 -l 75 -o out "$IN/fragN.fa" "$IN/frag.fa"

echo
echo "$NCASE configurations, $NRUN comparisons, $NFAIL with differences"
if [ $NFAIL -ne 0 ]; then exit 1; fi
echo "all identical"
exit 0
