#!/usr/bin/env bash
#
# Test suite for the gargammel subcomponents.
#
# Each of the compiled tools (fragSim, deamSim, adptSim, fasta2fastas,
# mapDamage2prof, damage_patterns2prof) and the gargammel.pl wrapper is run on
# small synthetic inputs generated on the fly and its output is checked.
#
# Usage:  tests/run_tests.sh [options]
#
#   --only [pattern]   Only run the test groups matching [pattern]. Several
#                      names may be given, separated by | or by spaces, and
#                      each may be a shell wildcard, e.g.
#                      --only 'fragSim|deamSim'   --only '*Sim'
#   --list             List the test groups and exit
#   --keep             Do not delete the temporary working directory
#   -v, --verbose      Echo every command that is run
#   -h, --help         This message
#
# Returns 0 if every test passed, 1 otherwise.
#

# some checks compare the output of sort, so use one collation everywhere
export LC_ALL=C

TESTDIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
GARGDIR="$( dirname "$TESTDIR" )"
SRCDIR="$GARGDIR/src"

TESTGROUPS="usage fasta2fastas fragSim deamSim adptSim mapDamage2prof damage_patterns2prof art seqSim seqSim_aarch64 pipeline gargammel"

ONLY=""
KEEP=""
VERBOSE=""

while [ $# -gt 0 ]; do
    case "$1" in
	--only)    ONLY="$2"; shift 2 ;;
	--list)    echo $TESTGROUPS | tr ' ' '\n'; exit 0 ;;
	--keep)    KEEP=1; shift ;;
	-v|--verbose) VERBOSE=1; shift ;;
	-h|--help) sed -n '2,20p' "$0" | sed 's/^# \?//'; exit 0 ;;
	*)         echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done

if [ -t 1 ]; then
    CGREEN=$'\033[32m'; CRED=$'\033[31m'; CYELLOW=$'\033[33m'; CBOLD=$'\033[1m'; COFF=$'\033[0m'
else
    CGREEN=""; CRED=""; CYELLOW=""; CBOLD=""; COFF=""
fi

NPASS=0
NFAIL=0
NSKIP=0
FAILED=""

W=$(mktemp -d "${TMPDIR:-/tmp}/gargammel-test.XXXXXX") || exit 1
if [ -z "$KEEP" ]; then
    trap 'rm -rf "$W"' EXIT
fi

pass() { NPASS=$((NPASS+1)); printf '  %sok%s   %s\n' "$CGREEN" "$COFF" "$1"; }
fail() {
    NFAIL=$((NFAIL+1))
    FAILED="$FAILED
    $1"
    printf '  %sFAIL%s %s\n' "$CRED" "$COFF" "$1"
    [ -n "$2" ] && printf '         %s\n' "$2"
    return 0
}
skip() { NSKIP=$((NSKIP+1)); printf '  %sskip%s %s (%s)\n' "$CYELLOW" "$COFF" "$1" "$2"; }
group() { printf '\n%s== %s%s\n' "$CBOLD" "$1" "$COFF"; }

# eq [description] [expected] [actual]
eq() {
    if [ "x$2" = "x$3" ]; then pass "$1"; else fail "$1" "expected [$2] but got [$3]"; fi
}

# ne [description] [not expected] [actual]
ne() {
    if [ "x$2" != "x$3" ]; then pass "$1"; else fail "$1" "did not expect [$3]"; fi
}

# ok [description] [return code] [extra info on failure]
ok() {
    if [ "$2" -eq 0 ]; then pass "$1"; else fail "$1" "${3:-returned $2}"; fi
}

# run [logname] [cmd...]  -- runs a command, stdout in $W/[logname].out,
# stderr in $W/[logname].err, sets $RC.  Nothing here should take minutes, so
# a command that does is killed rather than left to stall the whole suite.
TIMEOUT=300
run() {
    local name="$1"; shift
    [ -n "$VERBOSE" ] && printf '     $ %s\n' "$*" >&2
    if command -v timeout >/dev/null 2>&1; then
	timeout "$TIMEOUT" "$@" >"$W/$name.out" 2>"$W/$name.err"
    else
	"$@" >"$W/$name.out" 2>"$W/$name.err"
    fi
    RC=$?
    if [ "$RC" -eq 124 ]; then
	echo "timed out after ${TIMEOUT}s" >> "$W/$name.err"
    fi
    return $RC
}

# tail of the stderr of the last run, for failure messages
lasterr() { tail -n 2 "$W/$1.err" 2>/dev/null | tr '\n' ' '; }

# does the group name match what --only asked for? The pattern may hold
# several names separated by | or by spaces, each of them a shell wildcard
wants() {
    [ -z "$ONLY" ] && return 0
    local pat
    for pat in ${ONLY//|/ }; do
	case "$1" in $pat) return 0 ;; esac
    done
    return 1
}

#####################################################################
# fasta helpers.  Every tool here writes one sequence per line, so
# a record is a defline followed by a single sequence line.
#####################################################################

# cat a fasta whether it is gzipped or not
fa_cat() {
    case "$1" in
	*.gz) gzip -cd "$1" ;;
	*)    cat "$1" ;;
    esac
}

fa_count() { fa_cat "$1" | grep -c '^>' ; }
fa_seqs()  { fa_cat "$1" | grep -v '^>' ; }
fa_lens()  { fa_seqs "$1" | awk '{print length($0)}' ; }
# the sorted set of distinct sequence lengths, comma separated
fa_lenset() { fa_lens "$1" | sort -n -u | tr '\n' ',' ; }

# is the file a valid gzip stream?
is_gzip() { gzip -t "$1" >/dev/null 2>&1 ; }

# is the file a BAM file? (BGZF is valid gzip and starts with the BAM magic)
is_bam() {
    is_gzip "$1" || return 1
    [ "$(gzip -cd "$1" 2>/dev/null | head -c 4)" = "BAM$(printf '\1')" ]
}

#####################################################################
# Fixtures
#####################################################################

# A deterministic pseudo-random DNA sequence, so that every run of the
# suite works on exactly the same reference. MINSTD generator, the
# arithmetic stays well inside the 53 bits of an awk double.
make_fasta() {
    local out="$1" name="$2" len="$3" seed="$4"
    awk -v name="$name" -v len="$len" -v x="$seed" 'BEGIN{
	printf ">%s\n", name;
	line="";
	for(i=0;i<len;i++){
	    x=(16807*x)%2147483647;
	    line=line substr("ACGT", int(x/1024)%4+1, 1);
	    if(length(line)==60){ print line; line=""; }
	}
	if(length(line)>0) print line;
    }' > "$out"
    # the .fai that fragSim mmaps; deterministic since we control the layout
    awk -v name="$name" 'BEGIN{ off=length(name)+2 } !/^>/{ n+=length($0) } END{
	print name "\t" n "\t" off "\t60\t61"
    }' "$out" > "$out.fai"
}

setup_fixtures() {
    REF="$W/ref.fa"
    make_fasta "$REF" testchr 20000 42

    REF2="$W/ref2.fa"
    make_fasta "$REF2" testchr2 20000 4242

    # one fragment length per line, for fragSim -s
    printf '30\n40\n50\n30\n40\n50\n' > "$W/sizes.size"

    # length[TAB]frequency, for fragSim -f
    printf '25\t0.5\n45\t0.5\n' > "$W/sizes.freq"

    # a fasta carrying every IUPAC ambiguity code fasta2fastas knows about
    printf '>iupacchr\nACGTRYSWKMACGTRYSWKM\n' > "$W/iupac.fa"

    MAPDAMAGE="$GARGDIR/examplesMapDamage/results_LaBrana/misincorporation.txt"
    MAPDAMAGE2="$GARGDIR/examplesMapDamage/results_Ust_Ishim/misincorporation.txt"
    DNACOMP="$SRCDIR/dnacomp.txt"

    # substitution matrices in the format of damage-patterns, i.e. a header
    # of 13 tab separated fields and then "value [low..high]" per cell.
    # In a damage-patterns 3' matrix the *last* row is the base next to the
    # end of the molecule, so the damage grows down the file there.
    make_dp_dat "$W/dp-5p.dat" 6 fwd
    make_dp_dat "$W/dp-3p.dat" 7 rev
    DPROWS=20
}

# a plausible looking damage-patterns matrix: column 6 is C>T and column 7 is
# G>A, the chosen one decays away from the end of the molecule, the rest is flat
make_dp_dat() {
    awk -v dcol="$2" -v dir="$3" 'BEGIN{
	n=20;
	printf "\tA>C\tA>G\tA>T\tC>A\tC>G\tC>T\tG>A\tG>C\tG>T\tT>A\tT>C\tT>G\n";
	for(pos=0;pos<n;pos++){
	    printf "%d", pos;
	    d = (dir=="rev") ? (n-1-pos) : pos;
	    for(c=1;c<=12;c++){
		if(c==dcol) v=0.3*exp(-d/3.0); else v=0.002;
		printf "\t%.4e [%.4e..%.4e]", v, v*0.9, v*1.1;
	    }
	    printf "\n";
	}
    }' > "$1"
}

#####################################################################
# usage: every binary must be there and must document itself
#####################################################################

test_usage() {
    group "usage / smoke test"
    local prog
    for prog in fragSim deamSim adptSim fasta2fastas mapDamage2prof damage_patterns2prof; do
	if [ ! -x "$SRCDIR/$prog" ]; then
	    fail "$prog is built" "$SRCDIR/$prog is missing, run 'make' first"
	    continue
	fi
	pass "$prog is built"

	run "usage-$prog" "$SRCDIR/$prog"
	eq "$prog with no argument exits 1" 1 "$RC"

	run "help-$prog" "$SRCDIR/$prog" -h
	if grep -q -- "-h" "$W/help-$prog.out" || [ -s "$W/help-$prog.out" ]; then
	    pass "$prog -h prints a usage message"
	else
	    fail "$prog -h prints a usage message" "nothing on stdout"
	fi
    done
}

#####################################################################
# fasta2fastas: splits the IUPAC codes of a chromosome into two haplotypes
#####################################################################

test_fasta2fastas() {
    group "fasta2fastas"
    local prog="$SRCDIR/fasta2fastas"
    [ -x "$prog" ] || { skip "fasta2fastas" "not built"; return; }

    run f2f "$prog" "$W/iupac.fa" "$W/hap"
    ok "runs on a fasta with IUPAC codes" "$RC" "$(lasterr f2f)"

    local h1="$W/hap1.fa.gz" h2="$W/hap2.fa.gz"
    if [ ! -s "$h1" ] || [ ! -s "$h2" ]; then
	fail "writes hap1.fa.gz and hap2.fa.gz" "one of the two is missing or empty"
	return
    fi
    pass "writes hap1.fa.gz and hap2.fa.gz"

    if is_gzip "$h1" && is_gzip "$h2"; then pass "both haplotypes are gzipped"
    else fail "both haplotypes are gzipped"; fi

    eq "haplotype 1 keeps the defline" ">iupacchr" "$(fa_cat "$h1" | head -1)"
    eq "haplotype 2 keeps the defline" ">iupacchr" "$(fa_cat "$h2" | head -1)"

    local inseq s1 s2
    inseq=$(fa_seqs "$W/iupac.fa" | tr -d '\n')
    s1=$(fa_seqs "$h1" | tr -d '\n')
    s2=$(fa_seqs "$h2" | tr -d '\n')

    eq "haplotype 1 has the length of the input" "${#inseq}" "${#s1}"
    eq "haplotype 2 has the length of the input" "${#inseq}" "${#s2}"

    # at an unambiguous base both haplotypes must carry that base, at an
    # ambiguous one they must carry the two bases the code stands for, in
    # either order since fasta2fastas picks the phase at random
    local i c a b bad_fixed=0 bad_iupac=0 pair
    for (( i=0; i<${#inseq}; i++ )); do
	c=${inseq:$i:1}; a=${s1:$i:1}; b=${s2:$i:1}
	case "$c" in
	    R) pair="AG" ;; Y) pair="CT" ;; S) pair="CG" ;;
	    W) pair="AT" ;; K) pair="GT" ;; M) pair="AC" ;;
	    *) [ "$a" = "$c" ] && [ "$b" = "$c" ] || bad_fixed=$((bad_fixed+1)); continue ;;
	esac
	[ "$a$b" = "$pair" ] || [ "$b$a" = "$pair" ] || bad_iupac=$((bad_iupac+1))
    done
    eq "unambiguous bases are copied to both haplotypes" 0 "$bad_fixed"
    eq "IUPAC codes are resolved into their two bases" 0 "$bad_iupac"

    run f2f-args "$prog" "$W/iupac.fa"
    eq "rejects a wrong number of arguments" 1 "$RC"
}

#####################################################################
# fragSim: draws aDNA fragments from a chromosome
#####################################################################

test_fragSim() {
    group "fragSim"
    local prog="$SRCDIR/fragSim"
    [ -x "$prog" ] || { skip "fragSim" "not built"; return; }

    # --- fixed length ------------------------------------------------
    run frag-fixed "$prog" -n 200 -l 35 --seed 1 "$REF"
    ok "-n 200 -l 35 runs" "$RC" "$(lasterr frag-fixed)"
    cp "$W/frag-fixed.out" "$W/frag35.fa"
    eq "-n 200 produces 200 fragments" 200 "$(fa_count "$W/frag35.fa")"
    eq "-l 35 produces fragments of length 35 only" "35," "$(fa_lenset "$W/frag35.fa")"

    # the defline is chr:strand:start:end:length, the last field must agree
    # with the sequence that follows it
    local badlen
    badlen=$(awk '/^>/{n=split(substr($0,2),a,":"); want=a[n]; getline s;
		      if(length(s)!=want) bad++ } END{print bad+0}' "$W/frag35.fa")
    eq "the length in the defline matches the sequence" 0 "$badlen"

    local badcoord
    badcoord=$(awk '/^>/{n=split(substr($0,2),a,":");
			 if(a[n]!=(a[n-1]-a[n-2])) bad++ } END{print bad+0}' "$W/frag35.fa")
    eq "the coordinates in the defline span the fragment" 0 "$badcoord"

    eq "only ACGT is emitted" "" \
       "$(fa_seqs "$W/frag35.fa" | tr -d 'ACGT\n')"

    # --- the seed ----------------------------------------------------
    run frag-seedA "$prog" -n 50 -l 40 --seed 777 "$REF"
    run frag-seedB "$prog" -n 50 -l 40 --seed 777 "$REF"
    run frag-seedC "$prog" -n 50 -l 40 --seed 778 "$REF"
    if cmp -s "$W/frag-seedA.out" "$W/frag-seedB.out"; then
	pass "the same --seed gives the same fragments"
    else
	fail "the same --seed gives the same fragments"
    fi
    if cmp -s "$W/frag-seedA.out" "$W/frag-seedC.out"; then
	fail "a different --seed gives different fragments"
    else
	pass "a different --seed gives different fragments"
    fi

    # --- size distributions ------------------------------------------
    run frag-s "$prog" -n 300 -s "$W/sizes.size" --seed 2 "$REF"
    ok "-s reads a size distribution" "$RC" "$(lasterr frag-s)"
    eq "-s only draws lengths listed in the file" "30,40,50," \
       "$(fa_lenset "$W/frag-s.out")"

    run frag-f "$prog" -n 300 -f "$W/sizes.freq" --seed 3 "$REF"
    ok "-f reads a size frequency file" "$RC" "$(lasterr frag-f)"
    eq "-f only draws lengths listed in the file" "25,45," \
       "$(fa_lenset "$W/frag-f.out")"

    run frag-logn "$prog" -n 200 --loc 3.5 --scale 0.2 -m 20 -M 80 --seed 4 "$REF"
    ok "--loc/--scale draw from a lognormal" "$RC" "$(lasterr frag-logn)"
    local outofrange
    outofrange=$(fa_lens "$W/frag-logn.out" | awk '$1<20 || $1>80' | wc -l)
    eq "the lognormal stays within -m and -M" 0 "$outofrange"
    ne "the lognormal does not give a single length" 1 \
       "$(fa_lens "$W/frag-logn.out" | sort -u | wc -l)"

    run frag-mM "$prog" -n 300 -s "$W/sizes.size" -m 35 -M 45 --seed 5 "$REF"
    ok "-m/-M run with -s" "$RC" "$(lasterr frag-mM)"
    eq "-m 35 -M 45 keeps only the 40bp fragments" "40," "$(fa_lenset "$W/frag-mM.out")"

    # --- output formats ----------------------------------------------
    run frag-o "$prog" -n 100 -l 30 --seed 6 -o "$W/frag.fa.gz" "$REF"
    ok "-o writes a zipped fasta" "$RC" "$(lasterr frag-o)"
    if is_gzip "$W/frag.fa.gz"; then pass "-o output is gzipped"
    else fail "-o output is gzipped"; fi
    eq "-o keeps the requested number of fragments" 100 "$(fa_count "$W/frag.fa.gz")"

    run frag-b "$prog" -n 100 -l 30 --seed 6 -b "$W/frag.bam" "$REF"
    ok "-b writes a BAM" "$RC" "$(lasterr frag-b)"
    if is_bam "$W/frag.bam"; then pass "-b output is a BAM file"
    else fail "-b output is a BAM file" "no BAM magic"; fi
    if command -v samtools >/dev/null 2>&1; then
	eq "the BAM holds the requested number of fragments" 100 \
	   "$(samtools view -c "$W/frag.bam" 2>/dev/null)"
    else
	skip "the BAM holds the requested number of fragments" "no samtools"
    fi

    # -o and -b at the same time makes no sense
    run frag-ob "$prog" -n 10 -l 30 -o "$W/x.fa.gz" -b "$W/x.bam" "$REF"
    ne "-o together with -b is refused" 0 "$RC"

    # --- strand and naming -------------------------------------------
    run frag-norev "$prog" -n 100 -l 30 --norev --seed 8 "$REF"
    ok "--norev runs" "$RC" "$(lasterr frag-norev)"
    eq "--norev only reports the + strand" "+" \
       "$(grep '^>' "$W/frag-norev.out" | awk -F: '{print $2}' | sort -u | tr -d '\n')"
    eq "without --norev both strands are reported" "+-" \
       "$(grep '^>' "$W/frag35.fa" | awk -F: '{print $2}' | sort -u | tr -d '\n')"

    run frag-tag "$prog" -n 20 -l 30 --seed 9 -tag MYTAG "$REF"
    ok "-tag runs" "$RC" "$(lasterr frag-tag)"
    eq "-tag appends the tag to every defline" 20 \
       "$(grep -c '^>.*MYTAG$' "$W/frag-tag.out")"

    # -uniq used to swallow the argument that followed it
    run frag-uniq "$prog" -n 200 -l 30 --seed 10 -uniq "$REF"
    ok "-uniq runs and does not eat the next argument" "$RC" "$(lasterr frag-uniq)"
    eq "-uniq produces 200 fragments" 200 "$(fa_count "$W/frag-uniq.out")"
    eq "-uniq makes every defline unique" \
       "$(grep -c '^>' "$W/frag-uniq.out")" \
       "$(grep '^>' "$W/frag-uniq.out" | sort -u | wc -l | tr -d ' ')"

    # --- circular genomes --------------------------------------------
    run frag-circ "$prog" -n 200 -l 30 --seed 11 --circ testchr "$REF"
    ok "--circ runs" "$RC" "$(lasterr frag-circ)"
    eq "--circ produces 200 fragments" 200 "$(fa_count "$W/frag-circ.out")"

    # Every fragment of a circular chromosome must be a substring of the
    # chromosome written twice. A small chromosome makes many fragments wrap
    # past the end; the last base of the chromosome used to be dropped there.
    CIRCSEQ=ACGTTGCAAGCTTCGATCCGGATATCGCGTAATGCCATGG
    printf '>testchr\n%s\n' "$CIRCSEQ" > "$W/circ.fa"
    printf 'testchr\t%s\t9\t%s\t%s\n' "${#CIRCSEQ}" "${#CIRCSEQ}" "$((${#CIRCSEQ}+1))" > "$W/circ.fa.fai"
    run frag-circwrap "$prog" -n 1000 -l 15 --seed 5 --norev --circ testchr "$W/circ.fa"
    ok "--circ on a small chromosome runs" "$RC" "$(lasterr frag-circwrap)"
    CIRCBAD=0
    while read -r circfrag; do
	case "$CIRCSEQ$CIRCSEQ" in *"$circfrag"*) ;; *) CIRCBAD=$((CIRCBAD+1)) ;; esac
    done < <(fa_seqs "$W/frag-circwrap.out")
    eq "--circ fragments that wrap keep the last base" 0 "$CIRCBAD"

    # --- base composition --------------------------------------------
    # --comp takes the dnacomp.txt of mapDamage, not misincorporation.txt
    if [ -f "$DNACOMP" ]; then
	run frag-comp "$prog" -n 200 -l 30 --seed 12 --comp "$DNACOMP" --dist 5 "$REF"
	ok "--comp reads a mapDamage dnacomp file" "$RC" "$(lasterr frag-comp)"
	eq "--comp produces 200 fragments" 200 "$(fa_count "$W/frag-comp.out")"
	eq "--comp produces fragments of the requested length" "30," \
	   "$(fa_lenset "$W/frag-comp.out")"
    else
	skip "--comp reads a mapDamage dnacomp file" "no example file"
    fi

    # --- GC bias ------------------------------------------------------
    run frag-gc "$prog" -n 200 -l 30 --seed 13 -gc 0.5 "$REF"
    ok "-gc runs" "$RC" "$(lasterr frag-gc)"
    eq "-gc produces 200 fragments" 200 "$(fa_count "$W/frag-gc.out")"

    # --- fastq mode ---------------------------------------------------
    # --fq trims pre-selected fragments rather than drawing new ones
    awk 'BEGIN{
	     x=99;
	     for(r=1;r<=20;r++){
		 s="";
		 for(i=0;i<60;i++){ x=(16807*x)%2147483647; s=s substr("ACGT",int(x/1024)%4+1,1) }
		 printf "@read%d\n%s\n+\n%s\n", r, s, sprintf("%*s",60,"") ;
	     }
	 }' | sed 's/^ *$/IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII/' \
	    | gzip -c > "$W/reads.fq.gz"

    run frag-fq "$prog" --fq -l 40 --seed 14 "$W/reads.fq.gz"
    ok "--fq reads a fastq" "$RC" "$(lasterr frag-fq)"
    eq "--fq keeps every read" 20 "$(grep -c '^@read' "$W/frag-fq.out")"
    eq "--fq trims to the requested length" "40," \
       "$(awk 'NR%4==2{print length($0)}' "$W/frag-fq.out" | sort -n -u | tr '\n' ',')"
    eq "--fq keeps sequence and quality the same length" 0 \
       "$(awk 'NR%4==2{s=length($0)} NR%4==0{if(length($0)!=s) bad++} END{print bad+0}' "$W/frag-fq.out")"

    # --trim5p drops bases off the 5' end of the read and then takes the
    # requested length from there, so the read stays -l long
    run frag-trim "$prog" --fq -l 40 --trim5p 5 --seed 14 "$W/reads.fq.gz"
    ok "--trim5p runs" "$RC" "$(lasterr frag-trim)"
    eq "--trim5p keeps the reads at the requested length" "40," \
       "$(awk 'NR%4==2{print length($0)}' "$W/frag-trim.out" | sort -n -u | tr '\n' ',')"
    eq "--trim5p 5 drops the first 5 bases of the read" 0 \
       "$(paste <(gzip -cd "$W/reads.fq.gz" | awk 'NR%4==2') \
		<(awk 'NR%4==2' "$W/frag-trim.out") \
	  | awk '{ if(substr($1,6,40)!=$2) bad++ } END{print bad+0}')"
}

#####################################################################
# deamSim: adds deamination to fragments
#####################################################################

# counts the substitutions between two fastas holding the same records in the
# same order, prints "sub count" per line, e.g. "C>T 42"
subst_profile() {
    paste <(fa_seqs "$1") <(fa_seqs "$2") | awk '{
	n=length($1); if(length($2)<n) n=length($2);
	for(i=1;i<=n;i++){
	    a=toupper(substr($1,i,1)); b=toupper(substr($2,i,1));
	    if(a!=b) c[a">"b]++;
	}
    } END{ for(k in c) print k, c[k] }' | sort
}

# the fraction of bases that differ between two fastas holding the same records,
# counting only the positions [from..to] of each record, 1 based
diff_rate_range() {
    paste <(fa_seqs "$1") <(fa_seqs "$2") | awk -v f="$3" -v t="$4" '{
	n=length($1); e=(t<n)?t:n;
	for(i=f;i<=e;i++){
	    tot++;
	    if(toupper(substr($1,i,1))!=toupper(substr($2,i,1))) d++;
	}
    } END{ printf "%.6f\n", (tot?d/tot:0) }'
}

# The groups downstream of fragSim work on its output. Make that output on
# demand so that --only deamSim is just as complete as a full run.
ensure_fragments() {
    [ -x "$SRCDIR/fragSim" ] || return 1
    [ -s "$W/frag35.fa" ] || \
	"$SRCDIR/fragSim" -n 200 -l 35 --seed 1 "$REF" > "$W/frag35.fa" 2>/dev/null
    [ -s "$W/frag.bam" ] || \
	"$SRCDIR/fragSim" -n 100 -l 30 --seed 6 -b "$W/frag.bam" "$REF" >/dev/null 2>&1
    return 0
}

# greater [description] [a] [b]  -- passes when a > b
greater() {
    if awk -v a="$2" -v b="$3" 'BEGIN{exit !(a>b)}'; then pass "$1"
    else fail "$1" "expected $2 to be greater than $3"; fi
}

# close_to [description] [a] [b] [tol]  -- passes when |a-b| <= tol
close_to() {
    if awk -v a="$2" -v b="$3" -v t="$4" 'BEGIN{d=a-b; if(d<0)d=-d; exit !(d<=t)}'; then
	pass "$1"
    else
	fail "$1" "expected $2 to be within $4 of $3"
    fi
}

# the C>T rate at one position of the molecule, 1 based, over the reference Cs
ct_rate_at() {
    paste <(fa_seqs "$1") <(fa_seqs "$2") | awk -v p="$3" '{
	a=toupper(substr($1,p,1)); b=toupper(substr($2,p,1));
	if(a=="C"){ tot++; if(b=="T") d++ }
    } END{ printf "%.4f\n", (tot?d/tot:0) }'
}

test_deamSim() {
    group "deamSim"
    local prog="$SRCDIR/deamSim"
    [ -x "$prog" ] || { skip "deamSim" "not built"; return; }
    ensure_fragments

    local nin
    nin=$(fa_count "$W/frag35.fa")

    # --- no damage at all --------------------------------------------
    run deam-none "$prog" -damage 0,0,0,0 --seed 21 "$W/frag35.fa"
    ok "-damage 0,0,0,0 runs" "$RC" "$(lasterr deam-none)"
    eq "-damage 0,0,0,0 leaves the fragments untouched" "" \
       "$(subst_profile "$W/frag35.fa" "$W/deam-none.out")"

    # --- the Briggs model ---------------------------------------------
    run deam-briggs "$prog" -damage 0.03,0.4,0.01,0.7 --seed 22 "$W/frag35.fa"
    ok "-damage runs the Briggs model" "$RC" "$(lasterr deam-briggs)"
    eq "-damage keeps every fragment" "$nin" "$(fa_count "$W/deam-briggs.out")"
    eq "-damage does not change any fragment length" "35," "$(fa_lenset "$W/deam-briggs.out")"
    eq "-damage only deaminates, i.e. C>T and G>A" "" \
       "$(subst_profile "$W/frag35.fa" "$W/deam-briggs.out" | awk '$1!="C>T" && $1!="G>A"')"
    ne "-damage actually introduces substitutions" "" \
       "$(subst_profile "$W/frag35.fa" "$W/deam-briggs.out")"

    run deam-briggs2 "$prog" -damage 0.03,0.4,0.01,0.7 --seed 22 "$W/frag35.fa"
    if cmp -s "$W/deam-briggs.out" "$W/deam-briggs2.out"; then
	pass "the same --seed gives the same deamination"
    else
	fail "the same --seed gives the same deamination"
    fi
    run deam-briggs3 "$prog" -damage 0.03,0.4,0.01,0.7 --seed 23 "$W/frag35.fa"
    if cmp -s "$W/deam-briggs.out" "$W/deam-briggs3.out"; then
	fail "a different --seed gives a different deamination"
    else
	pass "a different --seed gives a different deamination"
    fi

    # --- the built in matrices ----------------------------------------
    run deam-single "$prog" -mat single --seed 24 "$W/frag35.fa"
    ok "-mat single runs" "$RC" "$(lasterr deam-single)"
    eq "-mat single keeps every fragment" "$nin" "$(fa_count "$W/deam-single.out")"

    run deam-double "$prog" -mat double --seed 25 "$W/frag35.fa"
    ok "-mat double runs" "$RC" "$(lasterr deam-double)"
    eq "-mat double keeps every fragment" "$nin" "$(fa_count "$W/deam-double.out")"

    eq "-mat only deaminates, i.e. C>T and G>A" "" \
       "$(subst_profile "$W/frag35.fa" "$W/deam-double.out" | awk '$1!="C>T" && $1!="G>A"')"

    # the point of the whole thing: damage must pile up at the ends of the
    # molecule and thin out in the middle.  The built in matrices are empirical
    # so both C>T and G>A occur at both ends, only the rate carries the signal,
    # which needs more than a couple of hundred fragments to come out cleanly.
    "$SRCDIR/fragSim" -n 5000 -l 60 --seed 33 "$REF" > "$W/frag60.fa" 2>/dev/null
    local mid end3 end5 mat
    for mat in single double; do
	run "deam-rate-$mat" "$prog" -mat "$mat" --seed 34 "$W/frag60.fa"
	ok "-mat $mat runs on 5000 fragments" "$RC" "$(lasterr "deam-rate-$mat")"
	end5=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-$mat.out" 1 3)
	end3=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-$mat.out" 58 60)
	mid=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-$mat.out" 25 36)
	greater "-mat $mat damages the 5' end more than the middle" "$end5" "$mid"
	greater "-mat $mat damages the 3' end more than the middle" "$end3" "$mid"
    done

    run deam-rate-briggs "$prog" -damage 0.03,0.4,0.01,0.7 --seed 35 "$W/frag60.fa"
    ok "-damage runs on 5000 fragments" "$RC" "$(lasterr deam-rate-briggs)"
    end5=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-briggs.out" 1 3)
    end3=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-briggs.out" 58 60)
    mid=$(diff_rate_range "$W/frag60.fa" "$W/deam-rate-briggs.out" 25 36)
    greater "-damage puts more damage on the 5' end than in the middle" "$end5" "$mid"
    greater "-damage puts more damage on the 3' end than in the middle" "$end3" "$mid"

    # --- the Briggs model reproduces the rates of the paper -------------
    # Fed the maximum likelihood estimates of Briggs et al. 2007 (table 1), the
    # model has to put 0.5*(1-l)*s = 0.218 of C>T on the 5' most base, plus a
    # little of d for the half of the molecules whose 5' end was blunted. The
    # 0.5 is there because an overhang is as likely to extend the 3' strand, in
    # which case the blunt-end repair removes it. Dropping it doubles the rate,
    # which is what -damagelegacy reproduces.
    "$SRCDIR/fragSim" -n 20000 -l 60 --seed 37 "$REF" > "$W/frag60b.fa" 2>/dev/null
    local briggsmle="0.024,0.36,0.0097,0.68" ctnew ctold
    run deam-mle "$prog" -damage "$briggsmle" --seed 38 "$W/frag60b.fa"
    ok "-damage runs with the estimates of Briggs et al." "$RC" "$(lasterr deam-mle)"
    ctnew=$(ct_rate_at "$W/frag60b.fa" "$W/deam-mle.out" 1)
    close_to "-damage matches the Briggs et al. 5' C>T rate" "$ctnew" 0.224 0.04

    run deam-legacy "$prog" -damagelegacy "$briggsmle" --seed 38 "$W/frag60b.fa"
    ok "-damagelegacy runs" "$RC" "$(lasterr deam-legacy)"
    eq "-damagelegacy keeps every fragment" "$(fa_count "$W/frag60b.fa")" \
       "$(fa_count "$W/deam-legacy.out")"
    eq "-damagelegacy only deaminates" "" \
       "$(subst_profile "$W/frag60b.fa" "$W/deam-legacy.out" | awk '$1!="C>T" && $1!="G>A"')"
    ctold=$(ct_rate_at "$W/frag60b.fa" "$W/deam-legacy.out" 1)
    close_to "-damagelegacy reproduces the old 5' C>T rate" "$ctold" 0.438 0.04
    greater "-damagelegacy damages the 5' end more than -damage" "$ctold" "$ctnew"

    # a stronger single strand deamination probability must give more damage
    run deam-weak   "$prog" -damage 0.03,0.4,0.01,0.1 --seed 36 "$W/frag60.fa"
    run deam-strong "$prog" -damage 0.03,0.4,0.01,0.9 --seed 36 "$W/frag60.fa"
    greater "a higher single strand deamination rate gives more substitutions" \
	    "$(diff_rate_range "$W/frag60.fa" "$W/deam-strong.out" 1 60)" \
	    "$(diff_rate_range "$W/frag60.fa" "$W/deam-weak.out" 1 60)"

    # --- matrix files -------------------------------------------------
    if [ -f "$SRCDIR/matrices/single-5.dat" ]; then
	run deam-matfile "$prog" -matfile "$SRCDIR/matrices/single-" --seed 26 "$W/frag35.fa"
	ok "-matfile reads src/matrices" "$RC" "$(lasterr deam-matfile)"
	eq "-matfile keeps every fragment" "$nin" "$(fa_count "$W/deam-matfile.out")"
    else
	skip "-matfile reads src/matrices" "no matrices shipped"
    fi

    # --- a mapDamage misincorporation file -----------------------------
    if [ -f "$MAPDAMAGE" ]; then
	run deam-md "$prog" -mapdamage "$MAPDAMAGE" double --seed 27 "$W/frag35.fa"
	ok "-mapdamage double runs" "$RC" "$(lasterr deam-md)"
	eq "-mapdamage keeps every fragment" "$nin" "$(fa_count "$W/deam-md.out")"
	eq "-mapdamage only deaminates" "" \
	   "$(subst_profile "$W/frag35.fa" "$W/deam-md.out" | awk '$1!="C>T" && $1!="G>A"')"

	run deam-mds "$prog" -mapdamage "$MAPDAMAGE" single --seed 28 "$W/frag35.fa"
	ok "-mapdamage single runs" "$RC" "$(lasterr deam-mds)"
    else
	skip "-mapdamage" "no example file"
    fi

    # --- a .prof file, as produced by mapDamage2prof --------------------
    if [ -x "$SRCDIR/mapDamage2prof" ] && [ -f "$MAPDAMAGE" ]; then
	"$SRCDIR/mapDamage2prof" -double -5p "$W/p5p.prof" -3p "$W/p3p.prof" "$MAPDAMAGE" \
	    >/dev/null 2>&1
	run deam-prof "$prog" -profile "$W/p" --seed 29 "$W/frag35.fa"
	ok "-profile reads the output of mapDamage2prof" "$RC" "$(lasterr deam-prof)"
	eq "-profile keeps every fragment" "$nin" "$(fa_count "$W/deam-prof.out")"
	eq "-profile only deaminates" "" \
	   "$(subst_profile "$W/frag35.fa" "$W/deam-prof.out" | awk '$1!="C>T" && $1!="G>A"')"
    else
	skip "-profile" "mapDamage2prof or the example file is missing"
    fi

    # --- output formats -------------------------------------------------
    run deam-o "$prog" -damage 0.03,0.4,0.01,0.7 --seed 30 -o "$W/deam.fa.gz" "$W/frag35.fa"
    ok "-o writes a zipped fasta" "$RC" "$(lasterr deam-o)"
    if is_gzip "$W/deam.fa.gz"; then pass "-o output is gzipped"
    else fail "-o output is gzipped"; fi
    eq "-o keeps every fragment" "$nin" "$(fa_count "$W/deam.fa.gz")"

    if [ -s "$W/frag.bam" ]; then
	run deam-bam "$prog" -damage 0.03,0.4,0.01,0.7 --seed 31 -b "$W/deam.bam" "$W/frag.bam"
	ok "-b reads and writes a BAM" "$RC" "$(lasterr deam-bam)"
	if is_bam "$W/deam.bam"; then pass "-b output is a BAM file"
	else fail "-b output is a BAM file" "no BAM magic"; fi
    else
	skip "-b reads and writes a BAM" "fragSim produced no BAM"
    fi

    run deam-name "$prog" -damage 0.03,0.4,1.0,1.0 --seed 32 -name "$W/frag35.fa"
    ok "-name runs" "$RC" "$(lasterr deam-name)"
    ne "-name records the deaminated bases in the defline" 0 \
       "$(grep -c '^>.*DEAM' "$W/deam-name.out")"
}

#####################################################################
# adptSim: turns fragments into reads with adapters
#####################################################################

revcomp() {
    awk '{ s=""; for(i=length($0);i>0;i--) s=s substr($0,i,1); print s }' \
	| tr 'ACGTacgt' 'TGCAtgca'
}

test_adptSim() {
    group "adptSim"
    local prog="$SRCDIR/adptSim"
    [ -x "$prog" ] || { skip "adptSim" "not built"; return; }
    ensure_fragments

    local nin
    nin=$(fa_count "$W/frag35.fa")

    # --- paired end, zipped fasta ---------------------------------------
    run adpt-fr "$prog" -fr "$W/fwd.fa.gz" -rr "$W/rev.fa.gz" -l 50 "$W/frag35.fa"
    ok "-fr/-rr run" "$RC" "$(lasterr adpt-fr)"
    eq "-fr keeps every fragment" "$nin" "$(fa_count "$W/fwd.fa.gz")"
    eq "-rr keeps every fragment" "$nin" "$(fa_count "$W/rev.fa.gz")"
    eq "-l 50 gives forward reads of length 50" "50," "$(fa_lenset "$W/fwd.fa.gz")"
    eq "-l 50 gives reverse reads of length 50" "50," "$(fa_lenset "$W/rev.fa.gz")"

    # the read must start with the fragment and only then run into the adapter
    eq "the forward read starts with the fragment" 0 \
       "$(paste <(fa_seqs "$W/frag35.fa") <(fa_seqs "$W/fwd.fa.gz") \
	  | awk '{ if(substr($2,1,length($1))!=toupper($1)) bad++ } END{print bad+0}')"
    eq "the reverse read starts with the reverse complement of the fragment" 0 \
       "$(paste <(fa_seqs "$W/frag35.fa" | revcomp) <(fa_seqs "$W/rev.fa.gz") \
	  | awk '{ if(substr($2,1,length($1))!=toupper($1)) bad++ } END{print bad+0}')"

    # --- custom adapters -------------------------------------------------
    local ADPF="TTTTTTTTTTTTTTTTTTTT" ADPR="GGGGGGGGGGGGGGGGGGGG"
    run adpt-custom "$prog" -f "$ADPF" -s "$ADPR" \
	-fr "$W/fwd2.fa.gz" -rr "$W/rev2.fa.gz" -l 50 "$W/frag35.fa"
    ok "-f/-s set the adapters" "$RC" "$(lasterr adpt-custom)"
    eq "the forward adapter follows the fragment" 0 \
       "$(fa_seqs "$W/fwd2.fa.gz" | awk '{ if(substr($0,36)!="TTTTTTTTTTTTTTT") bad++ } END{print bad+0}')"
    eq "the reverse adapter follows the fragment" 0 \
       "$(fa_seqs "$W/rev2.fa.gz" | awk '{ if(substr($0,36)!="GGGGGGGGGGGGGGG") bad++ } END{print bad+0}')"

    # --- a read shorter than the fragment: no adapter, just a truncation ---
    run adpt-short "$prog" -fr "$W/fwd3.fa.gz" -rr "$W/rev3.fa.gz" -l 20 "$W/frag35.fa"
    ok "a read length below the fragment length runs" "$RC" "$(lasterr adpt-short)"
    eq "the fragment is truncated to the read length" "20," "$(fa_lenset "$W/fwd3.fa.gz")"
    eq "no adapter is added when the fragment is long enough" 0 \
       "$(paste <(fa_seqs "$W/frag35.fa") <(fa_seqs "$W/fwd3.fa.gz") \
	  | awk '{ if(substr(toupper($1),1,20)!=$2) bad++ } END{print bad+0}')"

    # --- --seed -----------------------------------------------------------
    # a read length well above fragment+adapter forces the random padding,
    # which is the only part of adptSim that draws random numbers
    run adpt-seed1 "$prog" --seed 8080 -arts "$W/adpt_seed1.fa" -l 150 "$W/frag35.fa"
    ok "--seed runs" "$RC" "$(lasterr adpt-seed1)"
    run adpt-seed2 "$prog" --seed 8080 -arts "$W/adpt_seed2.fa" -l 150 "$W/frag35.fa"
    eq "the same seed pads with the same bases" \
       "$(md5sum < "$W/adpt_seed1.fa")" "$(md5sum < "$W/adpt_seed2.fa")"
    run adpt-seed3 "$prog" --seed 9090 -arts "$W/adpt_seed3.fa" -l 150 "$W/frag35.fa"
    ne "a different seed pads differently" \
       "$(md5sum < "$W/adpt_seed1.fa")" "$(md5sum < "$W/adpt_seed3.fa")"

    # --- the ART flavours -------------------------------------------------
    run adpt-arts "$prog" -arts "$W/art_s.fa" -l 50 "$W/frag35.fa"
    ok "-arts writes single end ART input" "$RC" "$(lasterr adpt-arts)"
    eq "-arts keeps every fragment" "$nin" "$(fa_count "$W/art_s.fa")"
    eq "-arts gives reads of length 50" "50," "$(fa_lenset "$W/art_s.fa")"

    run adpt-artp "$prog" -artp "$W/art_p.fa" -l 50 "$W/frag35.fa"
    ok "-artp writes wrapped around paired end ART input" "$RC" "$(lasterr adpt-artp)"
    eq "-artp keeps every fragment" "$nin" "$(fa_count "$W/art_p.fa")"
    eq "-artp wraps the two mates into one record of twice the read length" "100," \
       "$(fa_lenset "$W/art_p.fa")"

    # a .gz destination is compressed in place, which is how gargammel.pl hands
    # the amplicons to the patched art without a separate gzip pass
    run adpt-artpgz "$prog" -artp "$W/art_p.fa.gz" -l 50 --seed 71 "$W/frag35.fa"
    ok "-artp accepts a .gz destination" "$RC" "$(lasterr adpt-artpgz)"
    if is_gzip "$W/art_p.fa.gz"; then
	pass "-artp writes a valid gzip stream to a .gz name"
    else
	fail "-artp writes a valid gzip stream to a .gz name" "not gzip"
    fi
    run adpt-artpplain "$prog" -artp "$W/art_p2.fa" -l 50 --seed 71 "$W/frag35.fa"
    eq "the gzipped amplicons hold exactly what the plain ones do" \
       "$(md5sum < "$W/art_p2.fa")" "$(gzip -cd "$W/art_p.fa.gz" | md5sum)"

    run adpt-artsgz "$prog" -arts "$W/art_s.fa.gz" -l 50 "$W/frag35.fa"
    ok "-arts accepts a .gz destination" "$RC" "$(lasterr adpt-artsgz)"
    eq "-arts keeps every fragment when gzipped" "$nin" \
       "$(gzip -cd "$W/art_s.fa.gz" | grep -c '^>')"

    # --- BAM --------------------------------------------------------------
    if [ -s "$W/frag.bam" ]; then
	run adpt-bs "$prog" -bs "$W/adpt_s.bam" -l 50 "$W/frag.bam"
	ok "-bs writes a single end BAM" "$RC" "$(lasterr adpt-bs)"
	if is_bam "$W/adpt_s.bam"; then pass "-bs output is a BAM file"
	else fail "-bs output is a BAM file" "no BAM magic"; fi

	run adpt-bp "$prog" -bp "$W/adpt_p.bam" -l 50 "$W/frag.bam"
	ok "-bp writes a paired end BAM" "$RC" "$(lasterr adpt-bp)"
	if is_bam "$W/adpt_p.bam"; then pass "-bp output is a BAM file"
	else fail "-bp output is a BAM file" "no BAM magic"; fi

	if command -v samtools >/dev/null 2>&1; then
	    eq "-bp writes two records per fragment" \
	       "$(( $(samtools view -c "$W/adpt_s.bam" 2>/dev/null) * 2 ))" \
	       "$(samtools view -c "$W/adpt_p.bam" 2>/dev/null)"
	else
	    skip "-bp writes two records per fragment" "no samtools"
	fi
    else
	skip "-bs/-bp" "fragSim produced no BAM"
    fi

    # --- tagging -----------------------------------------------------------
    run adpt-tag "$prog" -tag _MYTAG -fr "$W/fwd4.fa.gz" -rr "$W/rev4.fa.gz" -l 50 "$W/frag35.fa"
    ok "-tag runs" "$RC" "$(lasterr adpt-tag)"
    eq "-tag appends the tag to every defline" "$nin" \
       "$(fa_cat "$W/fwd4.fa.gz" | grep -c '^>.*_MYTAG$')"
}

#####################################################################
# mapDamage2prof: mapDamage misincorporation file -> .prof
#####################################################################

# checks that a .prof file looks the way deamSim expects it to
check_prof() {
    local file="$1" label="$2"
    if [ ! -s "$file" ]; then fail "$label is written"; return 1; fi
    pass "$label is written"

    eq "$label has the 12 substitution header" \
       "A>C	A>G	A>T	C>A	C>G	C>T	G>A	G>C	G>T	T>A	T>C	T>G" \
       "$(head -1 "$file")"

    ne "$label has at least one position" 0 "$(( $(wc -l < "$file") - 1 ))"

    eq "$label has 12 columns on every row" 0 \
       "$(tail -n +2 "$file" | awk -F'\t' 'NF!=12{bad++} END{print bad+0}')"

    eq "$label holds probabilities between 0 and 1" 0 \
       "$(tail -n +2 "$file" | awk -F'\t' '{
	      for(i=1;i<=NF;i++){ if($i+0<0 || $i+0>1) bad++ }
	  } END{print bad+0}')"
    return 0
}

# is column [n] of the first position of a .prof clearly above zero?
prof_nonzero() {
    awk -F'\t' -v c="$2" 'NR==2{print ($c+0 > 0.001)?"yes":"no"}' "$1"
}

# how many cells outside the C>T and G>A columns are not zero? deamSim is only
# ever handed deamination, everything else in a .prof has to be zeroed out
prof_other_than_deamination() {
    awk -F'\t' 'FNR>1{
	for(i=1;i<=NF;i++){ if(i!=6 && i!=7 && $i+0!=0) bad++ }
    } END{print bad+0}' "$@"
}

test_mapDamage2prof() {
    group "mapDamage2prof"
    local prog="$SRCDIR/mapDamage2prof"
    [ -x "$prog" ] || { skip "mapDamage2prof" "not built"; return; }
    [ -f "$MAPDAMAGE" ] || { skip "mapDamage2prof" "no example file"; return; }

    run md-double "$prog" -double -5p "$W/md5p.prof" -3p "$W/md3p.prof" "$MAPDAMAGE"
    ok "-double runs on the LaBrana example" "$RC" "$(lasterr md-double)"
    check_prof "$W/md5p.prof" "the -double 5' profile"
    check_prof "$W/md3p.prof" "the -double 3' profile"

    # column 6 is C>T and column 7 is G>A.  The 5' end always reports C>T only,
    # what tells the three modes apart is the 3' end.
    eq "-double reports C>T at the first 5' position" "yes" "$(prof_nonzero "$W/md5p.prof" 6)"
    eq "-double leaves G>A out of the 5' profile" "no"  "$(prof_nonzero "$W/md5p.prof" 7)"
    eq "-double reports G>A at the first 3' position" "yes" "$(prof_nonzero "$W/md3p.prof" 7)"
    eq "-double leaves C>T out of the 3' profile" "no"  "$(prof_nonzero "$W/md3p.prof" 6)"
    eq "-double zeroes every substitution that is not deamination" 0 \
       "$(prof_other_than_deamination "$W/md5p.prof" "$W/md3p.prof")"

    run md-single "$prog" -single -5p "$W/ms5p.prof" -3p "$W/ms3p.prof" "$MAPDAMAGE"
    ok "-single runs" "$RC" "$(lasterr md-single)"
    check_prof "$W/ms5p.prof" "the -single 5' profile"
    check_prof "$W/ms3p.prof" "the -single 3' profile"
    # a single stranded library carries C>T at both ends
    eq "-single reports C>T at the first 3' position" "yes" "$(prof_nonzero "$W/ms3p.prof" 6)"
    eq "-single leaves G>A out of the 3' profile" "no"  "$(prof_nonzero "$W/ms3p.prof" 7)"

    run md-both "$prog" -both -5p "$W/mb5p.prof" -3p "$W/mb3p.prof" "$MAPDAMAGE"
    ok "-both runs" "$RC" "$(lasterr md-both)"
    check_prof "$W/mb5p.prof" "the -both 5' profile"
    check_prof "$W/mb3p.prof" "the -both 3' profile"
    eq "-both reports C>T at the 3' end" "yes" "$(prof_nonzero "$W/mb3p.prof" 6)"
    eq "-both reports G>A at the 3' end too" "yes" "$(prof_nonzero "$W/mb3p.prof" 7)"

    # the deamination rate has to decay away from the end of the molecule
    greater "the C>T rate decays along the 5' end" \
	    "$(awk -F'\t' 'NR==2{print $6}' "$W/md5p.prof")" \
	    "$(awk -F'\t' 'NR==6{print $6}' "$W/md5p.prof")"
    greater "the G>A rate decays along the 3' end" \
	    "$(awk -F'\t' 'NR==2{print $7}' "$W/md3p.prof")" \
	    "$(awk -F'\t' 'NR==6{print $7}' "$W/md3p.prof")"

    run md-h "$prog" -h -double -5p "$W/mh5p.prof" -3p "$W/mh3p.prof" "$MAPDAMAGE"
    ok "-h runs" "$RC" "$(lasterr md-h)"
    eq "-h adds a pos column to the header" "pos" \
       "$(head -1 "$W/mh5p.prof" | cut -f1)"

    if [ -f "$MAPDAMAGE2" ]; then
	run md-ust "$prog" -double -5p "$W/mu5p.prof" -3p "$W/mu3p.prof" "$MAPDAMAGE2"
	ok "-double runs on the Ust Ishim example" "$RC" "$(lasterr md-ust)"
	check_prof "$W/mu5p.prof" "the Ust Ishim 5' profile"
    else
	skip "the Ust Ishim example" "no example file"
    fi

    run md-missing "$prog" -double -5p "$W/x.prof" -3p "$W/y.prof" "$W/does-not-exist.txt"
    ne "a missing input file is refused" 0 "$RC"
}

#####################################################################
# damage_patterns2prof: damage-patterns matrices -> .prof
#####################################################################

test_damage_patterns2prof() {
    group "damage_patterns2prof"
    local prog="$SRCDIR/damage_patterns2prof"
    [ -x "$prog" ] || { skip "damage_patterns2prof" "not built"; return; }

    run dp-double "$prog" -double -5p "$W/dp5p.prof" -3p "$W/dp3p.prof" \
	"$W/dp-5p.dat" "$W/dp-3p.dat"
    ok "-double runs" "$RC" "$(lasterr dp-double)"
    check_prof "$W/dp5p.prof" "the -double 5' profile"
    check_prof "$W/dp3p.prof" "the -double 3' profile"

    eq "the number of positions matches the input matrix" \
       "$(( $(wc -l < "$W/dp-5p.dat") - 1 ))" \
       "$(( $(wc -l < "$W/dp5p.prof") - 1 ))"

    # the fixture puts C>T at the 5' end and G>A at the 3' end
    eq "the 5' profile picks up C>T at the end of the molecule" "yes" \
       "$(prof_nonzero "$W/dp5p.prof" 6)"
    eq "the 3' profile picks up G>A at the end of the molecule" "yes" \
       "$(prof_nonzero "$W/dp3p.prof" 7)"

    # the 5' matrix is copied straight through, position for position
    eq "the 5' profile keeps the order of the input matrix" 0 \
       "$(paste <(tail -n +2 "$W/dp5p.prof" | cut -f6) \
		<(tail -n +2 "$W/dp-5p.dat" | cut -f7 | awk '{print $1}') \
	  | awk '{ d=$1-$2; if(d<0) d=-d; if(d>1e-6) bad++ } END{print bad+0}')"

    # damage-patterns writes the 3' matrix the other way round, so the tool has
    # to flip it before deamSim can read it
    eq "the 3' profile is flipped so row 1 is the base next to the 3' end" 0 \
       "$(paste <(tail -n +2 "$W/dp3p.prof" | cut -f7) \
		<(tail -n +2 "$W/dp-3p.dat" | cut -f8 | awk '{print $1}' | tac) \
	  | awk '{ d=$1-$2; if(d<0) d=-d; if(d>1e-6) bad++ } END{print bad+0}')"

    run dp-both "$prog" -both -5p "$W/dpb5p.prof" -3p "$W/dpb3p.prof" \
	"$W/dp-5p.dat" "$W/dp-3p.dat"
    ok "-both runs" "$RC" "$(lasterr dp-both)"
    check_prof "$W/dpb5p.prof" "the -both 5' profile"

    run dp-single "$prog" -single -5p "$W/dps5p.prof" -3p "$W/dps3p.prof" \
	"$W/dp-5p.dat" "$W/dp-3p.dat"
    ok "-single runs" "$RC" "$(lasterr dp-single)"
    check_prof "$W/dps5p.prof" "the -single 5' profile"

    # unlike mapDamage2prof, this tool passes the whole matrix through and
    # -single/-double/-both make no difference to what it writes
    if cmp -s "$W/dp5p.prof" "$W/dps5p.prof" && cmp -s "$W/dp5p.prof" "$W/dpb5p.prof" \
	    && cmp -s "$W/dp3p.prof" "$W/dps3p.prof" && cmp -s "$W/dp3p.prof" "$W/dpb3p.prof"; then
	pass "-single, -double and -both write the same profile"
    else
	fail "-single, -double and -both write the same profile"
    fi

    # a header that is not the one damage-patterns writes must be rejected
    printf 'not\ta\theader\n0\t1\t2\n' > "$W/bad.dat"
    run dp-bad "$prog" -5p "$W/x.prof" -3p "$W/y.prof" "$W/bad.dat" "$W/bad.dat"
    ne "a malformed matrix is refused" 0 "$RC"

    # the output must be readable by deamSim
    ensure_fragments
    if [ -x "$SRCDIR/deamSim" ] && [ -s "$W/frag35.fa" ]; then
	cp "$W/dp5p.prof" "$W/dpprof5p.prof"
	cp "$W/dp3p.prof" "$W/dpprof3p.prof"
	run dp-deam "$SRCDIR/deamSim" -profile "$W/dpprof" --seed 41 "$W/frag35.fa"
	ok "deamSim reads the resulting profile" "$RC" "$(lasterr dp-deam)"
	ne "the resulting profile deaminates something" "" \
	   "$(subst_profile "$W/frag35.fa" "$W/dp-deam.out")"
    else
	skip "deamSim reads the resulting profile" "deamSim is missing"
    fi
}

#####################################################################
# art_illumina: the patched ART (see patches/art_illumina_gargammel.patch)
#####################################################################

test_art() {
    group "art_illumina"
    local prog="$GARGDIR/art_src_MountRainier/art_illumina"
    [ -x "$prog" ] || { skip "art_illumina" "not built, run 'make art'"; return; }

    # amplicons the way adptSim hands them to art: fragment + adapter + fragment
    local AMP="$W/art_amp.fa"
    make_fasta "$W/art_src.fa" ampchr 30000 77
    awk 'BEGIN{n=0} !/^>/{s=s $0} END{
	for(i=1;i+150<=length(s) && n<300;i+=150){ n++; printf ">amp%d\n%s\n", n, substr(s,i,150) }
    }' "$W/art_src.fa" > "$AMP"
    gzip -cf "$AMP" > "$AMP.gz"

    local A="-ss HS25 -amp -na -p -l 75 -c 1"

    # --- reproducibility -------------------------------------------------
    run art-s1 $prog $A -i "$AMP" -rs 4242 -o "$W/art_s1"
    ok "a fixed seed run completes" "$RC" "$(lasterr art-s1)"
    run art-s2 $prog $A -i "$AMP" -rs 4242 -o "$W/art_s2"
    eq "the same seed gives the same first reads" \
       "$(md5sum < "$W/art_s11.fq")" "$(md5sum < "$W/art_s21.fq")"
    eq "the same seed gives the same second reads" \
       "$(md5sum < "$W/art_s12.fq")" "$(md5sum < "$W/art_s22.fq")"
    run art-s3 $prog $A -i "$AMP" -rs 777 -o "$W/art_s3"
    ne "a different seed gives different reads" \
       "$(md5sum < "$W/art_s11.fq")" "$(md5sum < "$W/art_s31.fq")"

    local REFMD5_1 REFMD5_2
    REFMD5_1=$(md5sum < "$W/art_s11.fq")
    REFMD5_2=$(md5sum < "$W/art_s12.fq")

    # --- gzip ------------------------------------------------------------
    run art-gzin $prog $A -i "$AMP.gz" -rs 4242 -o "$W/art_gzin"
    ok "a gzipped reference is read" "$RC" "$(lasterr art-gzin)"
    eq "a gzipped reference gives the same reads" "$REFMD5_1" "$(md5sum < "$W/art_gzin1.fq")"

    run art-gzout $prog $A -i "$AMP" -rs 4242 -gz -o "$W/art_gzout"
    ok "-gz completes" "$RC" "$(lasterr art-gzout)"
    if is_gzip "$W/art_gzout1.fq.gz"; then
	pass "-gz writes a valid gzip stream"
	eq "-gz holds the same reads" "$REFMD5_1" "$(gzip -cd "$W/art_gzout1.fq.gz" | md5sum)"
    else
	fail "-gz writes a valid gzip stream" "no $W/art_gzout1.fq.gz"
    fi

    run art-fqgz $prog $A -i "$AMP" -rs 4242 --fq1 "$W/art_x1.fq.gz" --fq2 "$W/art_x2.fq.gz"
    if is_gzip "$W/art_x1.fq.gz"; then
	pass "a .gz destination is compressed without -gz"
    else
	fail "a .gz destination is compressed without -gz" "$(lasterr art-fqgz)"
    fi

    # --- pipes -----------------------------------------------------------
    cat "$AMP" | $prog $A -i - -rs 4242 -o "$W/art_stdin" >"$W/art-stdin.out" 2>"$W/art-stdin.err"
    ok "the reference is read from stdin" "$?" "$(lasterr art-stdin)"
    eq "reading from stdin gives the same reads" "$REFMD5_1" "$(md5sum < "$W/art_stdin1.fq")"

    gzip -cd "$AMP.gz" | $prog $A -i /dev/stdin -rs 4242 -o "$W/art_devstdin" \
	>/dev/null 2>"$W/art-devstdin.err"
    eq "/dev/stdin works too" "$REFMD5_1" "$(md5sum < "$W/art_devstdin1.fq")"

    eq "--fq1 - writes the first reads to stdout" "$REFMD5_1" \
       "$($prog $A -i "$AMP" -rs 4242 --fq1 - --fq2 "$W/art_p2.fq" 2>/dev/null | md5sum)"
    eq "the mate written alongside stdout is unchanged" "$REFMD5_2" \
       "$(md5sum < "$W/art_p2.fq")"
    eq "fd:N names a descriptor" "$REFMD5_1" \
       "$($prog $A -i "$AMP" -rs 4242 --fq1 fd:1 --fq2 "$W/art_f2.fq" 2>/dev/null | md5sum)"

    # the run summary must not end up in the read stream
    eq "the summary stays off stdout when reads go there" "@" \
       "$($prog $A -i "$AMP" -rs 4242 --fq1 - --fq2 "$W/art_b2.fq" 2>/dev/null | head -c 1)"

    # a whole pipeline, nothing touching the disk in between
    eq "gzipped stdin to gzipped stdout" "$REFMD5_1" \
       "$(gzip -cd "$AMP.gz" | $prog $A -i - -rs 4242 --fq1 - --fq2 "$W/art_q2.fq" 2>/dev/null \
	  | gzip | gzip -cd | md5sum)"

    # --- single end ------------------------------------------------------
    run art-se $prog -ss HS25 -amp -na -l 75 -c 1 -i "$AMP" -rs 4242 -o "$W/art_se"
    ok "a single end amplicon run completes" "$RC" "$(lasterr art-se)"
    eq "-o - sends single end reads to stdout" \
       "$(md5sum < "$W/art_se.fq")" \
       "$($prog -ss HS25 -amp -na -l 75 -c 1 -i "$AMP" -rs 4242 -o - 2>/dev/null | md5sum)"

    # --- ALN/SAM still work ----------------------------------------------
    run art-sam $prog -ss HS25 -i "$W/art_src.fa" -l 75 -f 1 -rs 4242 -sam -o "$W/art_sam"
    ok "a SAM run completes" "$RC" "$(lasterr art-sam)"
    if [ -s "$W/art_sam.sam" ] && [ -s "$W/art_sam.aln" ]; then
	pass "SAM and ALN files are written"
	eq "the SAM header lists the reference" 1 \
	   "$(grep -c '^@SQ' "$W/art_sam.sam")"
    else
	fail "SAM and ALN files are written" "missing in $W"
    fi
    # reading from a pipe cannot produce @SQ lines, and that must be said
    # rather than silently producing a headerless file
    cat "$W/art_src.fa" | $prog -ss HS25 -i - -l 75 -f 1 -rs 4242 -sam -o "$W/art_pipesam" \
	>"$W/art-pipesam.out" 2>"$W/art-pipesam.err"
    if [ $? -ne 0 ] && grep -qi 'pipe' "$W/art-pipesam.err"; then
	pass "a SAM run off a pipe is refused with a clear message"
    else
	fail "a SAM run off a pipe is refused with a clear message"
    fi

    # --- indels ----------------------------------------------------------
    # The stock set_rate() built its table from P(X>i) starting at i=1, so
    # placing one indel was gated on the probability of needing two and the
    # realized rate came out ~250x below -ir/-dr. At the defaults roughly 1.5%
    # of 75bp reads should carry one; before the fix it was 0.003%.
    run art-indel $prog -ss HS25 -i "$W/art_src.fa" -l 75 -f 4 -rs 4242 -o "$W/art_indel"
    ok "a run with default indel rates completes" "$RC" "$(lasterr art-indel)"
    local ind
    ind=$(awk '/^>/{ if(NR>1 && gap) n++; gap=0; t++; next }
	       { if(index($0,"-")) gap=1 }
	       END{ if(gap) n++; printf "%.3f", (t? n*100/t : 0) }' "$W/art_indel.aln")
    if awk -v x="$ind" 'BEGIN{exit !(x>0.7 && x<2.5)}'; then
	pass "indels appear at about the rate -ir/-dr ask for ($ind% of reads)"
    else
	fail "indels appear at about the rate -ir/-dr ask for" \
	     "got $ind% of reads, expected ~1.5% (0.003% means the set_rate fix was lost)"
    fi

    # and zero rates must still mean zero, so that -ir/-dr 0 reproduces the
    # substitution-only reads earlier versions produced
    run art-noindel $prog -ss HS25 -i "$W/art_src.fa" -l 75 -f 4 -rs 4242 \
	-ir 0 -dr 0 -ir2 0 -dr2 0 -o "$W/art_noind"
    ok "indels can be switched off" "$RC" "$(lasterr art-noindel)"
    # only the two sequence lines under each header may hold a gap; the header
    # itself carries the strand, which is written as + or -
    eq "-ir 0 -dr 0 puts no indel in any read" "0" \
       "$(awk '/^>/{n=2;next} n>0{ if(index($0,"-")) g++; n-- } END{print g+0}' "$W/art_noind.aln")"
}

#####################################################################
# seqSim: adptSim + art_illumina in one program (src/seqSim.cpp)
#####################################################################

# the reads of a fastq, one per line
fq_seqs()  { fa_cat "$1" | awk 'NR%4==2'; }
fq_quals() { fa_cat "$1" | awk 'NR%4==0'; }
fq_count() { fa_cat "$1" | awk 'END{print NR/4}'; }
fq_lenset() { fq_seqs "$1" | awk '{print length($0)}' | sort -n -u | tr '\n' ',' ; }
# md5 of the content, compressed or not
c_md5() { fa_cat "$1" | md5sum | cut -c1-32; }

SS_ADF="AGATCGGAAGAGCACACGTCTGAACTCCAGTCACCGATTCGATCTCGTATGCCGTCTTCTGCTTG"
SS_ADR="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATTT"

# fragments of 20 to 119bp, cut from the reference so that most of them are
# shorter than a 75bp read and run into the adapter
ensure_ss_fragments() {
    [ -s "$W/ss_frag.fa" ] && return 0
    awk '!/^>/{s=s $0} END{
	x=7; p=1;
	for(n=1;n<=2000;n++){
	    x=(16807*x)%2147483647; len=20+x%100;
	    if(p+len>length(s)) p=1;
	    printf ">ssf%d\n%s\n", n, substr(s,p,len); p+=len+3;
	}
    }' "$REF" > "$W/ss_frag.fa"
    gzip -c "$W/ss_frag.fa" > "$W/ss_frag.fa.gz"
}

# the error-free templates of read 1 and read 2: fragment, then adapter, cut
# to [len] (all the fragments here are long enough to need no padding)
ss_templates() {
    local len="$1"
    fa_seqs "$W/ss_frag.fa" | awk -v a="$SS_ADF" -v l="$len" '{print substr(toupper($0) a,1,l)}' > "$W/ss_t1.txt"
    fa_seqs "$W/ss_frag.fa" | revcomp | awk -v a="$SS_ADR" -v l="$len" '{print substr(toupper($0) a,1,l)}' > "$W/ss_t2.txt"
}

# how many reads differ from their template
ss_ndiff() { paste "$1" <(fq_seqs "$2") | awk '$1!=$2{d++} END{print d+0}'; }

test_seqSim() {
    group "seqSim"
    local prog="$SRCDIR/seqSim"
    [ -x "$prog" ] || { skip "seqSim" "not built, run 'make -C src seqSim'"; return; }
    ensure_ss_fragments
    local FR="$W/ss_frag.fa"

    # --- usage and the embedded profiles --------------------------------
    run ss-noarg "$prog"
    eq "seqSim with no argument exits 1" 1 "$RC"
    run ss-help "$prog" --help
    ok "seqSim --help exits 0" "$RC"
    if grep -q 'Weichun Huang' "$W/ss-help.out" && grep -q 'Bioinformatics 28' "$W/ss-help.out"; then
	pass "--help credits ART and cites it"
    else
	fail "--help credits ART and cites it"
    fi
    run ss-profiles "$prog" --profiles
    eq "--profiles lists the 19 built-in profiles (14 of art_illumina -ss, 5 measured with seqProf)" 19 "$(wc -l < "$W/ss-profiles.out" | tr -d ' ')"
    eq "--profiles covers the 16 sequencing systems" \
       "AVTI,BGI5,G400,GA1,GA2,HS10,HS20,HS25,HSXn,HSXt,MSv1,MSv3,MinS,NOV6,NOVX,NS50," \
       "$(cut -f1 "$W/ss-profiles.out" | LC_ALL=C sort -u | tr '\n' ',')"
    local bad=0 nprof=0 p
    for p in $(cut -f4-6 "$W/ss-profiles.out" | tr '\t' '\n' | grep -v '^-$' | sort -u); do
	nprof=$((nprof+1))
	cmp -s <("$prog" --dumpprofile "$p") "$SRCDIR/seqsim_profiles/$p.txt" || bad=$((bad+1))
    done
    eq "the $nprof embedded profiles and error models are the ones in src/seqsim_profiles" 0 "$bad"
    eq "--profiles names an error model for NOV6, NOVX, AVTI, BGI5 and G400 only" \
       "AVTI:AVITIL150errmodel,BGI5:BGISEQ500L100errmodel,G400:DNBSEQG400L150errmodel,NOV6:NovaSeq6000L151errmodel,NOVX:NovaSeqXL150errmodel," \
       "$(awk -F'\t' 'NF!=6{print "bad:" $0; next} $6!="-"{print $1 ":" $6}' "$W/ss-profiles.out" | LC_ALL=C sort | tr '\n' ',')"

    # --- the systems profiled with seqProf: NOV6, NOVX, AVTI, BGI5, G400 ------
    # -ss X uses its built-in error model, and is the same as -1/-2 with its
    # files and --errmodel with its model; -ir/-dr... and --noindel set the
    # model's event rates.  With --art-errors, -ss X is art_illumina's model as
    # before: the same as -1/-2 with its files and its own indel rates, a rate
    # given on the command line, or --noindel, replacing the system's.
    local sy len pr1 pr2 pm rates
    for sy in NOV6:151:NovaSeq6000L151:6.25e-06,7.88e-06,8.04e-06,9.87e-06 \
	      NOVX:150:NovaSeqXL150:8.16e-06,8.82e-06,9.25e-06,1.03e-05 \
	      AVTI:150:AVITIL150:2.39e-06,2.02e-06,2.31e-06,1.77e-06 \
	      BGI5:100:BGISEQ500L100:6.37e-06,3.71e-06,4.32e-06,4.76e-06 \
	      G400:150:DNBSEQG400L150:1.73e-05,2.61e-05,2.48e-05,3.3e-05; do
	IFS=: read -r sy len pr1 rates <<< "$sy"
	pm="$SRCDIR/seqsim_profiles/${pr1}errmodel.txt"
	pr2="$SRCDIR/seqsim_profiles/${pr1}R2.txt"; pr1="$SRCDIR/seqsim_profiles/${pr1}R1.txt"
	local r1 r2 r3 r4
	IFS=, read -r r1 r2 r3 r4 <<< "$rates"
	# art_illumina's model
	run ss-sys-$sy "$prog" -ss $sy --art-errors -p -l $len --seed 21 -o "$W/ss_sys_$sy" "$FR"
	ok "-ss $sy --art-errors: a paired-end run at ${len}bp completes" "$RC" "$(lasterr ss-sys-$sy)"
	if grep -q "indel rates of $sy: -ir $r1 -dr $r2 -ir2 $r3 -dr2 $r4" "$W/ss-sys-$sy.err" && ! grep -q "error model" "$W/ss-sys-$sy.err"; then
	    pass "-ss $sy --art-errors: the summary gives the system's own indel rates, and no error model"
	else
	    fail "-ss $sy --art-errors: the summary gives the system's own indel rates, and no error model" "$(grep 'indel\|model' "$W/ss-sys-$sy.err")"
	fi
	"$prog" -q -1 "$pr1" -2 "$pr2" -ir $r1 -dr $r2 -ir2 $r3 -dr2 $r4 -p -l $len --seed 21 -o "$W/ss_sysf_$sy" "$FR" 2>/dev/null
	eq "-ss $sy --art-errors gives the reads of its profile files with its indel rates" \
	   "$(c_md5 "$W/ss_sysf_${sy}1.fq") $(c_md5 "$W/ss_sysf_${sy}2.fq")" "$(c_md5 "$W/ss_sys_${sy}1.fq") $(c_md5 "$W/ss_sys_${sy}2.fq")"
	"$prog" -q -ss $sy --art-errors -ir 0.001 -dr2 0 -p -l 100 --seed 22 -o "$W/ss_syso_$sy" "$FR" 2>/dev/null
	"$prog" -q -1 "$pr1" -2 "$pr2" -ir 0.001 -dr $r2 -ir2 $r3 -dr2 0 -p -l 100 --seed 22 -o "$W/ss_sysof_$sy" "$FR" 2>/dev/null
	eq "-ss $sy --art-errors: -ir and -dr2 given replace those two rates only" \
	   "$(c_md5 "$W/ss_sysof_${sy}1.fq") $(c_md5 "$W/ss_sysof_${sy}2.fq")" "$(c_md5 "$W/ss_syso_${sy}1.fq") $(c_md5 "$W/ss_syso_${sy}2.fq")"
	"$prog" -q -ss $sy --art-errors --noindel -l 75 --seed 23 -o "$W/ss_sysn_$sy" "$FR" 2>/dev/null
	"$prog" -q -1 "$pr1" -ir 0 -dr 0 -ir2 0 -dr2 0 -l 75 --seed 23 -o "$W/ss_sysnf_$sy" "$FR" 2>/dev/null
	eq "-ss $sy --art-errors --noindel has no indels, as the files with zero rates" "$(c_md5 "$W/ss_sysnf_$sy.fq")" "$(c_md5 "$W/ss_sysn_$sy.fq")"
	# the measured error model
	run ss-sysm-$sy "$prog" -ss $sy -p -l $len --seed 21 -o "$W/ss_sysm_$sy" "$FR"
	ok "-ss $sy: a paired-end run with its error model completes" "$RC" "$(lasterr ss-sysm-$sy)"
	if grep -q "error model of $sy (built-in): measured substitution types; insertions .*(first read) / measured substitution types; .*(second read)" "$W/ss-sysm-$sy.err" \
	   && ! grep -q "indel rates of" "$W/ss-sysm-$sy.err"; then
	    pass "-ss $sy: the summary names its built-in error model"
	else
	    fail "-ss $sy: the summary names its built-in error model" "$(grep 'indel\|model' "$W/ss-sysm-$sy.err")"
	fi
	ne "-ss $sy: the error model gives other reads than art_illumina's" "$(c_md5 "$W/ss_sys_${sy}1.fq")" "$(c_md5 "$W/ss_sysm_${sy}1.fq")"
	"$prog" -q -1 "$pr1" -2 "$pr2" --errmodel "$pm" -p -l $len --seed 21 -o "$W/ss_sysmf_$sy" "$FR" 2>/dev/null
	eq "-ss $sy gives the reads of its profile files with --errmodel and its model file" \
	   "$(c_md5 "$W/ss_sysmf_${sy}1.fq") $(c_md5 "$W/ss_sysmf_${sy}2.fq")" "$(c_md5 "$W/ss_sysm_${sy}1.fq") $(c_md5 "$W/ss_sysm_${sy}2.fq")"
	"$prog" -q -ss $sy -ir 0.001 -dr2 0 -p -l 100 --seed 22 -o "$W/ss_sysmo_$sy" "$FR" 2>/dev/null
	"$prog" -q -1 "$pr1" -2 "$pr2" --errmodel "$pm" -ir 0.001 -dr2 0 -p -l 100 --seed 22 -o "$W/ss_sysmof_$sy" "$FR" 2>/dev/null
	eq "-ss $sy: -ir and -dr2 set event rates of the model, as with the files" \
	   "$(c_md5 "$W/ss_sysmof_${sy}1.fq") $(c_md5 "$W/ss_sysmof_${sy}2.fq")" "$(c_md5 "$W/ss_sysmo_${sy}1.fq") $(c_md5 "$W/ss_sysmo_${sy}2.fq")"
	run ss-sys-long-$sy "$prog" -ss $sy -l $((len+1)) --seed 1 -o "$W/ss_sysl_$sy" "$FR"
	ne "-ss $sy refuses reads longer than its profile (${len}bp)" 0 "$RC"
    done
    run ss-art-rates "$prog" -ss HS25 -p -l 75 --seed 21 -o "$W/ss_artrates" "$FR"
    if grep -q "indel rates of\|error model" "$W/ss-art-rates.err"; then
	fail "the systems of art_illumina keep its default indel rates and its error model (no rates or model line)"
    else
	pass "the systems of art_illumina keep its default indel rates and its error model (no rates or model line)"
    fi
    "$prog" -q -ss HS25 --art-errors -p -l 75 --seed 21 -o "$W/ss_artrates2" "$FR" 2>/dev/null
    eq "--art-errors changes nothing for them" "$(c_md5 "$W/ss_artrates1.fq") $(c_md5 "$W/ss_artrates2.fq")" \
       "$(c_md5 "$W/ss_artrates21.fq") $(c_md5 "$W/ss_artrates22.fq")"

    # --- the build honors the flags of the environment (packaging) ------------
    if command -v make >/dev/null 2>&1 && [ -f "$SRCDIR/Makefile" ]; then
	local mk
	mk=$(env CPPFLAGS=-DGARG_CPPF CXXFLAGS=-DGARG_CXXF LDFLAGS=-Wl,-O1,--garg-ldf \
	     make -s -n -B -C "$SRCDIR" seqSim 2>/dev/null)
	eq "make seqSim passes CPPFLAGS and CXXFLAGS from the environment to the compiler" 2 \
	   "$(printf '%s\n' "$mk" | grep -- '-c seqSim.cpp' | grep -o -- '-DGARG_C[PX]*F' | wc -l | tr -d ' ')"
	eq "and LDFLAGS to the linker" 1 \
	   "$(printf '%s\n' "$mk" | grep -- '-o seqSim ' | grep -c -- '--garg-ldf')"
    fi

    # --- paired end -------------------------------------------------------
    local A="-ss HS25 -p -l 75"
    run ss-pe1 "$prog" $A --seed 11 -o "$W/ss_pe1" "$FR"
    ok "a paired-end run completes" "$RC" "$(lasterr ss-pe1)"
    eq "one read pair per fragment (first reads)" 2000 "$(fq_count "$W/ss_pe11.fq")"
    eq "one read pair per fragment (second reads)" 2000 "$(fq_count "$W/ss_pe12.fq")"
    eq "the first reads are 75bp" "75," "$(fq_lenset "$W/ss_pe11.fq")"
    eq "the second reads are 75bp" "75," "$(fq_lenset "$W/ss_pe12.fq")"
    eq "sequence and quality have the same length" 0 \
       "$(awk 'NR%4==2{s=length($0)} NR%4==0{if(length($0)!=s) bad++} END{print bad+0}' "$W/ss_pe11.fq" "$W/ss_pe12.fq")"
    eq "the reads are named as art_illumina names them" 0 \
       "$(paste <(fa_seqs "$FR" | awk 'BEGIN{n=0}{n++; print "@ssf" n "-2/1"}') <(awk 'NR%4==1' "$W/ss_pe11.fq") | awk '$1!=$2{b++} END{print b+0}')"
    eq "the mates carry the same name, /1 and /2" 0 \
       "$(paste <(awk 'NR%4==1' "$W/ss_pe11.fq" | sed 's,/1$,,') <(awk 'NR%4==1' "$W/ss_pe12.fq" | sed 's,/2$,,') | awk '$1!=$2{b++} END{print b+0}')"
    eq "the qualities are phred+33 scores between 2 and 41" 0 \
       "$(fq_quals "$W/ss_pe11.fq" | LC_ALL=C grep -c '[^#-J]')"

    # --- reproducibility ----------------------------------------------------
    run ss-pe2 "$prog" $A --seed 11 -o "$W/ss_pe2" "$FR"
    eq "the same seed gives the same first reads" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_pe21.fq")"
    eq "the same seed gives the same second reads" "$(c_md5 "$W/ss_pe12.fq")" "$(c_md5 "$W/ss_pe22.fq")"
    run ss-pe3 "$prog" $A --seed 12 -o "$W/ss_pe3" "$FR"
    ne "a different seed gives different reads" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_pe31.fq")"
    run ss-rs "$prog" $A -rs 11 -o "$W/ss_rs" "$FR"
    eq "-rs is the same as --seed" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_rs1.fq")"

    # --- input and output forms ----------------------------------------
    run ss-gzin "$prog" $A --seed 11 -o "$W/ss_gzin" "$FR.gz"
    eq "a gzipped input gives the same reads" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_gzin1.fq")"
    cat "$FR" | "$prog" $A --seed 11 -o "$W/ss_stdin" - >/dev/null 2>"$W/ss-stdin.err"
    eq "the input can be read from stdin (-)" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_stdin1.fq")"
    "$prog" $A --seed 11 -o "$W/ss_stdin2" /dev/stdin < "$FR.gz" >/dev/null 2>"$W/ss-stdin2.err"
    eq "a gzipped stream on /dev/stdin is read too" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_stdin21.fq")"
    run ss-i "$prog" $A --seed 11 -i "$FR" -o "$W/ss_i"
    eq "-i names the input like art_illumina's" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_i1.fq")"
    run ss-fq "$prog" $A --seed 11 --fq1 "$W/ss_fqa.fq.gz" --fq2 "$W/ss_fqb.fq" "$FR"
    if is_gzip "$W/ss_fqa.fq.gz"; then pass "a --fq1 name ending in .gz is compressed"; else fail "a --fq1 name ending in .gz is compressed"; fi
    eq "--fq1/--fq2 hold the same reads as -o" "$(c_md5 "$W/ss_pe11.fq") $(c_md5 "$W/ss_pe12.fq")" \
       "$(c_md5 "$W/ss_fqa.fq.gz") $(c_md5 "$W/ss_fqb.fq")"
    run ss-gzl "$prog" $A --seed 11 -gzl 4 -o "$W/ss_gzl" "$FR"
    if is_gzip "$W/ss_gzl1.fq.gz" && is_gzip "$W/ss_gzl2.fq.gz"; then
	pass "-gzl 4 writes [prefix]1.fq.gz and [prefix]2.fq.gz"
    else
	fail "-gzl 4 writes [prefix]1.fq.gz and [prefix]2.fq.gz"
    fi
    eq "the compressed reads are the plain ones" "$(c_md5 "$W/ss_pe11.fq")" "$(c_md5 "$W/ss_gzl1.fq.gz")"
    # several gzip blocks, deflated by one thread or by three
    run ss-t1 "$prog" -ss HS25 -p -l 150 -c 30 --seed 3 -gzl 1 -t 1 -o "$W/ss_t1" "$FR"
    run ss-t3 "$prog" -ss HS25 -p -l 150 -c 30 --seed 3 -gzl 1 -t 3 -o "$W/ss_t3" "$FR"
    ok "-t 3 runs" "$RC" "$(lasterr ss-t3)"
    eq "-t 3 writes the same compressed bytes as -t 1" \
       "$(md5sum < "$W/ss_t11.fq.gz") $(md5sum < "$W/ss_t12.fq.gz")" \
       "$(md5sum < "$W/ss_t31.fq.gz") $(md5sum < "$W/ss_t32.fq.gz")"
    eq "-c 30 writes 30 read pairs per fragment" 60000 "$(fq_count "$W/ss_t31.fq.gz")"
    # no thread to be had (ulimit -u 1): the blocks are deflated in place
    bash -c "ulimit -u 1 2>/dev/null; exec \"$prog\" -q -ss HS25 -p -l 150 -c 30 --seed 3 -gzl 1 -t 3 -o \"$W/ss_t4\" \"$FR\"" \
	>/dev/null 2>"$W/ss-t4.err"
    eq "when no thread can be started, -t 3 still writes the same bytes" \
       "$(md5sum < "$W/ss_t11.fq.gz") $(md5sum < "$W/ss_t12.fq.gz")" \
       "$(md5sum < "$W/ss_t41.fq.gz" 2>/dev/null) $(md5sum < "$W/ss_t42.fq.gz" 2>/dev/null)"
    rm -f "$W"/ss_t[134][12].fq.gz

    # --- broken input, outputs that are not files, limits ------------------
    head -c 3000 "$FR.gz" > "$W/ss_trunc.fa.gz"
    run ss-trunc "$prog" -ss HS25 -l 75 --seed 11 -o "$W/ss_trunc" "$W/ss_trunc.fa.gz"
    ne "a truncated gzipped input is an error" 0 "$RC"
    if grep -q 'truncated' "$W/ss-trunc.err" && grep -q 'incomplete' "$W/ss-trunc.err"; then
	pass "which says the input is truncated and the output incomplete"
    else
	fail "which says the input is truncated and the output incomplete" "$(lasterr ss-trunc)"
    fi
    run ss-null "$prog" -ss HS25 -p -l 75 --seed 11 -o /dev/null "$FR"
    ok "-o /dev/null takes the reads, paired-end too" "$RC" "$(lasterr ss-null)"
    run ss-nullse "$prog" -ss HS25 -l 75 -gzl 1 --seed 11 -o /dev/null "$FR"
    ok "and single-end, compressed" "$RC" "$(lasterr ss-nullse)"
    run ss-bigc "$prog" -ss HS25 -p -l 75 -c 9223372036854775807 --seed 11 -o "$W/ss_bigc" "$FR"
    ne "a -c that would overflow the read counter is refused" 0 "$RC"

    # --- single end -------------------------------------------------------
    run ss-se "$prog" -ss HS25 -l 75 --seed 11 -o "$W/ss_se" "$FR"
    ok "a single-end run completes" "$RC" "$(lasterr ss-se)"
    eq "single end writes [prefix].fq and no pair" "" "$(ls "$W"/ss_se1.fq "$W"/ss_se2.fq 2>/dev/null)"
    eq "one read per fragment" 2000 "$(fq_count "$W/ss_se.fq")"
    eq "the single-end reads are 75bp" "75," "$(fq_lenset "$W/ss_se.fq")"
    eq "single-end reads are named [defline]-1" 0 \
       "$(paste <(fa_seqs "$FR" | awk '{n++; print "@ssf" n "-1"}') <(awk 'NR%4==1' "$W/ss_se.fq") | awk '$1!=$2{b++} END{print b+0}')"
    "$prog" -ss HS25 -l 75 --seed 11 -o - "$FR" > "$W/ss_se_stdout.fq" 2>"$W/ss-sestdout.err"
    eq "-o - writes the single-end reads to stdout" "$(c_md5 "$W/ss_se.fq")" "$(c_md5 "$W/ss_se_stdout.fq")"

    # --- adapters: error-free reads show the read-through exactly --------
    # -qs 93 puts every score at 93 (an error rate of 5e-10) and --noindel
    # removes the indels, so each read is its template: the fragment, then
    # the adapter
    ss_templates 75
    run ss-exact "$prog" -ss HS25 -p -l 75 --noindel -qs 93 -qs2 93 --seed 5 -o "$W/ss_exact" "$FR"
    ok "an error-free run completes" "$RC" "$(lasterr ss-exact)"
    eq "first reads: the fragment, read through into the forward adapter" 0 "$(ss_ndiff "$W/ss_t1.txt" "$W/ss_exact1.fq")"
    eq "second reads: the reverse complement, read through into the reverse adapter" 0 "$(ss_ndiff "$W/ss_t2.txt" "$W/ss_exact2.fq")"
    eq "-qs/-qs2 93 shift every score to 93" 0 "$(fq_quals "$W/ss_exact1.fq" "$W/ss_exact2.fq" | tr -d '~\n' | wc -c | tr -d ' ')"
    local ADPF="TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT" ADPR="GGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"
    run ss-ad "$prog" -ss HS25 -p -l 75 --noindel -qs 93 -qs2 93 -f "$ADPF" -s "$ADPR" --seed 5 -o "$W/ss_ad" "$FR"
    # (fragments under 45bp are padded beyond fragment + adapter)
    eq "-f sets the adapter read after the fragment" 0 \
       "$(paste <(fa_seqs "$FR") <(fq_seqs "$W/ss_ad1.fq") | awk -v a="$ADPF" '{e=substr($1 a,1,75); if(substr($2,1,length(e))!=e) b++} END{print b+0}')"
    eq "-s sets the adapter of the second read" 0 \
       "$(paste <(fa_seqs "$FR" | revcomp) <(fq_seqs "$W/ss_ad2.fq") | awk -v a="$ADPR" '{e=substr($1 a,1,75); if(substr($2,1,length(e))!=e) b++} END{print b+0}')"
    # fragment + 30bp adapter < 150bp: the rest is random bases, seeded
    run ss-pad1 "$prog" -ss HS25 -l 150 --noindel -qs 93 -f "$ADPF" --adptseed 9 --seed 5 -o "$W/ss_pad1" "$FR"
    run ss-pad2 "$prog" -ss HS25 -l 150 --noindel -qs 93 -f "$ADPF" --adptseed 9 --seed 5 -o "$W/ss_pad2" "$FR"
    run ss-pad3 "$prog" -ss HS25 -l 150 --noindel -qs 93 -f "$ADPF" --adptseed 10 --seed 5 -o "$W/ss_pad3" "$FR"
    eq "reads longer than fragment and adapter are padded to the read length" "150," "$(fq_lenset "$W/ss_pad1.fq")"
    eq "the padded reads start with the fragment and the adapter" 0 \
       "$(paste <(fa_seqs "$FR") <(fq_seqs "$W/ss_pad1.fq") | awk -v a="$ADPF" '{e=$1 a; if(substr($2,1,length(e))!=e) b++} END{print b+0}')"
    eq "--adptseed reproduces the padding" "$(c_md5 "$W/ss_pad1.fq")" "$(c_md5 "$W/ss_pad2.fq")"
    ne "another --adptseed pads differently" "$(c_md5 "$W/ss_pad1.fq")" "$(c_md5 "$W/ss_pad3.fq")"

    # --- indels -------------------------------------------------------------
    run ss-ind "$prog" -ss HS25 -p -l 75 -qs 93 -qs2 93 --seed 5 -o "$W/ss_ind" "$FR"
    local n1 n2
    n1=$(ss_ndiff "$W/ss_t1.txt" "$W/ss_ind1.fq"); n2=$(ss_ndiff "$W/ss_t2.txt" "$W/ss_ind2.fq")
    # at the default rates about 1.5% of the first and 2.8% of the second
    # 75bp reads carry an indel: 30 and 56 of 2000
    eq "with the default rates, 10 to 60 of 2000 first reads carry an indel" 1 "$(awk -v n="$n1" 'BEGIN{print (n>=10 && n<=60)?1:0}')"
    eq "and 25 to 100 of 2000 second reads, the rates being higher" 1 "$(awk -v n="$n2" 'BEGIN{print (n>=25 && n<=100)?1:0}')"
    eq "the reads with an indel keep the read length" "75," "$(fq_lenset "$W/ss_ind1.fq")"
    run ss-noind0 "$prog" -ss HS25 -p -l 75 -qs 93 -qs2 93 -ir 0 -dr 0 -ir2 0 -dr2 0 --seed 5 -o "$W/ss_noind0" "$FR"
    eq "-ir 0 -dr 0 -ir2 0 -dr2 0 is the same as --noindel" \
       "$(c_md5 "$W/ss_exact1.fq") $(c_md5 "$W/ss_exact2.fq")" "$(c_md5 "$W/ss_noind01.fq") $(c_md5 "$W/ss_noind02.fq")"
    # amplicons barely longer than the read and raised indel rates: some
    # draws leave too little template and are redrawn (art_illumina stops
    # there), which seqSim says even with -q, as the reads then differ
    awk 'BEGIN{s="ACGTTGCAAGCT"; while(length(s)<110) s=s s; for(i=0;i<30;i++){print ">t" i; print substr(s,1,100+i%3)}}' > "$W/ss_redraw.fa"
    run ss-redraw "$prog" -q -amp -l 100 -c 20 -ir 0.01 -dr 0.01 --seed 7 -o "$W/ss_redraw" "$W/ss_redraw.fa"
    ok "a run with indels redrawn completes" "$RC" "$(lasterr ss-redraw)"
    eq "the redrawn reads keep the read length" "100," "$(fq_lenset "$W/ss_redraw.fq")"
    eq "-q still warns that redrawn indels depart from art_illumina" 1 "$(grep -c 'redrawn' "$W/ss-redraw.err")"
    eq "and prints nothing else" 1 "$(wc -l < "$W/ss-redraw.err" | tr -d ' ')"

    # --- the substitution errors follow the qualities ----------------------
    run ss-err "$prog" -ss HS25 -p -l 75 --noindel -qs -10 -qs2 -10 -c 5 --seed 6 -o "$W/ss_err" "$FR"
    # observed vs expected (10^(-Q/10)) number of mismatches over all bases
    local oe
    oe=$(paste <(awk '{for(i=0;i<5;i++) print}' "$W/ss_t1.txt") <(fq_seqs "$W/ss_err1.fq") <(fq_quals "$W/ss_err1.fq") | awk '
	BEGIN{ for(i=33;i<127;i++) ord[sprintf("%c",i)]=i }
	{ for(i=1;i<=length($1);i++){ q=ord[substr($3,i,1)]-33; e+=10^(-q/10); if(substr($1,i,1)!=substr($2,i,1)) o++ } }
	END{ printf "%.3f", o/e }')
    eq "the mismatches match the error rate the qualities announce (obs/exp within 5%)" 1 \
       "$(awk -v r="$oe" 'BEGIN{print (r>0.95 && r<1.05)?1:0}')"

    # --- the measured error model (--errmodel) ------------------------------
    # error models written by hand: bases, then the substitution counts in the
    # order A>C A>G A>T C>A C>G C>T G>A G>C G>T T>A T>C T>G, then the indels
    ss_model() {  # [file] [R1 subst] [R1 ins] [R1 del] [R2 subst] [R2 ins] [R2 del]
	{ echo "length R1 150"; echo "bases R1 1000000 1000000 1000000 1000000"
	  echo "subst R1 $2"; echo "ins R1 $3"; echo "del R1 $4"
	  if [ -n "$5" ]; then
	      echo "length R2 150"; echo "bases R2 1000000 1000000 1000000 1000000"
	      echo "subst R2 $5"; echo "ins R2 $6"; echo "del R2 $7"
	  fi
	} | sed 's/ *$//' | tr ' ' '\t' | { printf '#seqSim error model 1\n# written by run_tests.sh\n'; cat; } > "$1"
    }
    # a quality profile of [len] positions, all of quality [q]
    ss_constprof() { awk -v q="$1" -v l="$2" 'BEGIN{for(i=0;i<l;i++) printf ".\t%d\t%d\n.\t%d\t1\n", i, q, i}'; }
    # each fragment followed by the forward adapter, upper case, one per line
    # and [c] times: what a first read without -amp reads, deletions included
    ss_fulltemplates() { fa_seqs "$W/ss_frag.fa" | awk -v a="$SS_ADF" -v c="$1" '{for(i=0;i<c;i++) print toupper($0) a}'; }
    # per template base: "base mismatches compared", and the substitution types
    ss_subst_by_base() {  # [templates] [fastq]
	paste "$1" <(fq_seqs "$2") | awk '{ for(i=1;i<=length($2);i++){ a=substr($1,i,1); b=substr($2,i,1); n[a]++; if(a!=b){ m[a]++; t[a ">" b]++ } } }
	    END{ for(a in n) printf "%s %d %d\n", a, m[a]+0, n[a]; for(x in t) printf "%s %d\n", x, t[x] }'
    }
    # for each "template read" line: can the read be made from the template
    # by indels of one kind (ins or del) and of the given lengths
    # (comma-separated), as seqSim places them?  Deletions sit before read
    # positions 1 and up, insertions start anywhere and may be cut at the read
    # end, and two events never overlap (nor two insertions touch).  Prints
    # "k D", the fewest events that do it and the bases they insert or
    # delete, or "- -" when none do
    ss_indel_fit() {  # [ins|del] [lengths]
	awk -v mode="$1" -v ls="$2" '
	function upd(a, b, c, v){ if(!((a, b, c) in S) || v < S[a, b, c]) S[a, b, c] = v; if(b > mx[a]) mx[a] = b }
	BEGIN{ nl = split(ls, L, ",") }
	{ t = $1; r = $2; n = length(r); lt = length(t); delete S; delete mx
	  # S[i, D, f]: the fewest events that make read[0, i) of the template
	  # with D bases inserted or deleted; f: an event ends at i
	  S[0, 0, 0] = 0; mx[0] = 0; best = -1
	  for(i = 0; i <= n; i++) for(f = 0; f <= 1; f++) for(D = 0; D <= mx[i]; D++){
	      if(!((i, D, f) in S)) continue
	      k = S[i, D, f]
	      if(i == n){ if(best < 0 || k < best){ best = k; bD = D } continue }
	      j = (mode == "del") ? i + D : i - D
	      if(j < lt && substr(r, i+1, 1) == substr(t, j+1, 1)) upd(i+1, D, 0, k)
	      if(f) continue
	      for(x = 1; x <= nl; x++){
		  d = L[x]
		  if(mode == "del"){ if(i >= 1) upd(i, D+d, 1, k+1) }
		  else upd((i+d > n) ? n : i+d, D+d, 1, k+1)
	      }
	  }
	  if(best < 0) print "- -"; else print best, bD }'
    }
    # of ss_indel_fit's lines: the reads that do not fit, and the events found
    ss_fit_sum() { awk '$1=="-"{b++; next} {k+=$1} END{print b+0, k+0}'; }
    ss_constprof 10 40 > "$W/ss_q10.txt"
    ss_constprof 20 40 > "$W/ss_q20.txt"
    ss_constprof 93 60 > "$W/ss_q93.txt"
    local Z12="0 0 0 0 0 0 0 0 0 0 0 0"

    # only A>G substitutions: every error is an A read as a G.  The 40bp reads
    # of fragments of 20 to 119bp read through into the adapter
    ss_model "$W/ss_m_ag.txt" "0 1000 0 0 0 0 0 0 0 0 0 0"
    run ss-m-ag "$prog" -1 "$W/ss_q10.txt" --errmodel "$W/ss_m_ag.txt" -l 40 -c 5 --seed 31 -o "$W/ss_m_ag" "$FR"
    ok "an error model with A>G substitutions only runs" "$RC" "$(lasterr ss-m-ag)"
    ss_fulltemplates 5 | cut -c1-40 > "$W/ss_m_t40x5.txt"
    ss_subst_by_base "$W/ss_m_t40x5.txt" "$W/ss_m_ag.fq" > "$W/ss_m_ag.cnt"
    eq "  ... every substitution is A>G" "A>G" "$(awk 'NF==2{print $1}' "$W/ss_m_ag.cnt" | tr '\n' ' ' | sed 's/ $//')"
    # f_A = 4 (the mean error rate is a quarter of A's): Q10 A's are wrong 40% of the time
    eq "  ... at 4 x 10^(-Q/10) on an A, as the model's per-base factor says (0.35 to 0.45 of the A's at Q10)" 1 \
       "$(awk '$1=="A" && NF==3{r=$2/$3; print (r>0.35 && r<0.45)?1:0}' "$W/ss_m_ag.cnt")"

    # A errs 3 times as often as C, G and T: f_A = 2, f_C = f_G = f_T = 2/3;
    # the errors on each base follow f x 10^(-Q/10)
    ss_model "$W/ss_m_3x.txt" "300 300 300 100 100 100 100 100 100 100 100 100"
    run ss-m-3x "$prog" -1 "$W/ss_q20.txt" --errmodel "$W/ss_m_3x.txt" -l 40 -c 10 --seed 32 -o "$W/ss_m_3x" "$FR"
    ss_fulltemplates 10 | cut -c1-40 > "$W/ss_m_t40x10.txt"
    ss_subst_by_base "$W/ss_m_t40x10.txt" "$W/ss_m_3x.fq" > "$W/ss_m_3x.cnt"
    eq "per-base factors: A errs about 3 times as often as C, G and T (2.6 to 3.4)" 1 \
       "$(awk 'NF==3{m[$1]=$2; n[$1]=$3} END{o=(m["C"]+m["G"]+m["T"])/(n["C"]+n["G"]+n["T"]); r=(m["A"]/n["A"])/o; print (r>2.6 && r<3.4)?1:0}' "$W/ss_m_3x.cnt")"
    eq "  ... and each base errs at f x 10^(-Q/10) (A: 0.02, the others 0.0067, within 10%)" 1 \
       "$(awk 'NF==3{m[$1]=$2; n[$1]=$3} END{a=(m["A"]/n["A"])/0.02; o=((m["C"]+m["G"]+m["T"])/(n["C"]+n["G"]+n["T"]))/(0.02/3); print (a>0.9 && a<1.1 && o>0.9 && o<1.1)?1:0}' "$W/ss_m_3x.cnt")"
    eq "  ... and a substitution from a base gives each of the three others alike here" 1 \
       "$(awk 'NF==2{split($1,x,">"); t[x[1]]+=$2; c[$1]=$2} END{ok=1; for(k in c){split(k,x,">"); f=c[k]/t[x[1]]; if(f<0.25||f>0.42) ok=0} print ok}' "$W/ss_m_3x.cnt")"
    # Q40 means one error in 10,000 (every f is 1 here): 2.4M bases at Q40,
    # 240 errors expected
    ss_model "$W/ss_m_flat.txt" "100 100 100 100 100 100 100 100 100 100 100 100"
    ss_constprof 40 60 > "$W/ss_q40.txt"
    run ss-m-q40 "$prog" -1 "$W/ss_q40.txt" --errmodel "$W/ss_m_flat.txt" -l 60 -c 20 --seed 45 -o "$W/ss_m_q40" "$FR"
    eq "a base of Q40 is wrong once in 10,000 (170 to 310 errors in 2.4M bases)" 1 \
       "$(paste <(ss_fulltemplates 20 | cut -c1-60) <(fq_seqs "$W/ss_m_q40.fq") | awk '{for(i=1;i<=60;i++) if(substr($1,i,1)!=substr($2,i,1)) e++} END{print (e>=170 && e<=310)?1:0}')"

    # a quality means what it says: on a built-in model, the mismatches match
    # sum(f_base x 10^(-Q/10)) over the bases, f from the model's R1 lines
    "$prog" --dumpprofile NovaSeq6000L151errmodel > "$W/ss_m_nov6.txt"
    run ss-m-cal "$prog" -ss NOV6 -l 75 --noindel -qs -10 -c 5 --seed 6 -o "$W/ss_m_cal" "$FR"
    ss_templates 75
    oe=$(paste <(awk '{for(i=0;i<5;i++) print}' "$W/ss_t1.txt") <(fq_seqs "$W/ss_m_cal.fq") <(fq_quals "$W/ss_m_cal.fq") | awk -v mf="$W/ss_m_nov6.txt" '
	BEGIN{ for(i=33;i<127;i++) ord[sprintf("%c",i)]=i; B="ACGT"
	       while((getline l < mf) > 0){ split(l, f, "\t"); if(f[2]!="R1") continue
		   if(f[1]=="bases") for(k=1;k<=4;k++) nb[substr(B,k,1)]=f[2+k]
		   if(f[1]=="subst"){ k=3; for(a=1;a<=4;a++) for(b=1;b<=4;b++) if(a!=b) ns[substr(B,a,1)]+=f[k++] } }
	       for(k=1;k<=4;k++){ a=substr(B,k,1); tb+=nb[a]; ts+=ns[a] }
	       for(k=1;k<=4;k++){ a=substr(B,k,1); fa[a]=(ns[a]/nb[a])/(ts/tb) } }
	{ for(i=1;i<=length($1);i++){ a=substr($1,i,1); q=ord[substr($3,i,1)]-33; p=fa[a]*10^(-q/10); e+=(p>1?1:p); if(a!=substr($2,i,1)) o++ } }
	END{ printf "%.3f", o/e }')
    eq "-ss NOV6: the mismatches match f_base x 10^(-Q/10) (obs/exp within 5%)" 1 \
       "$(awk -v r="$oe" 'BEGIN{print (r>0.95 && r<1.05)?1:0}')"

    # deletions only, all of 3bp, at 0.01 events per base, and qualities of 93
    # (no substitution): each read is its template less blocks of 3 bases
    ss_model "$W/ss_m_del3.txt" "$Z12" "" "3 40000"
    run ss-m-del "$prog" -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" -l 60 -c 2 --seed 33 -o "$W/ss_m_del" "$FR"
    ok "an error model with 3bp deletions only runs" "$RC" "$(lasterr ss-m-del)"
    ss_fulltemplates 2 > "$W/ss_m_tx2.txt"
    # the reads that no 3bp deletions explain, then the deletions found
    local fit
    fit=$(paste "$W/ss_m_tx2.txt" <(fq_seqs "$W/ss_m_del.fq") | ss_indel_fit del 3 | ss_fit_sum)
    eq "  ... every read is its template less blocks of 3bp, none before its first base" 0 "${fit% *}"
    # 60bp reads at 0.01 events per base: 0.6 per read, 2400 in 4000 reads
    eq "  ... at the event rate of the model (about 0.6 per 60bp read: 2100 to 2700 in 4000 reads)" 1 \
       "$(awk -v n="${fit#* }" 'BEGIN{print (n>=2100 && n<=2700)?1:0}')"
    eq "  ... and the reads keep their length" "60," "$(fq_lenset "$W/ss_m_del.fq")"
    # insertions only, all of 2bp: each read is its template with blocks of 2
    # random bases added (cut at the read end)
    ss_model "$W/ss_m_ins2.txt" "$Z12" "2 40000" ""
    run ss-m-ins "$prog" -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_ins2.txt" -l 60 -c 2 --seed 34 -o "$W/ss_m_ins" "$FR"
    fit=$(paste "$W/ss_m_tx2.txt" <(fq_seqs "$W/ss_m_ins.fq") | ss_indel_fit ins 2 | ss_fit_sum)
    eq "an error model with 2bp insertions only: every read is its template with blocks of 2bp added" 0 "${fit% *}"
    # (an inserted base that happens to be the template's at the read end
    # goes unseen, so a few less are found)
    eq "  ... at the event rate of the model (2100 to 2700 in 4000 60bp reads)" 1 \
       "$(awk -v n="${fit#* }" 'BEGIN{print (n>=2100 && n<=2700)?1:0}')"
    # -dr 0 removes the deletions; -k 1 keeps one deletion per read at most
    "$prog" -q -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" -dr 0 -l 60 -c 2 --seed 33 -o "$W/ss_m_dr0" "$FR"
    eq "-dr 0 sets the deletion event rate to 0: every read is its template" 0 \
       "$(paste <(cut -c1-60 "$W/ss_m_tx2.txt") <(fq_seqs "$W/ss_m_dr0.fq") | awk '$1!=$2{b++} END{print b+0}')"
    "$prog" -q -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" -dr 0.05 -k 1 -l 60 -c 2 --seed 35 -o "$W/ss_m_k1" "$FR"
    eq "-dr 0.05 -k 1: at most one deletion per read, and some reads have one" "1 0" \
       "$(paste "$W/ss_m_tx2.txt" <(fq_seqs "$W/ss_m_k1.fq") | awk '
	{ i=1; j=1; k=0; while(i<=length($2)){ if(substr($2,i,1)==substr($1,j,1)){ i++; j++ } else { j+=3; k++; if(k>20) break } } if(k>mx) mx=k; if(k==1) one++ }
	END{ print mx+0, (one>500 ? 0 : 1) }')"
    "$prog" -q -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" --noindel -l 60 -c 2 --seed 33 -o "$W/ss_m_noind" "$FR"
    eq "--noindel removes the model's indels" "$(c_md5 "$W/ss_m_dr0.fq")" "$(c_md5 "$W/ss_m_noind.fq")"

    # paired-end reads: the second reads follow the R2 lines (C>T only there)
    ss_model "$W/ss_m_pe.txt" "0 1000 0 0 0 0 0 0 0 0 0 0" "" "" "0 0 0 0 0 1000 0 0 0 0 0 0"
    run ss-m-pe "$prog" -1 "$W/ss_q10.txt" -2 "$W/ss_q10.txt" --errmodel "$W/ss_m_pe.txt" -p -l 20 -c 3 --seed 36 -o "$W/ss_m_pe" "$FR"
    ss_templates 20
    eq "paired-end: the first reads have A>G errors only, the second reads C>T only" "A>G C>T" \
       "$(ss_subst_by_base <(awk '{for(i=0;i<3;i++) print}' "$W/ss_t1.txt") "$W/ss_m_pe1.fq" | awk 'NF==2{print $1}' | tr '\n' ' ')$(ss_subst_by_base <(awk '{for(i=0;i<3;i++) print}' "$W/ss_t2.txt") "$W/ss_m_pe2.fq" | awk 'NF==2{print $1}')"

    # the lengths follow the histogram's counts: deletions of 2bp nine times
    # as often as of 5bp (0.005 events per base, so most reads have one
    # deletion at most)
    ss_model "$W/ss_m_d25.txt" "$Z12" "" "2 18000 5 2000"
    run ss-m-d25 "$prog" -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_d25.txt" -l 60 -c 5 --seed 42 -o "$W/ss_m_d25" "$FR"
    ss_fulltemplates 5 > "$W/ss_m_tx5.txt"
    paste "$W/ss_m_tx5.txt" <(fq_seqs "$W/ss_m_d25.fq") | ss_indel_fit del 2,5 > "$W/ss_m_d25.fit"
    eq "deletions of 2 and 5bp: every read is its template less such blocks" 0 "$(ss_fit_sum < "$W/ss_m_d25.fit" | cut -d' ' -f1)"
    eq "  ... and the reads with one deletion have 2bp ones about 9 times as often as 5bp ones (7 to 12 times)" 1 \
       "$(awk '$1==1 && $2==2{a++} $1==1 && $2==5{b++} END{print (b>0 && a/b>7 && a/b<12)?1:0}' "$W/ss_m_d25.fit")"

    # events never share their place: in 5bp reads, at a deletion rate of 1
    # (5 per read) only 4 deletions fit (before read positions 1 to 4), so the
    # read is the template's bases 0, 4, 8, 12 and 16, and a fifth one per
    # read is given up and counted
    run ss-m-full "$prog" -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" -dr 1 -l 5 --seed 43 -o "$W/ss_m_full" "$FR"
    eq "-l 5 -dr 1, 3bp deletions: every read is the template's bases 0, 4, 8, 12 and 16" 0 \
       "$(paste <(fa_seqs "$FR") <(fq_seqs "$W/ss_m_full.fq") | awk '{e=""; for(i=1;i<=17;i+=4) e=e toupper(substr($1,i,1)); if(e!=$2) b++} END{print b+0}')"
    eq "  ... and the deletion that finds no room in each is reported" 1 \
       "$(grep -c "seqSim: $(fq_count "$W/ss_m_full.fq") indel event(s) found no room" "$W/ss-m-full.err")"

    # paired-end reads with indels: each read follows its own lines (3bp
    # deletions at 0.01 per base in the first reads, 2bp insertions at 0.02
    # in the second ones), and a second read is built from the reverse
    # complement of the fragment, then the reverse adapter
    ss_model "$W/ss_m_pei.txt" "$Z12" "" "3 40000" "$Z12" "2 80000" ""
    run ss-m-pei "$prog" -1 "$W/ss_q93.txt" -2 "$W/ss_q93.txt" --errmodel "$W/ss_m_pei.txt" -p -l 60 -c 2 --seed 44 -o "$W/ss_m_pei" "$FR"
    ok "paired-end reads with indels from an error model: the run completes" "$RC" "$(lasterr ss-m-pei)"
    fit=$(paste "$W/ss_m_tx2.txt" <(fq_seqs "$W/ss_m_pei1.fq") | ss_indel_fit del 3 | ss_fit_sum)
    eq "  ... every first read is its template less blocks of 3bp" 0 "${fit% *}"
    eq "  ... at the first reads' rate (2100 to 2700 in 4000 60bp reads)" 1 \
       "$(awk -v n="${fit#* }" 'BEGIN{print (n>=2100 && n<=2700)?1:0}')"
    fa_seqs "$FR" | revcomp | awk -v a="$SS_ADR" '{for(i=0;i<2;i++) print toupper($0) a}' > "$W/ss_m_tx2r.txt"
    fit=$(paste "$W/ss_m_tx2r.txt" <(fq_seqs "$W/ss_m_pei2.fq") | ss_indel_fit ins 2 | ss_fit_sum)
    eq "  ... every second read is its reverse-complement template with blocks of 2bp added" 0 "${fit% *}"
    # 1.2 per read, 4800 in 4000 reads (a few at the read end go unseen)
    eq "  ... at the second reads' rate (4300 to 5200 in 4000 60bp reads)" 1 \
       "$(awk -v n="${fit#* }" 'BEGIN{print (n>=4300 && n<=5200)?1:0}')"

    # reproducibility, gzipped models, threads, -amp
    "$prog" -q -ss NOV6 -p -l 100 --seed 37 -o "$W/ss_m_r1" "$FR"
    "$prog" -q -ss NOV6 -p -l 100 --seed 37 -o "$W/ss_m_r2" "$FR"
    eq "the error model: the same seed gives the same reads" "$(c_md5 "$W/ss_m_r11.fq") $(c_md5 "$W/ss_m_r12.fq")" "$(c_md5 "$W/ss_m_r21.fq") $(c_md5 "$W/ss_m_r22.fq")"
    "$prog" -q -ss NOV6 -p -l 100 --seed 38 -o "$W/ss_m_r3" "$FR"
    ne "  ... and another seed other reads" "$(c_md5 "$W/ss_m_r11.fq")" "$(c_md5 "$W/ss_m_r31.fq")"
    gzip -c "$W/ss_m_nov6.txt" > "$W/ss_m_nov6.txt.gz"
    "$prog" -q -ss HS25 --errmodel "$W/ss_m_nov6.txt.gz" -p -l 100 --seed 37 -o "$W/ss_m_gz" "$FR"
    "$prog" -q -ss HS25 --errmodel "$W/ss_m_nov6.txt" -p -l 100 --seed 37 -o "$W/ss_m_plain" "$FR"
    eq "  ... a gzipped model file is read too (here with the HS25 qualities)" "$(c_md5 "$W/ss_m_plain1.fq") $(c_md5 "$W/ss_m_plain2.fq")" "$(c_md5 "$W/ss_m_gz1.fq") $(c_md5 "$W/ss_m_gz2.fq")"
    { cat "$W/ss_m_nov6.txt"; printf 'futurekey\tR1\twhatever\n\n# more\n'; } > "$W/ss_m_unk.txt"
    "$prog" -q -ss HS25 --errmodel "$W/ss_m_unk.txt" -p -l 100 --seed 37 -o "$W/ss_m_unk" "$FR"
    eq "  ... unknown keys and comments are skipped" "$(c_md5 "$W/ss_m_plain1.fq") $(c_md5 "$W/ss_m_plain2.fq")" "$(c_md5 "$W/ss_m_unk1.fq") $(c_md5 "$W/ss_m_unk2.fq")"
    "$prog" -q -ss NOV6 -p -l 150 -c 20 --seed 39 -gzl 1 -t 1 -o "$W/ss_m_t1" "$FR"
    "$prog" -q -ss NOV6 -p -l 150 -c 20 --seed 39 -gzl 1 -t 4 -o "$W/ss_m_t4" "$FR"
    eq "  ... -t 4 writes the same compressed bytes as -t 1" \
       "$(md5sum < "$W/ss_m_t11.fq.gz") $(md5sum < "$W/ss_m_t12.fq.gz")" "$(md5sum < "$W/ss_m_t41.fq.gz") $(md5sum < "$W/ss_m_t42.fq.gz")"
    rm -f "$W"/ss_m_t[14][12].fq.gz
    "$prog" -q -ss HS25 --errmodel "$W/ss_m_nov6.txt" --art-errors -p -l 100 --seed 37 -o "$W/ss_m_ae" "$FR" 2>"$W/ss-m-ae.err"
    "$prog" -q -ss HS25 -p -l 100 --seed 37 -o "$W/ss_m_hs" "$FR"
    eq "--art-errors overrides --errmodel (with a warning)" "$(c_md5 "$W/ss_m_hs1.fq") $(c_md5 "$W/ss_m_hs2.fq") 1" \
       "$(c_md5 "$W/ss_m_ae1.fq") $(c_md5 "$W/ss_m_ae2.fq") $(grep -c 'ignored with --art-errors' "$W/ss-m-ae.err")"
    # with -amp on amplicons as long as the read, deletions read on into
    # random bases: the reads keep their length and no indel is drawn again
    awk 'BEGIN{s="ACGTTGCAAGCTGATCCATG"; while(length(s)<80) s=s s; for(i=0;i<200;i++){print ">a" i; print substr(s,1+i%7,60)}}' > "$W/ss_m_amp.fa"
    run ss-m-amp "$prog" -amp -1 "$W/ss_q93.txt" --errmodel "$W/ss_m_del3.txt" -dr 0.05 -l 60 -c 5 --seed 40 -o "$W/ss_m_amp" "$W/ss_m_amp.fa"
    ok "-amp, amplicons of the read length, many deletions: the run completes" "$RC" "$(lasterr ss-m-amp)"
    eq "  ... the reads keep the read length" "60," "$(fq_lenset "$W/ss_m_amp.fq")"
    eq "  ... and nothing is said about redrawn indels" 0 "$(grep -c 'redrawn' "$W/ss-m-amp.err")"

    # --errmodel errors
    run ss-m-none "$prog" -ss HS25 --errmodel "$W/no_such_model.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    if [ "$RC" -ne 0 ] && grep -q 'cannot open the error model' "$W/ss-m-none.err"; then pass "a missing --errmodel file is an error, which says so"; else fail "a missing --errmodel file is an error, which says so" "$(lasterr ss-m-none)"; fi
    sed 's/^subst\tR1\t[0-9]*\t/subst\tR1\t/' "$W/ss_m_nov6.txt" > "$W/ss_m_bad.txt"
    run ss-m-bad "$prog" -ss HS25 --errmodel "$W/ss_m_bad.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    if [ "$RC" -ne 0 ] && grep -q 'line [0-9]* .*12 counts' "$W/ss-m-bad.err"; then pass "a malformed model line is an error that names the line"; else fail "a malformed model line is an error that names the line" "$(lasterr ss-m-bad)"; fi
    sed 's/^bases\tR1\t[0-9]*/bases\tR1\t-5/' "$W/ss_m_nov6.txt" > "$W/ss_m_neg.txt"
    run ss-m-neg "$prog" -ss HS25 --errmodel "$W/ss_m_neg.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ne "a negative count is an error" 0 "$RC"
    grep -v 'R2' "$W/ss_m_nov6.txt" > "$W/ss_m_r1only.txt"
    run ss-m-r1 "$prog" -ss HS25 --errmodel "$W/ss_m_r1only.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ok "a model without R2 lines does for single-end reads" "$RC" "$(lasterr ss-m-r1)"
    run ss-m-r2 "$prog" -ss HS25 --errmodel "$W/ss_m_r1only.txt" -p -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    if [ "$RC" -ne 0 ] && grep -q 'no R2 lines.*-p' "$W/ss-m-r2.err"; then pass "  ... but not for paired-end reads, which is said"; else fail "  ... but not for paired-end reads, which is said" "$(lasterr ss-m-r2)"; fi
    run ss-m-prof "$prog" -ss HS25 --errmodel "$SRCDIR/seqsim_profiles/HiSeq2500L125R1.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    if [ "$RC" -ne 0 ] && grep -q 'not a seqSim error model' "$W/ss-m-prof.err"; then pass "a quality profile given as an error model is refused"; else fail "a quality profile given as an error model is refused" "$(lasterr ss-m-prof)"; fi
    sed '1s/1$/2/' "$W/ss_m_nov6.txt" > "$W/ss_m_v2.txt"
    run ss-m-v2 "$prog" -ss HS25 --errmodel "$W/ss_m_v2.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ne "a later version of the model format is refused" 0 "$RC"
    { cat "$W/ss_m_nov6.txt"; grep "^del$(printf '\t')R1" "$W/ss_m_nov6.txt"; } > "$W/ss_m_dup.txt"
    run ss-m-dup "$prog" -ss HS25 --errmodel "$W/ss_m_dup.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ne "a line given twice is refused" 0 "$RC"
    { cat "$W/ss_m_nov6.txt"; grep "^bases$(printf '\t')R2" "$W/ss_m_nov6.txt"; } > "$W/ss_m_dupb.txt"
    run ss-m-dupb "$prog" -ss HS25 --errmodel "$W/ss_m_dupb.txt" -p -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ne "  ... a bases line too" 0 "$RC"
    printf '#seqSim error model 1\nbases\tR1\t0\t0\t0\t0\nsubst\tR1\t%s\n' "$(echo $Z12 | tr ' ' '\t')" > "$W/ss_m_empty.txt"
    run ss-m-empty "$prog" -ss HS25 --errmodel "$W/ss_m_empty.txt" -l 50 --seed 1 -o "$W/ss_m_x" "$FR"
    ne "a model without bases is refused" 0 "$RC"

    # --- every built-in profile ----------------------------------------------
    local sys plen r2 nbad=0 line
    while IFS=$'\t' read -r sys _ plen _ r2 _; do
	"$prog" -q -ss "$sys" -l "$plen" --seed 1 -o "$W/ss_sys" "$FR" 2>/dev/null \
	    && [ "$(fq_lenset "$W/ss_sys.fq")" = "$plen," ] || { nbad=$((nbad+1)); echo "  $sys $plen se" >> "$W/ss-sys.err"; }
	if [ "$r2" != "-" ]; then
	    "$prog" -q -ss "$sys" -p -l "$plen" --seed 1 -o "$W/ss_sys" "$FR" 2>/dev/null \
		&& [ "$(fq_lenset "$W/ss_sys2.fq")" = "$plen," ] || { nbad=$((nbad+1)); echo "  $sys $plen pe" >> "$W/ss-sys.err"; }
	fi
    done < "$W/ss-profiles.out"
    eq "every built-in profile simulates reads at its full length, se and pe" 0 "$nbad"
    run ss-long "$prog" -ss HS25 -l 151 --seed 1 -o "$W/ss_long" "$FR"
    ne "a read length beyond the longest profile is refused" 0 "$RC"
    run ss-mins "$prog" -ss MinS -p -l 50 --seed 1 -o "$W/ss_mins" "$FR"
    ne "MinS is refused for paired-end reads, as in art_illumina" 0 "$RC"
    run ss-badsys "$prog" -ss XYZ -l 50 --seed 1 -o "$W/ss_bad" "$FR"
    ne "an unknown sequencing system is refused" 0 "$RC"
    # a custom profile: the built-in one, from a file
    "$prog" --dumpprofile HiSeq2500L125R1 > "$W/ss_p1.txt"
    "$prog" --dumpprofile HiSeq2500L125R2 | gzip -c > "$W/ss_p2.txt.gz"
    run ss-custom "$prog" -1 "$W/ss_p1.txt" -2 "$W/ss_p2.txt.gz" -p -l 75 --seed 11 -o "$W/ss_custom" "$FR"
    eq "-1/-2 profiles (plain or gzipped) give the same reads as the built-in ones" \
       "$(c_md5 "$W/ss_pe11.fq") $(c_md5 "$W/ss_pe12.fq")" "$(c_md5 "$W/ss_custom1.fq") $(c_md5 "$W/ss_custom2.fq")"

    # --- N masking ----------------------------------------------------------
    printf '>withN\nACGTACGTACGTNACGTACGTACGTACGTACGTACGT\n>noN\nACGTACGTACGTAACGTACGTACGTACGTACGTACGT\n' > "$W/ss_n.fa"
    run ss-n1 "$prog" -amp -l 30 --seed 1 -o "$W/ss_n1" "$W/ss_n.fa"
    eq "a template holding an N is dropped, as art_illumina -nf 1 does" "@noN-1" "$(awk 'NR%4==1' "$W/ss_n1.fq" | tr '\n' ' ' | sed 's/ $//')"
    run ss-n0 "$prog" -amp -l 30 -nf 0 --noindel --seed 1 -o "$W/ss_n0" "$W/ss_n.fa"
    eq "-nf 0 keeps it, the N scored 1" '"' "$(awk 'NR==4' "$W/ss_n0.fq" | cut -c13)"

    # --- -amp: adptSim's amplicons ----------------------------------------
    if [ -x "$SRCDIR/adptSim" ]; then
	"$SRCDIR/adptSim" --seed 21 -l 75 -artp "$W/ss_ampp.fa" "$FR" 2>/dev/null
	"$SRCDIR/adptSim" --seed 21 -l 75 -arts "$W/ss_amps.fa" "$FR" 2>/dev/null
	run ss-ampp "$prog" -amp -ss HS25 -p -l 75 --seed 11 -o "$W/ss_ampp" "$W/ss_ampp.fa"
	run ss-fragp "$prog" -ss HS25 -p -l 75 --adptseed 21 --seed 11 -o "$W/ss_fragp" "$FR"
	eq "-amp on adptSim -artp amplicons = fragments + adapters with the same seeds (pe)" \
	   "$(c_md5 "$W/ss_ampp1.fq") $(c_md5 "$W/ss_ampp2.fq")" "$(c_md5 "$W/ss_fragp1.fq") $(c_md5 "$W/ss_fragp2.fq")"
	run ss-amps "$prog" -amp -ss HS25 -l 75 --seed 11 -o "$W/ss_amps" "$W/ss_amps.fa"
	run ss-frags "$prog" -ss HS25 -l 75 --adptseed 21 --seed 11 -o "$W/ss_frags" "$FR"
	eq "-amp on adptSim -arts amplicons = fragments + adapters with the same seeds (se)" \
	   "$(c_md5 "$W/ss_amps.fq")" "$(c_md5 "$W/ss_frags.fq")"
    else
	skip "seqSim -amp against adptSim" "adptSim is not built"
    fi

    # --- the same reads as art_illumina -----------------------------------
    local art="$GARGDIR/art_src_MountRainier/art_illumina"
    if [ -x "$art" ] && [ -s "$W/ss_ampp.fa" ]; then
	local opts label
	for opts in "-p|" "-p|-ir 0 -dr 0 -ir2 0 -dr2 0" "-p|-qs -6 -qs2 4" "-p|-c 3" "|" "|-qs 5" "|-c 2"; do
	    local P="${opts%%|*}" X="${opts#*|}" AMP="$W/ss_ampp.fa" sfx="1.fq"
	    [ -z "$P" ] && { AMP="$W/ss_amps.fa"; sfx=".fq"; }
	    local C="-c 1"; case "$X" in *-c*) C="";; esac
	    "$art" -ss HS25 -amp -na $P -l 75 $C $X -rs 77 -i "$AMP" -o "$W/ss_art" >/dev/null 2>&1
	    "$prog" -q -amp -ss HS25 $P -l 75 $C $X --seed 77 -o "$W/ss_vsart" "$AMP" 2>/dev/null
	    label="$([ -n "$P" ] && echo paired-end || echo single-end)${X:+, $X}"
	    if [ -n "$P" ]; then
		eq "the same reads as art_illumina -rs, $label" \
		   "$(c_md5 "$W/ss_art1.fq") $(c_md5 "$W/ss_art2.fq")" "$(c_md5 "$W/ss_vsart1.fq") $(c_md5 "$W/ss_vsart2.fq")"
	    else
		eq "the same reads as art_illumina -rs, $label" "$(c_md5 "$W/ss_art.fq")" "$(c_md5 "$W/ss_vsart.fq")"
	    fi
	done
	# a system measured with seqProf: art_illumina given its files and indel
	# rates writes the reads of seqSim -ss X --art-errors
	local pf="$SRCDIR/seqsim_profiles/NovaSeq6000L151"
	"$art" -1 "${pf}R1.txt" -2 "${pf}R2.txt" -ir 6.25e-06 -dr 7.88e-06 -ir2 8.04e-06 -dr2 9.87e-06 \
	       -amp -na -p -l 75 -c 1 -rs 78 -i "$W/ss_ampp.fa" -o "$W/ss_art6" >/dev/null 2>&1
	"$prog" -q -amp -ss NOV6 --art-errors -p -l 75 -c 1 --seed 78 -o "$W/ss_vsart6" "$W/ss_ampp.fa" 2>/dev/null
	eq "the same reads as art_illumina with the NOV6 files and rates: -ss NOV6 --art-errors" \
	   "$(c_md5 "$W/ss_art61.fq") $(c_md5 "$W/ss_art62.fq")" "$(c_md5 "$W/ss_vsart61.fq") $(c_md5 "$W/ss_vsart62.fq")"
	# a pair dropped for its Ns, whose indels left the template too short:
	# art_illumina drops it without drawing the indels again
	cat > "$W/ss_nshort.fa" <<'EOFA'
>r0 x
AGAATATAGGAGGGCTCCTCGTGAGATCTCGCTTCCGCAGAAATAAAATCGGAGCTCGACATTACGGCGACTTGTGATAGAAGATCCAACGACCTTCATC
>r1 x
GGAGCCGACTATGGACAGACAAGGGATCGAAACAGGTCGCTTCTATAATACGCTACACGACGATCTGATACGACTCAATATCTAGGAGCCGGCCGGACGGTTTACAGCCCCACGGTTGTCCATCAGAAA
>r2 x
GCTGACCCTTGGTAAGGCTACCTGGGAGCAATTGGGGTGCATCGGCGCGAGTTCTAGTTTCGCCATCTTTCCGATCGGGTTTCACCNCACTAcAACCGGG
>r3 x
CAGGCCTCGCAGAAGTCATGTGCCNTGTGTTTTCCGCTTCACCAGACTATCAGAATTGTCTAGATGCCTCGGGGGCTACTCTGCACTGGTTCTCATGCAATCAG
>r4 x
CCTACGGcAATCGTCATCTTACTCCACATTAATCGTAGCGACTCTGTAGGCCCGAGGCTCTGCTCTCATAAAAAGCCATTGgGCCTGTGGGAAACCTCGG
>r5 x
AGTCTCCGCCTGCCCTGCTCGATGGTTACTACTCGCCAGATTGTCTATGGTTACTTGACTGTGAAACATCTTAGGGAGGGNCTACGTAGTTGAAGACTAA
>r6 x
CGCGATTGTCGTTTGTAGCCCTCCCGTTTAGAAGTTGGTACGCTTTTCTAAAAATGGATCCTTGTTGCCCCGGGCGAGGGCTTTCTCTACCAGGGAAATTAACAACTATGTTTCCTCAACCGTCCAGGTTGGTAGGGGTCAGTCCCATCCCCCATTCATGCCTCGAGCAGAGGCTATGCGGCATCGGAGGTCTTCTCAAATTGTCTGAACCCCTATCTGTCCCTGTCCCAGGCCCCGCACAAA
EOFA
	X="-ss HS10 -amp -p -l 100 -c 5 -ir 0.001 -dr 0.001 -ir2 0.0002 -dr2 0.002"
	"$art" $X -na -rs 1818060891 -i "$W/ss_nshort.fa" -o "$W/ss_nsart" >/dev/null 2>&1
	"$prog" -q $X --seed 1818060891 -o "$W/ss_nsss" "$W/ss_nshort.fa" 2>/dev/null
	eq "the same reads as art_illumina after a pair dropped for Ns with indels too long for it" \
	   "$(c_md5 "$W/ss_nsart1.fq") $(c_md5 "$W/ss_nsart2.fq")" "$(c_md5 "$W/ss_nsss1.fq") $(c_md5 "$W/ss_nsss2.fq")"
    else
	skip "seqSim against art_illumina" "art_illumina or adptSim is not built ('make art')"
    fi
}

#####################################################################
# seqSim on aarch64: cross-compiled, run under qemu, same reads
#####################################################################

test_seqSim_aarch64() {
    group "seqSim on aarch64 (qemu)"
    local prog="$SRCDIR/seqSim" cxx="${AARCH64_CXX:-aarch64-linux-gnu-g++}"
    [ -x "$prog" ] || { skip "seqSim on aarch64" "seqSim is not built"; return; }
    if ! command -v "$cxx" >/dev/null 2>&1 || ! command -v qemu-aarch64 >/dev/null 2>&1; then
	skip "seqSim on aarch64" "needs $cxx and qemu-aarch64"
	return
    fi
    if ! "$cxx" -std=c++11 -O2 -ffp-contract=off -static -o "$W/seqSim.aarch64" \
	    "$SRCDIR/seqSim.cpp" "$SRCDIR/seqSimProfiles.cpp" -pthread -lz >"$W/ss-arm.err" 2>&1; then
	skip "seqSim on aarch64" "cross-compiling failed (static zlib for aarch64 missing?)"
	return
    fi
    pass "seqSim cross-compiles statically for aarch64"
    ensure_ss_fragments
    local FR="$W/ss_frag.fa"
    "$prog" -q -ss HS25 -p -l 100 --seed 31 -gzl 3 -o "$W/ss_x86" "$FR.gz"
    qemu-aarch64 "$W/seqSim.aarch64" -q -ss HS25 -p -l 100 --seed 31 -gzl 3 -t 2 -o "$W/ss_arm" "$FR.gz"
    ok "it runs under qemu-aarch64" "$?"
    eq "aarch64 writes the same paired-end reads, byte for byte" \
       "$(md5sum < "$W/ss_x861.fq.gz") $(md5sum < "$W/ss_x862.fq.gz")" \
       "$(md5sum < "$W/ss_arm1.fq.gz") $(md5sum < "$W/ss_arm2.fq.gz")"
    "$prog" -q -ss MSv3 -l 250 -qs -5 --seed 32 -o "$W/ss_x86se" "$FR"
    qemu-aarch64 "$W/seqSim.aarch64" -q -ss MSv3 -l 250 -qs -5 --seed 32 -o "$W/ss_armse" "$FR"
    eq "and the same single-end reads" "$(c_md5 "$W/ss_x86se.fq")" "$(c_md5 "$W/ss_armse.fq")"
}

#####################################################################
# pipeline: the three tools chained the way gargammel.pl chains them
#####################################################################

test_pipeline() {
    group "pipeline"
    for p in fragSim deamSim adptSim; do
	[ -x "$SRCDIR/$p" ] || { skip "pipeline" "$p is not built"; return; }
    done

    "$SRCDIR/fragSim" -n 500 -s "$W/sizes.size" --seed 51 "$REF" > "$W/pipe1.fa" 2>"$W/pipe1.err"
    local rc1=$?
    "$SRCDIR/deamSim" -mat double --seed 52 "$W/pipe1.fa" > "$W/pipe2.fa" 2>"$W/pipe2.err"
    local rc2=$?
    "$SRCDIR/adptSim" -fr "$W/pipe_f.fa.gz" -rr "$W/pipe_r.fa.gz" -l 75 "$W/pipe2.fa" \
	>"$W/pipe3.out" 2>"$W/pipe3.err"
    local rc3=$?

    ok "fragSim | deamSim | adptSim runs end to end" "$(( rc1 + rc2 + rc3 ))"
    eq "no fragment is lost between fragSim and deamSim" \
       "$(fa_count "$W/pipe1.fa")" "$(fa_count "$W/pipe2.fa")"
    eq "no fragment is lost between deamSim and adptSim" \
       "$(fa_count "$W/pipe2.fa")" "$(fa_count "$W/pipe_f.fa.gz")"
    eq "every read comes out at the requested length" "75," "$(fa_lenset "$W/pipe_f.fa.gz")"
    eq "deamSim preserves the fragment lengths" \
       "$(fa_lenset "$W/pipe1.fa")" "$(fa_lenset "$W/pipe2.fa")"
    eq "the deflines survive the whole pipeline" \
       "$(grep -c '^>' "$W/pipe1.fa")" \
       "$(paste <(grep '^>' "$W/pipe1.fa") <(fa_cat "$W/pipe_f.fa.gz" | grep '^>') \
	  | awk '$1==$2' | wc -l | tr -d ' ')"
}

#####################################################################
# gargammel.pl: the wrapper
#####################################################################

test_gargammel() {
    group "gargammel.pl"
    local prog="$GARGDIR/gargammel.pl"
    [ -x "$prog" ] || { skip "gargammel.pl" "not found"; return; }
    if ! command -v perl >/dev/null 2>&1; then skip "gargammel.pl" "no perl"; return; fi

    run garg-help perl "$prog" --help
    ne "--help prints something" "" "$(cat "$W/garg-help.out" "$W/garg-help.err")"

    # the wrapper checks every executable it drives up front, so without
    # either ART or seqSim even --mock refuses to start.  It uses seqSim when
    # it is built (the default), ART (after adptSim) otherwise.  The tests of
    # the default path run with whichever that is; those of --sim art run
    # when ART is built ('make art') and are skipped otherwise.
    local HAVEART="" HAVESS="" DEFSIM
    [ -x "$GARGDIR/art_src_MountRainier/art_illumina" ] && HAVEART=1
    [ -x "$SRCDIR/seqSim" ] && HAVESS=1
    if [ -z "$HAVEART" ] && [ -z "$HAVESS" ]; then
	skip "the gargammel.pl pipeline" "neither art_illumina nor seqSim is built, run 'make'"
	return
    fi
    if [ -n "$HAVESS" ]; then DEFSIM=seqsim; else DEFSIM=art; fi

    # the input directory the wrapper expects
    local IN="$W/inputfolder"
    mkdir -p "$IN/endo" "$IN/cont" "$IN/bact"
    make_fasta "$IN/endo/endo.1.fa" testchr 20000 42
    make_fasta "$IN/endo/endo.2.fa" testchr 20000 43
    make_fasta "$IN/cont/cont.1.fa" testchr 20000 44
    make_fasta "$IN/cont/cont.2.fa" testchr 20000 45
    make_fasta "$IN/bact/bact.1.fa" bactchr 20000 46
    printf 'bact.1.fa\t1.0\n' > "$IN/bact/list"

    run garg-mock perl "$prog" --mock --comp 0,0,1 -n 1000 -l 35 \
	-damage 0.03,0.4,0.01,0.3 -o "$W/mockout" "$IN"
    ok "--mock runs" "$RC" "$(lasterr garg-mock)"
    if grep -q 'fragSim' "$W/garg-mock.out" "$W/garg-mock.err"; then
	pass "--mock reports the fragSim command"
    else
	fail "--mock reports the fragSim command"
    fi
    if grep -q 'deamSim' "$W/garg-mock.out" "$W/garg-mock.err"; then
	pass "--mock reports the deamSim command"
    else
	fail "--mock reports the deamSim command"
    fi
    if [ $DEFSIM = art ]; then
	if grep -q 'adptSim' "$W/garg-mock.out" "$W/garg-mock.err"; then
	    pass "--mock reports the adptSim command (seqSim is not built)"
	else
	    fail "--mock reports the adptSim command (seqSim is not built)"
	fi
    else
	if grep -q 'src/seqSim ' "$W/garg-mock.err" && ! grep -q 'adptSim\|art_illumina' "$W/garg-mock.err"; then
	    pass "--mock reports the seqSim command, the default, and no adptSim or art_illumina"
	else
	    fail "--mock reports the seqSim command, the default, and no adptSim or art_illumina"
	fi
    fi
    if [ ! -s "$W/mockout_s1.fq.gz" ] && [ ! -s "$W/mockout.fq.gz" ]; then
	pass "--mock writes no reads"
    else
	fail "--mock writes no reads" "it produced output anyway"
    fi

    # --- bact/list: each fasta gets the share of ITS line -----------------
    # The shares used to go to the file at the same position in readdir()
    # order, so a list in another order than the directory permuted them.
    # The list is deliberately not in name order, and g6.fa is not listed.
    local BIN="$W/bactorder"
    mkdir -p "$BIN/endo" "$BIN/cont" "$BIN/bact"
    cp "$IN/endo/endo.1.fa"* "$BIN/endo/"
    cp "$IN/cont/cont.1.fa"* "$BIN/cont/"
    local g
    for g in 1 2 3 4 5 6; do
	make_fasta "$BIN/bact/g$g.fa" "g$g" 20000 $((100+g))
    done
    printf 'g3.fa\t0.60\ng1.fa\t0.25\ng5.fa\t0.10\ng2.fa\t0.04\ng4.fa\t0.01\n' > "$BIN/bact/list"
    run garg-bact perl "$prog" --mock --comp 1,0,0 -n 20000 -l 35 \
	-damage 0.03,0.4,0.01,0.3 -o "$W/bactout" "$BIN"
    ok "--mock runs with a bact/list that is not in directory order" "$RC" "$(lasterr garg-bact)"
    # the -n of the fragSim command that reads each file
    bactn() { cat "$W/garg-bact.out" "$W/garg-bact.err" \
	      | grep 'fragSim' | grep -F "bact/$1" | head -1 \
	      | sed -n 's/.* -n \([0-9][0-9]*\) .*/\1/p'; }
    eq "the 0.60 genome (g3.fa) receives about 60% of the fragments" 1 \
       "$(bactn g3.fa | awk '{print ($1>=11000 && $1<=13000)?1:0}')"
    eq "the 0.25 genome (g1.fa) receives about 25% of the fragments" 1 \
       "$(bactn g1.fa | awk '{print ($1>=4300 && $1<=5700)?1:0}')"
    eq "the 0.01 genome (g4.fa) receives about 1% of the fragments" 1 \
       "$(bactn g4.fa | awk '{print ($1>=100 && $1<=300)?1:0}')"
    if grep -q 'WARNING.*g6.fa' "$W/garg-bact.err"; then
	pass "a fasta in bact/ that is not in the list is reported"
    else
	fail "a fasta in bact/ that is not in the list is reported"
    fi

    run garg-full perl "$prog" --comp 0,0.1,0.9 -n 500 -l 40 \
	-damage 0.03,0.4,0.01,0.3 -rl 60 -o "$W/sim" "$IN"
    ok "a full paired end simulation runs" "$RC" "$(lasterr garg-full)"
    if [ -s "$W/sim_s1.fq.gz" ] && [ -s "$W/sim_s2.fq.gz" ]; then
	pass "both mates are written"
	eq "the two mates hold the same number of reads" \
	   "$(gzip -cd "$W/sim_s1.fq.gz" | wc -l)" \
	   "$(gzip -cd "$W/sim_s2.fq.gz" | wc -l)"
	eq "the reads come out at the requested length" "60," \
	   "$(gzip -cd "$W/sim_s1.fq.gz" | awk 'NR%4==2{print length($0)}' | sort -n -u | tr '\n' ',')"
	eq "sequence and quality have the same length" 0 \
	   "$(gzip -cd "$W/sim_s1.fq.gz" \
	      | awk 'NR%4==2{s=length($0)} NR%4==0{if(length($0)!=s) bad++} END{print bad+0}')"
    else
	fail "both mates are written" "no fastq in $W"
    fi

    run garg-se perl "$prog" --comp 0,0,1 -n 200 -l 40 -se -rl 60 -o "$W/simse" "$IN"
    ok "a single end simulation runs" "$RC" "$(lasterr garg-se)"
    if [ -s "$W/simse_s.fq.gz" ]; then
	pass "single end reads are written"
	eq "-se writes one file, not a pair" "" \
	   "$(ls "$W"/simse_s1.fq.gz "$W"/simse_s2.fq.gz 2>/dev/null)"
	eq "-se produces one read per fragment" 200 \
	   "$(( $(gzip -cd "$W/simse_s.fq.gz" | wc -l) / 4 ))"
	eq "-se honours the read length" "60," \
	   "$(gzip -cd "$W/simse_s.fq.gz" | awk 'NR%4==2{print length($0)}' | sort -n -u | tr '\n' ',')"
    else
	fail "single end reads are written" "no fastq in $W"
    fi

    # --- --seed: the whole pipeline reproducible from one number ----------
    local SEEDARGS="--comp 0,0.1,0.9 -n 300 -l 40 -damage 0.03,0.4,0.01,0.3 -rl 60"
    run garg-seed1 perl "$prog" $SEEDARGS --seed 31337 -o "$W/seed1" "$IN"
    ok "--seed runs" "$RC" "$(lasterr garg-seed1)"
    run garg-seed2 perl "$prog" $SEEDARGS --seed 31337 -o "$W/seed2" "$IN"
    ok "a second run with the same seed runs" "$RC" "$(lasterr garg-seed2)"
    if [ -s "$W/seed1_s1.fq.gz" ] && [ -s "$W/seed2_s1.fq.gz" ]; then
	eq "the same seed reproduces the forward reads exactly" \
	   "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/seed2_s1.fq.gz" | md5sum)"
	eq "the same seed reproduces the reverse reads exactly" \
	   "$(gzip -cd "$W/seed1_s2.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/seed2_s2.fq.gz" | md5sum)"
	run garg-seed3 perl "$prog" $SEEDARGS --seed 42424 -o "$W/seed3" "$IN"
	ne "a different seed gives a different simulation" \
	   "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/seed3_s1.fq.gz" | md5sum)"
	# each sub-program must get its own seed, not one shared stream
	local nseed nuniq
	nseed=$(grep -o -- '--seed [0-9]*\|-rs [0-9]*' "$W/garg-seed1.err" | wc -l | tr -d ' ')
	nuniq=$(grep -o -- '--seed [0-9]*\|-rs [0-9]*' "$W/garg-seed1.err" \
		| awk '{print $2}' | sort -u | wc -l | tr -d ' ')
	ne "the sub-programs are seeded at all" "0" "$nseed"
	eq "every sub-program is given a distinct seed" "$nseed" "$nuniq"
	# the wrapper's own draws must be seeded too, or it hands the
	# sub-programs different workloads from one run to the next
	eq "the wrapper itself is seeded" \
	   "$(grep -o -- '-n [0-9]*' "$W/garg-seed1.err" | tr '\n' ' ')" \
	   "$(grep -o -- '-n [0-9]*' "$W/garg-seed2.err" | tr '\n' ' ')"
    else
	fail "the same seed reproduces the forward reads exactly" "no fastq in $W"
    fi

    # the reads come out gzipped straight from the simulator, with no separate gzip pass
    if is_gzip "$W/seed1_s1.fq.gz"; then
	pass "the reads are written as a valid gzip stream"
    else
	fail "the reads are written as a valid gzip stream"
    fi
    if grep -q 'gzip -f .*_s1\.fq' "$W/garg-seed1.err"; then
	fail "no separate gzip pass over the reads" "gargammel still shells out to gzip"
    else
	pass "no separate gzip pass over the reads"
    fi

    # --- --sim art: the same run with adptSim and art_illumina ---------------
    if [ -n "$HAVEART" ]; then
	run garg-artseed perl "$prog" --sim art $SEEDARGS --seed 31337 -o "$W/artseed" "$IN"
	ok "--sim art runs" "$RC" "$(lasterr garg-artseed)"
	if grep -q 'adptSim' "$W/garg-artseed.err" && grep -q 'art_illumina' "$W/garg-artseed.err" \
		&& ! grep -q 'src/seqSim ' "$W/garg-artseed.err"; then
	    pass "--sim art runs adptSim and art_illumina instead of seqSim"
	else
	    fail "--sim art runs adptSim and art_illumina instead of seqSim"
	fi
	# the amplicons go to art gzipped, written that way by adptSim rather
	# than compressed afterwards (seqSim writes no amplicon file)
	if is_gzip "$W/artseed_a.fa.gz"; then
	    pass "the amplicons are written as a valid gzip stream"
	else
	    fail "the amplicons are written as a valid gzip stream" "no $W/artseed_a.fa.gz"
	fi
	if [ -e "$W/artseed_a.fa" ]; then
	    fail "the amplicons never exist uncompressed" "$W/artseed_a.fa is still there"
	else
	    pass "the amplicons never exist uncompressed"
	fi
	if grep -q 'gzip -f .*_a\.fa' "$W/garg-artseed.err"; then
	    fail "no separate gzip pass over the amplicons" "gargammel still shells out to gzip"
	else
	    pass "no separate gzip pass over the amplicons"
	fi
	if is_gzip "$W/artseed_s1.fq.gz" && ! grep -q 'gzip -f .*_s1\.fq' "$W/garg-artseed.err"; then
	    pass "art writes the reads gzipped, with no separate gzip pass"
	else
	    fail "art writes the reads gzipped, with no separate gzip pass"
	fi
	if [ $DEFSIM = seqsim ]; then
	    eq "--sim art gives the reads of the default (--sim seqsim) for the same --seed" \
	       "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum) $(gzip -cd "$W/seed1_s2.fq.gz" | md5sum)" \
	       "$(gzip -cd "$W/artseed_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/artseed_s2.fq.gz" 2>/dev/null | md5sum)"
	fi
    else
	skip "gargammel.pl --sim art" "art_illumina is not built ('make art')"
	if [ -n "$HAVESS" ]; then
	    run garg-noart perl "$prog" --sim art --mock $SEEDARGS -o "$W/noart" "$IN"
	    ne "--sim art without art_illumina is refused" 0 "$RC"
	    if grep -q "make art" "$W/garg-noart.err"; then
		pass "  ... with a message that says to run 'make art'"
	    else
		fail "  ... with a message that says to run 'make art'" "$(lasterr garg-noart)"
	    fi
	fi
    fi

    # --- --noindel --------------------------------------------------------
    # art simulates sequencing indels by default; --noindel zeroes the four
    # rates, which is what gargammel produced before 1.1.5
    run garg-noindel perl "$prog" $SEEDARGS --seed 31337 --noindel -o "$W/noind" "$IN"
    ok "--noindel runs" "$RC" "$(lasterr garg-noindel)"
    if grep -q -- '-ir 0 -dr 0 -ir2 0 -dr2 0' "$W/garg-noindel.err"; then
	pass "--noindel zeroes the indel rates the simulator is given"
    else
	fail "--noindel zeroes the indel rates the simulator is given" "not in the $DEFSIM command"
    fi
    if grep -q -- '-ir 0' "$W/garg-seed1.err"; then
	fail "indels are on unless --noindel is given" "gargammel zeroed them anyway"
    else
	pass "indels are on unless --noindel is given"
    fi
    # same seed, so the reads differ only by the indels the simulator did or did not add
    if [ -s "$W/noind_s1.fq.gz" ]; then
	ne "--noindel changes the reads" \
	   "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/noind_s1.fq.gz" | md5sum)"
	eq "--noindel keeps every read at the requested length" "60," \
	   "$(gzip -cd "$W/noind_s1.fq.gz" | awk 'NR%4==2{print length($0)}' | sort -u | tr '\n' ',')"
    else
	fail "--noindel changes the reads" "no fastq in $W"
    fi

    # --- file names with spaces and quotes ------------------------------------
    # every file name goes into the commands shell-quoted, and single-quoted
    # only when it needs to be, so that --mock stays readable.  Two copies of
    # the input made the same way, so that they list their files in the same
    # order: one in a directory with a space in its name, one without.
    local QIN="$W/in put" QOUT="$W/out dir" QPLAIN="$W/inplain"
    mkdir -p "$QIN" "$QPLAIN" "$QOUT"
    cp -r "$IN/endo" "$IN/cont" "$IN/bact" "$QIN/"
    cp -r "$IN/endo" "$IN/cont" "$IN/bact" "$QPLAIN/"
    run garg-q-mock perl "$prog" --mock $SEEDARGS --seed 31337 -o "$QOUT/it's a run" "$QIN"
    ok "--mock runs with a space in the input directory and a space and a quote in -o" "$RC" "$(lasterr garg-q-mock)"
    if grep -qF "'$QOUT/it'\\''s a run_d.fa.gz'" "$W/garg-q-mock.err" && grep -qF "'$QIN/endo/endo.1.fa'" "$W/garg-q-mock.err"; then
	pass "  ... and quotes those file names in the commands"
    else
	fail "  ... and quotes those file names in the commands" "$(grep -m1 'running cmd.*fragSim' "$W/garg-q-mock.err")"
    fi
    if grep -qF "running cmd $SRCDIR/fragSim --seed" "$W/garg-q-mock.err" && ! grep -q "'-l'\\|'40'" "$W/garg-q-mock.err"; then
	pass "  ... and nothing else"
    else
	fail "  ... and nothing else" "$(grep -m1 'running cmd.*fragSim' "$W/garg-q-mock.err")"
    fi
    run garg-q-real perl "$prog" $SEEDARGS --seed 31337 -o "$QOUT/it's a run" "$QIN"
    ok "a simulation with a space in the input directory and a space and a quote in -o runs" "$RC" "$(lasterr garg-q-real)"
    run garg-q-plain perl "$prog" $SEEDARGS --seed 31337 -o "$W/qplain" "$QPLAIN"
    eq "  ... and gives the reads of the same simulation without them" \
       "$(gzip -cd "$W/qplain_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/qplain_s2.fq.gz" 2>/dev/null | md5sum)" \
       "$(gzip -cd "$QOUT/it's a run_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$QOUT/it's a run_s2.fq.gz" 2>/dev/null | md5sum)"

    # --- -ss: every system of art_illumina, for either --sim ---------------
    local sims="" sm sy rl0 nok nbad
    [ -n "$HAVEART" ] && sims="art"
    [ -n "$HAVESS" ] && sims="$sims seqsim"
    for sm in $sims; do
	nok=0; nbad=""
	for sy in GA1:44 GA2:75 HS10:100 HS20:100 HS25:150 HSXn:150 HSXt:150 MinS:50 MSv1:250 MSv3:250 NS50:75; do
	    rl0=${sy#*:}; sy=${sy%%:*}
	    local se=""; [ "$sy" = MinS ] && se="-se"
	    if perl "$prog" --mock --sim $sm -ss $sy $se --comp 0,0,1 -n 100 -l 35 -rl $rl0 \
		    -o "$W/ssmock" "$IN" >"$W/garg-ssmock.out" 2>"$W/garg-ssmock.err" \
		&& grep -q -- "-ss $sy .*-l $rl0 " "$W/garg-ssmock.err"; then
		nok=$((nok+1))
	    else
		nbad="$nbad $sy"
	    fi
	done
	eq "--sim $sm accepts the 11 -ss systems of art_illumina at their longest read length" "11" "$nok${nbad:+ (failed:$nbad)}"
	# the systems measured with seqProf: seqSim knows them as -ss, art_illumina
	# gets their profile files and their indel rates
	nok=0; nbad=""
	for sy in NOV6:151:NovaSeq6000L151:6.25e-06 NOVX:150:NovaSeqXL150:8.16e-06 AVTI:150:AVITIL150:2.39e-06 \
		  BGI5:100:BGISEQ500L100:6.37e-06 G400:150:DNBSEQG400L150:1.73e-05; do
	    local len pf ir
	    IFS=: read -r sy len pf ir <<< "$sy"
	    if perl "$prog" --mock --sim $sm -ss $sy --comp 0,0,1 -n 100 -l 35 -rl $len \
		    -o "$W/ssmock" "$IN" >"$W/garg-ssmock.out" 2>"$W/garg-ssmock.err"; then
		if [ $sm = seqsim ] && grep -q -- "-ss $sy .*-l $len " "$W/garg-ssmock.err" && ! grep -q -- " -ir " "$W/garg-ssmock.err"; then
		    nok=$((nok+1))
		elif [ $sm = art ] && grep -q -- "-1 '*$GARGDIR/src/seqsim_profiles/${pf}R1.txt'* -2 '*$GARGDIR/src/seqsim_profiles/${pf}R2.txt'* .*-ir $ir " "$W/garg-ssmock.err" \
		     && ! grep -v '^WARNING' "$W/garg-ssmock.err" | grep -q -- " -ss " && grep -q "do not follow the measured error model of $sy" "$W/garg-ssmock.err"; then
		    nok=$((nok+1))
		else
		    nbad="$nbad $sy"
		fi
	    else
		nbad="$nbad $sy"
	    fi
	done
	eq "--sim $sm accepts NOV6, NOVX, AVTI, BGI5 and G400 at their longest read length$([ $sm = art ] && echo ', and warns that art_illumina does not follow their error model')" "5" "$nok${nbad:+ (failed:$nbad)}"
    done
    if [ -n "$sims" ]; then
	sm=${sims##* }
	run garg-ss-mins perl "$prog" --mock --sim $sm -ss MinS -rl 50 --comp 0,0,1 -n 100 -l 35 -o "$W/ssmock" "$IN"
	ne "-ss MinS is refused for paired-end reads (single-end profile only)" 0 "$RC"
	run garg-ss-long perl "$prog" --mock --sim $sm -ss NS50 -rl 76 --comp 0,0,1 -n 100 -l 35 -o "$W/ssmock" "$IN"
	ne "a read length beyond the system's longest profile is refused" 0 "$RC"
	run garg-ss-bad perl "$prog" --mock --sim $sm -ss XYZ --comp 0,0,1 -n 100 -l 35 -o "$W/ssmock" "$IN"
	ne "an unknown -ss is refused" 0 "$RC"
	run garg-ss-def perl "$prog" --mock --sim $sm -ss GA1 --comp 0,0,1 -n 100 -l 35 -o "$W/ssmock" "$IN"
	if [ "$RC" -eq 0 ] && grep -q -- "-ss GA1 .*-l 44 " "$W/garg-ss-def.err"; then
	    pass "without -rl, -ss GA1 uses its longest read length (44bp) instead of the default 75bp"
	else
	    fail "without -rl, -ss GA1 uses its longest read length (44bp) instead of the default 75bp" "$(lasterr garg-ss-def)"
	fi
	run garg-ss-se perl "$prog" --mock --sim $sm -ss HS25 -se -rl 150 --comp 0,0,1 -n 100 -l 35 -o "$W/ssmock" "$IN"
	ok "-ss HS25 takes 150bp single-end reads, as art_illumina does" "$RC" "$(lasterr garg-ss-se)"
    fi
    if [ -n "$HAVEART" ] && [ -n "$HAVESS" ]; then
	run garg-ga1-art perl "$prog" --sim art -ss GA1 --comp 0,0,1 -n 100 -l 35 --seed 5 -o "$W/ga1art" "$IN"
	run garg-ga1-ss perl "$prog" --sim seqsim -ss GA1 --comp 0,0,1 -n 100 -l 35 --seed 5 -o "$W/ga1ss" "$IN"
	if [ -s "$W/ga1art_s1.fq.gz" ]; then
	    eq "-ss GA1: --sim seqsim and --sim art give the same 44bp reads" \
	       "$(gzip -cd "$W/ga1art_s1.fq.gz" | md5sum) $(gzip -cd "$W/ga1art_s2.fq.gz" | md5sum)" \
	       "$(gzip -cd "$W/ga1ss_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/ga1ss_s2.fq.gz" 2>/dev/null | md5sum)"
	else
	    fail "-ss GA1: --sim seqsim and --sim art give the same 44bp reads" "$(lasterr garg-ga1-art)"
	fi
	# the systems measured with seqProf reach art_illumina as files and rates,
	# which gives the reads of seqSim -ss X --art-errors on the same amplicons
	# with the same seed (not those of --sim seqsim, which uses the system's
	# error model)
	for sy in NOV6:150 NOVX:150 AVTI:150 BGI5:100 G400:150; do
	    local rl artseed
	    IFS=: read -r sy rl <<< "$sy"
	    run garg-$sy-art perl "$prog" --sim art -ss $sy -rl $rl --comp 0,0,1 -n 100 -l 35 --seed 6 -o "$W/${sy}art" "$IN"
	    artseed=$(grep 'running cmd .*art_illumina' "$W/garg-$sy-art.err" | sed -n 's/.* -rs \([0-9]*\) .*/\1/p' | head -1)
	    if [ -s "$W/${sy}art_s1.fq.gz" ] && [ -n "$artseed" ]; then
		"$SRCDIR/seqSim" -q -amp -ss $sy --art-errors -p -l $rl -c 1 --seed "$artseed" -o "$W/${sy}ae" "$W/${sy}art_a.fa.gz" 2>/dev/null
		eq "-ss $sy: --sim art gives the ${rl}bp reads of seqSim -ss $sy --art-errors, indels included" \
		   "$(gzip -cd "$W/${sy}art_s1.fq.gz" | md5sum) $(gzip -cd "$W/${sy}art_s2.fq.gz" | md5sum)" \
		   "$(md5sum < "$W/${sy}ae1.fq") $(md5sum < "$W/${sy}ae2.fq")"
	    else
		fail "-ss $sy: --sim art gives the ${rl}bp reads of seqSim -ss $sy --art-errors, indels included" "$(lasterr garg-$sy-art)"
	    fi
	done
    fi

    # --- --sim seqsim -----------------------------------------------------
    if [ -z "$HAVESS" ]; then
	skip "gargammel.pl --sim seqsim" "seqSim is not built"
	return
    fi
    run garg-sim-mock perl "$prog" --mock --sim seqsim $SEEDARGS --seed 31337 -o "$W/simmock" "$IN"
    ok "--sim seqsim --mock runs" "$RC" "$(lasterr garg-sim-mock)"
    if grep -q 'src/seqSim ' "$W/garg-sim-mock.err" && ! grep -q 'adptSim\|art_illumina' "$W/garg-sim-mock.err"; then
	pass "--sim seqsim runs seqSim instead of adptSim and art_illumina"
    else
	fail "--sim seqsim runs seqSim instead of adptSim and art_illumina"
    fi
    run garg-sim-bad perl "$prog" --mock --sim foo $SEEDARGS -o "$W/simbad" "$IN"
    ne "an unknown --sim is refused" 0 "$RC"
    # a system measured with seqProf: seqSim uses its built-in error model
    run garg-nov6-ss perl "$prog" --sim seqsim -ss NOV6 -rl 150 --comp 0,0,1 -n 100 -l 35 --seed 6 -o "$W/nov6ss" "$IN"
    if [ "$RC" -eq 0 ] && grep -q 'error model of NOV6 (built-in)' "$W/garg-nov6-ss.err" \
       && [ "$(gzip -cd "$W/nov6ss_s2.fq.gz" 2>/dev/null | awk 'NR%4==2{print length($0)}' | sort -u)" = 150 ]; then
	pass "--sim seqsim -ss NOV6 simulates 150bp pairs with the built-in NOV6 error model"
    else
	fail "--sim seqsim -ss NOV6 simulates 150bp pairs with the built-in NOV6 error model" "$(lasterr garg-nov6-ss)"
    fi

    # --- the order of the files in a directory must not matter -------------
    # The derived seeds (seed + counter), the choice of the contaminant of
    # each fragment and the haplotypes of a diploid endo/ followed the order
    # in which readdir() returned the files, which depends on the file system.
    # The lists are sorted now: same genomes, created in the opposite order,
    # same seed, same commands and same reads.
    local IN2="$W/inputfolder2" f
    mkdir -p "$IN2/endo" "$IN2/cont" "$IN2/bact"
    for f in bact/list bact/bact.1.fa bact/bact.1.fa.fai cont/cont.2.fa cont/cont.2.fa.fai cont/cont.1.fa cont/cont.1.fa.fai endo/endo.2.fa endo/endo.2.fa.fai endo/endo.1.fa endo/endo.1.fa.fai; do
	cp "$IN/$f" "$IN2/$f"
    done
    local ORDARGS="--comp 0.2,0.3,0.5 -n 3000 -l 35 -damage 0.03,0.4,0.01,0.3 -rl 40 --seed 31337"
    run garg-ord1 perl "$prog" --mock $ORDARGS -o "$W/ordmock1" "$IN"
    run garg-ord2 perl "$prog" --mock $ORDARGS -o "$W/ordmock2" "$IN2"
    ordcmds() { cat "$W/$1.out" "$W/$1.err" | grep -E 'fragSim|deamSim' \
		| sed -e "s#$IN2#DIR#g" -e "s#$IN#DIR#g" -e "s#$W/ordmock[12]#OUT#g"; }
    if [ -n "$(ordcmds garg-ord1)" ]; then
	eq "same files created in another order give the same fragSim and deamSim commands (seeds, counts, files)" \
	   "$(ordcmds garg-ord1 | md5sum)" "$(ordcmds garg-ord2 | md5sum)"
    else
	fail "same files created in another order give the same commands" "no fragSim command in the --mock output"
    fi
    if ordcmds garg-ord2 | grep -- '-tag c1 ' | grep -q 'cont\.1\.fa' \
	    && ordcmds garg-ord2 | grep -- '-tag c2 ' | grep -q 'cont\.2\.fa'; then
	pass "the contaminant genomes are taken in name order (c1 is cont.1.fa, c2 is cont.2.fa)"
    else
	fail "the contaminant genomes are taken in name order" "$(ordcmds garg-ord2 | grep -- '-tag c' | head -3)"
    fi
    run garg-ordA perl "$prog" $ORDARGS -o "$W/ordA" "$IN"
    run garg-ordB perl "$prog" $ORDARGS -o "$W/ordB" "$IN2"
    eq "same files created in another order give the same reads" \
       "$(gzip -cd "$W/ordA_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/ordA_s2.fq.gz" 2>/dev/null | md5sum)" \
       "$(gzip -cd "$W/ordB_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/ordB_s2.fq.gz" 2>/dev/null | md5sum)"
    ne "  ... and there are reads to compare" "$(printf '' | md5sum)" "$(gzip -cd "$W/ordA_s1.fq.gz" 2>/dev/null | md5sum)"

    # --threads: seqSim -t, 2 by default; the reads do not depend on it
    if grep 'src/seqSim ' "$W/garg-sim-mock.err" | grep -q -- ' -t 2 '; then
	pass "seqSim is given -t 2 by default"
    else
	fail "seqSim is given -t 2 by default" "$(grep 'src/seqSim ' "$W/garg-sim-mock.err")"
    fi
    run garg-thr-mock perl "$prog" --mock --threads 4 $SEEDARGS --seed 31337 -o "$W/thrmock" "$IN"
    if [ "$RC" -eq 0 ] && grep 'src/seqSim ' "$W/garg-thr-mock.err" | grep -q -- ' -t 4 '; then
	pass "--mock shows --threads 4 as seqSim -t 4"
    else
	fail "--mock shows --threads 4 as seqSim -t 4" "$(lasterr garg-thr-mock)"
    fi
    run garg-thr0 perl "$prog" --mock --threads 0 $SEEDARGS -o "$W/thr0" "$IN"
    ne "--threads 0 is refused" 0 "$RC"
    run garg-thr1 perl "$prog" --threads 1 $SEEDARGS --seed 31337 -o "$W/thr1" "$IN"
    run garg-thr4 perl "$prog" --threads 4 $SEEDARGS --seed 31337 -o "$W/thr4" "$IN"
    eq "--threads 1 and --threads 4 give the same reads, compressed the same" \
       "$(cat "$W/thr1_s1.fq.gz" 2>/dev/null | md5sum) $(cat "$W/thr1_s2.fq.gz" 2>/dev/null | md5sum)" \
       "$(cat "$W/thr4_s1.fq.gz" 2>/dev/null | md5sum) $(cat "$W/thr4_s2.fq.gz" 2>/dev/null | md5sum)"
    eq "  ... and the reads of the default --threads 2" \
       "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum) $(gzip -cd "$W/seed1_s2.fq.gz" | md5sum)" \
       "$(gzip -cd "$W/thr4_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/thr4_s2.fq.gz" 2>/dev/null | md5sum)"
    if [ -n "$HAVEART" ]; then
	run garg-thr-art perl "$prog" --mock --sim art --threads 4 $SEEDARGS -o "$W/thrart" "$IN"
	if [ "$RC" -eq 0 ] && grep -q 'ignored with --sim art' "$W/garg-thr-art.err" \
		&& ! grep 'art_illumina' "$W/garg-thr-art.err" | grep -q -- ' -t '; then
	    pass "--sim art ignores --threads, with a warning"
	else
	    fail "--sim art ignores --threads, with a warning" "$(lasterr garg-thr-art)"
	fi
	run garg-qs-art perl "$prog" --mock --sim art $SEEDARGS -qs 38 -o "$W/qsart" "$IN"
	ne "--sim art refuses -qs above 37 (art_illumina reads past its quality table)" 0 "$RC"
	run garg-qs2-art perl "$prog" --mock --sim art $SEEDARGS -qs2 40 -o "$W/qs2art" "$IN"
	ne "--sim art refuses -qs2 above 37" 0 "$RC"
	run garg-qs-art-ok perl "$prog" --mock --sim art $SEEDARGS -qs 37 -qs2 37 -o "$W/qsartok" "$IN"
	ok "--sim art accepts -qs 37 and -qs2 37" "$RC" "$(lasterr garg-qs-art-ok)"
    fi

    run garg-ss1 perl "$prog" --sim seqsim $SEEDARGS --seed 31337 -o "$W/ss1" "$IN"
    ok "a paired-end simulation with --sim seqsim runs" "$RC" "$(lasterr garg-ss1)"
    if [ -s "$W/ss1_s1.fq.gz" ] && [ -s "$W/ss1_s2.fq.gz" ] && is_gzip "$W/ss1_s1.fq.gz"; then
	pass "--sim seqsim writes both mates, gzipped"
	eq "--sim seqsim honors the read length" "60," \
	   "$(gzip -cd "$W/ss1_s1.fq.gz" | awk 'NR%4==2{print length($0)}' | sort -n -u | tr '\n' ',')"
	eq "--sim seqsim writes no amplicon file" "" "$(ls "$W"/ss1_a.fa.gz 2>/dev/null)"
	run garg-ss2 perl "$prog" --sim seqsim $SEEDARGS --seed 31337 -o "$W/ss2" "$IN"
	eq "--sim seqsim: the same seed reproduces the reads" \
	   "$(gzip -cd "$W/ss1_s1.fq.gz" | md5sum) $(gzip -cd "$W/ss1_s2.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/ss2_s1.fq.gz" | md5sum) $(gzip -cd "$W/ss2_s2.fq.gz" | md5sum)"
	if [ -n "$HAVEART" ] && [ -s "$W/artseed_s1.fq.gz" ]; then
	    eq "--sim seqsim and --sim art give the same reads for the same --seed" \
	       "$(gzip -cd "$W/artseed_s1.fq.gz" | md5sum) $(gzip -cd "$W/artseed_s2.fq.gz" | md5sum)" \
	       "$(gzip -cd "$W/ss1_s1.fq.gz" | md5sum) $(gzip -cd "$W/ss1_s2.fq.gz" | md5sum)"
	fi
	eq "--sim seqsim is the default" \
	   "$(gzip -cd "$W/seed1_s1.fq.gz" | md5sum) $(gzip -cd "$W/seed1_s2.fq.gz" | md5sum)" \
	   "$(gzip -cd "$W/ss1_s1.fq.gz" | md5sum) $(gzip -cd "$W/ss1_s2.fq.gz" | md5sum)"
    else
	fail "--sim seqsim writes both mates, gzipped" "no fastq in $W"
    fi

    run garg-ssnoind perl "$prog" --sim seqsim $SEEDARGS --seed 31337 --noindel -o "$W/ssnoind" "$IN"
    ok "--sim seqsim --noindel runs" "$RC" "$(lasterr garg-ssnoind)"
    if grep 'src/seqSim' "$W/garg-ssnoind.err" | grep -q -- '-ir 0 -dr 0 -ir2 0 -dr2 0'; then
	pass "--noindel zeroes the indel rates seqSim is given"
    else
	fail "--noindel zeroes the indel rates seqSim is given"
    fi
    if [ -n "$HAVEART" ]; then
	run garg-artnoind perl "$prog" --sim art $SEEDARGS --seed 31337 --noindel -o "$W/artnoind" "$IN"
	if grep 'art_illumina' "$W/garg-artnoind.err" | grep -q -- '-ir 0 -dr 0 -ir2 0 -dr2 0'; then
	    pass "--noindel zeroes the indel rates art_illumina is given"
	else
	    fail "--noindel zeroes the indel rates art_illumina is given" "$(lasterr garg-artnoind)"
	fi
	eq "--noindel: --sim seqsim and --sim art give the same reads" \
	   "$(gzip -cd "$W/artnoind_s1.fq.gz" 2>/dev/null | md5sum)" "$(gzip -cd "$W/ssnoind_s1.fq.gz" | md5sum)"
    fi

    run garg-ssse perl "$prog" --sim seqsim --comp 0,0,1 -n 200 -l 40 -se -rl 60 --seed 99 -qs -3 -o "$W/ssse" "$IN"
    ok "a single-end simulation with --sim seqsim runs" "$RC" "$(lasterr garg-ssse)"
    eq "--sim seqsim -se produces one read per fragment" 200 \
       "$( [ -s "$W/ssse_s.fq.gz" ] && echo $(( $(gzip -cd "$W/ssse_s.fq.gz" | wc -l) / 4 )) )"
    if [ -n "$HAVEART" ]; then
	run garg-artse perl "$prog" --sim art --comp 0,0,1 -n 200 -l 40 -se -rl 60 --seed 99 -qs -3 -o "$W/artse" "$IN"
	eq "-se -qs: --sim seqsim and --sim art give the same reads" \
	   "$(gzip -cd "$W/artse_s.fq.gz" 2>/dev/null | md5sum)" "$(gzip -cd "$W/ssse_s.fq.gz" 2>/dev/null | md5sum)"
    fi

    # --- --profile-prefix: a profile learned by seqProf ----------------------
    if [ ! -x "$SRCDIR/seqProf" ] || ! command -v samtools >/dev/null 2>&1; then
	skip "gargammel.pl --profile-prefix" "needs seqProf and samtools"
	return
    fi
    # 1000 pairs of 60bp reads from 150bp fragments of endo.1.fa at known
    # places, without indels, written as a SAM file by hand, then profiled
    local REFS
    REFS=$(grep -v '^>' "$IN/endo/endo.1.fa" | tr -d '\n')
    printf '%s\n' "$REFS" | awk '{ for(n=0;n<1000;n++){ p=1+(n*197)%19800; printf ">f%d\n%s\n", p, substr($0,p,150) } }' > "$W/pp_frag.fa"
    "$SRCDIR/seqSim" -q -ss HS25 -p -l 60 --noindel --seed 3 -o "$W/pp" "$W/pp_frag.fa"
    { printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:testchr\tLN:20000\n'
      paste <(awk 'NR%4==1' "$W/pp1.fq") <(awk 'NR%4==2' "$W/pp1.fq") <(awk 'NR%4==0' "$W/pp1.fq") \
	    <(awk 'NR%4==2' "$W/pp2.fq" | revcomp) <(awk 'NR%4==0' "$W/pp2.fq" | rev) \
	| awk -F'\t' -v OFS='\t' '{ n=$1; sub(/^@/,"",n); sub(/\/1$/,"",n); p=n; sub(/^f/,"",p); sub(/-.*/,"",p);
	    print n, 99, "testchr", p, 60, "60M", "=", p+90, 150, $2, $3;
	    print n, 147, "testchr", p+90, 60, "60M", "=", p, -150, $4, $5 }'
    } > "$W/pp.sam"
    samtools sort -o "$W/pp.bam" "$W/pp.sam" 2>/dev/null
    printf 'testchr\t0\t20000\n' > "$W/pp.bed"
    run garg-pp-prof "$SRCDIR/seqProf" -r "$IN/endo/endo.1.fa" -b "$W/pp.bed" -o "$W/myprof" "$W/pp.bam"
    if [ "$RC" -ne 0 ] || [ ! -s "$W/myprofR2.txt" ]; then
	fail "seqProf profiles reads simulated by seqSim" "$(lasterr garg-pp-prof)"
	return
    fi
    pass "seqProf profiles reads simulated by seqSim"
    local PP="--comp 0,0,1 -n 200 -l 40 --seed 77"
    # the same profiles without an error model (whether or not seqProf wrote
    # one), with a hand-written one, and with seqProf's if it wrote one
    cp "$W/myprofR1.txt" "$W/noemR1.txt"; cp "$W/myprofR2.txt" "$W/noemR2.txt"
    cp "$W/myprofR1.txt" "$W/hemR1.txt"; cp "$W/myprofR2.txt" "$W/hemR2.txt"
    printf '#seqSim error model 1\nbases\tR1\t100\t100\t100\t100\nsubst\tR1\t1\t2\t3\t4\t5\t6\t7\t8\t9\t10\t11\t12\nins\tR1\t1\t1\ndel\tR1\t2\t1\nbases\tR2\t100\t100\t100\t100\nsubst\tR2\t1\t1\t1\t1\t1\t1\t1\t1\t1\t1\t1\t1\nins\tR2\ndel\tR2\n' > "$W/hemerrmodel.txt"
    for sm in $sims; do
	run garg-pp-em-$sm perl "$prog" --mock --sim $sm --profile-prefix "$W/hem" $PP -o "$W/ppm" "$IN"
	if [ $sm = seqsim ]; then
	    if [ "$RC" -eq 0 ] && grep 'src/seqSim ' "$W/garg-pp-em-$sm.err" | grep -q -- "-1 $W/hemR1.txt -2 $W/hemR2.txt .*--errmodel $W/hemerrmodel.txt "; then
		pass "--sim seqsim --profile-prefix P hands Perrmodel.txt to seqSim (--errmodel)"
	    else
		fail "--sim seqsim --profile-prefix P hands Perrmodel.txt to seqSim (--errmodel)" "$(lasterr garg-pp-em-$sm)"
	    fi
	else
	    if [ "$RC" -eq 0 ] && grep -q 'errmodel.txt is not used' "$W/garg-pp-em-$sm.err" && ! grep -q -- '--errmodel' "$W/garg-pp-em-$sm.err"; then
		pass "--sim art --profile-prefix P warns that Perrmodel.txt is not used"
	    else
		fail "--sim art --profile-prefix P warns that Perrmodel.txt is not used" "$(lasterr garg-pp-em-$sm)"
	    fi
	fi
	run garg-pp-noem-$sm perl "$prog" --mock --sim $sm --profile-prefix "$W/noem" $PP -o "$W/ppm" "$IN"
	if [ "$RC" -eq 0 ] && ! grep -q -- '--errmodel\|errmodel\.txt' "$W/garg-pp-noem-$sm.err"; then
	    pass "--sim $sm --profile-prefix without an error model file: no --errmodel, no warning"
	else
	    fail "--sim $sm --profile-prefix without an error model file: no --errmodel, no warning" "$(lasterr garg-pp-noem-$sm)"
	fi
    done
    run garg-pp-hem perl "$prog" --sim seqsim --profile-prefix "$W/hem" $PP -o "$W/pphem" "$IN"
    if [ "$RC" -eq 0 ] && grep -q "error model $W/hemerrmodel.txt: measured substitution types" "$W/garg-pp-hem.err"; then
	pass "  ... and seqSim simulates with it"
    else
	fail "  ... and seqSim simulates with it" "$(lasterr garg-pp-hem)"
    fi
    for sm in $sims; do
	run garg-pp-mock-$sm perl "$prog" --mock --sim $sm --profile-prefix "$W/myprof" $PP -o "$W/ppm" "$IN"
	if [ "$RC" -eq 0 ] && grep -q -- "-1 $W/myprofR1.txt -2 $W/myprofR2.txt .*-l 60 " "$W/garg-pp-mock-$sm.err" \
	   && ! grep -q -- ' -ss ' "$W/garg-pp-mock-$sm.err"; then
	    pass "--sim $sm --profile-prefix hands -1/-2 to the simulator, and the read length of the profiles"
	else
	    fail "--sim $sm --profile-prefix hands -1/-2 to the simulator, and the read length of the profiles" "$(lasterr garg-pp-mock-$sm)"
	fi
    done
    # a profile prefix with a space in it
    mkdir -p "$W/prof dir"
    cp "$W/myprofR1.txt" "$W/prof dir/my profR1.txt"; cp "$W/myprofR2.txt" "$W/prof dir/my profR2.txt"
    for sm in $sims; do
	run garg-pp-q-$sm perl "$prog" --mock --sim $sm --profile-prefix "$W/prof dir/my prof" $PP -o "$W/ppm" "$IN"
	if [ "$RC" -eq 0 ] && grep -qF -- "-1 '$W/prof dir/my profR1.txt' -2 '$W/prof dir/my profR2.txt'" "$W/garg-pp-q-$sm.err"; then
	    pass "--sim $sm --profile-prefix with a space in it: the profiles are quoted"
	else
	    fail "--sim $sm --profile-prefix with a space in it: the profiles are quoted" "$(lasterr garg-pp-q-$sm)"
	fi
    done
    run garg-pp-ss perl "$prog" --mock --profile-prefix "$W/myprof" -ss HS25 $PP -o "$W/ppm" "$IN"
    ne "--profile-prefix with -ss is refused" 0 "$RC"
    run garg-pp-none perl "$prog" --mock --profile-prefix "$W/nosuchprof" $PP -o "$W/ppm" "$IN"
    ne "--profile-prefix with missing files is refused" 0 "$RC"
    run garg-pp-long perl "$prog" --mock --profile-prefix "$W/myprof" -rl 61 $PP -o "$W/ppm" "$IN"
    ne "a read length beyond the profiles is refused" 0 "$RC"
    run garg-pp-ss1 perl "$prog" --sim seqsim --profile-prefix "$W/myprof" $PP -o "$W/ppss" "$IN"
    ok "a paired-end simulation with --profile-prefix runs (--sim seqsim)" "$RC" "$(lasterr garg-pp-ss1)"
    eq "  ... with 60bp reads" "60," \
       "$(gzip -cd "$W/ppss_s1.fq.gz" 2>/dev/null | awk 'NR%4==2{print length($0)}' | sort -n -u | tr '\n' ',')"
    if [ -s "$W/myproferrmodel.txt" ]; then
	if grep -q "error model $W/myproferrmodel.txt" "$W/garg-pp-ss1.err"; then
	    pass "  ... and seqProf's error model"
	else
	    fail "  ... and seqProf's error model" "$(lasterr garg-pp-ss1)"
	fi
    fi
    if [ -n "$HAVEART" ]; then
	# art_illumina has no error model: compared on the profiles alone
	run garg-pp-ss0 perl "$prog" --sim seqsim --profile-prefix "$W/noem" $PP -o "$W/ppss" "$IN"
	run garg-pp-art perl "$prog" --sim art --profile-prefix "$W/noem" $PP -o "$W/ppart" "$IN"
	eq "--profile-prefix: --sim art and --sim seqsim give the same reads" \
	   "$(gzip -cd "$W/ppart_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/ppart_s2.fq.gz" 2>/dev/null | md5sum)" \
	   "$(gzip -cd "$W/ppss_s1.fq.gz" 2>/dev/null | md5sum) $(gzip -cd "$W/ppss_s2.fq.gz" 2>/dev/null | md5sum)"
    fi
    run garg-pp-se perl "$prog" --sim seqsim --profile-prefix "$W/myprof" -se -rl 50 $PP -o "$W/ppse" "$IN"
    ok "single-end with --profile-prefix uses R1 only" "$RC" "$(lasterr garg-pp-se)"
    if grep -q -- '-2 ' "$W/garg-pp-se.err"; then fail "  ... no -2 for single-end reads"; else pass "  ... no -2 for single-end reads"; fi
}

#####################################################################

printf '%sgargammel test suite%s\n' "$CBOLD" "$COFF"
printf 'repository:  %s\n' "$GARGDIR"
printf 'working dir: %s%s\n' "$W" "$([ -n "$KEEP" ] && echo ' (kept)')"

setup_fixtures

for g in $TESTGROUPS; do
    wants "$g" || continue
    "test_$g"
done

printf '\n%s== summary%s\n' "$CBOLD" "$COFF"
printf '  %d passed, %d failed, %d skipped\n' "$NPASS" "$NFAIL" "$NSKIP"

if [ "$NFAIL" -gt 0 ]; then
    printf '\n%sfailed tests:%s%s\n' "$CRED" "$COFF" "$FAILED"
    exit 1
fi
exit 0
