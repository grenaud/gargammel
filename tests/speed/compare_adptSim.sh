#!/usr/bin/env bash
#
# Differential test for adptSim: runs a new and a baseline adptSim binary over
# a matrix of options, inputs and seeds and checks that every output (stdout,
# stderr, the exit code and each output file, compressed ones included) is
# byte-for-byte identical, with cmp.  It builds nothing.
#
# usage: tests/speed/compare_adptSim.sh NEW_adptSim BASELINE_adptSim [WORKDIR]
#
#   NEW_adptSim, BASELINE_adptSim  the two binaries to compare
#   WORKDIR                        scratch directory (default: a new mktemp -d
#                                  directory, removed at the end)
#
# The BAM input for -bs/-bp is made with the fragSim found next to the baseline
# binary (or in $FRAGSIM); without one those cases are skipped, and said so.
# The fragments are cut from $CHR (default: testdata/chr21.fa at the top of the repository),
# or from a sequence generated with awk if that file does not exist.
#
# Both binaries are run with the same argv[0] ("adptSim", through exec -a), as
# adptSim prints it on stderr and in the @PG line of the BAM header.  Progress
# lines ("Produced ...") are compared too; they are identical anyway.
#
# Exit status: 0 if every case matched, 1 otherwise.

set -u

NEW=${1:?usage: $0 NEW_adptSim BASELINE_adptSim [WORKDIR]}
BASE=${2:?usage: $0 NEW_adptSim BASELINE_adptSim [WORKDIR]}
NEW=$(readlink -f "$NEW")
BASE=$(readlink -f "$BASE")
[ -x "$NEW" ]  || { echo "not executable: $NEW"  >&2; exit 2; }
[ -x "$BASE" ] || { echo "not executable: $BASE" >&2; exit 2; }

if [ $# -ge 3 ]; then
    W=$3; mkdir -p "$W"; CLEAN=0
else
    W=$(mktemp -d); CLEAN=1
fi
W=$(readlink -f "$W")

CHR=${CHR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/testdata/chr21.fa}
FRAGSIM=${FRAGSIM:-$(dirname "$BASE")/fragSim}

NICE="nice -n 19"
SEEDS="1 7 42 1234 99999"

npass=0; nfail=0; nskip=0
failures=()

IN=$W/in
mkdir -p "$IN"

######################################################################
# inputs
######################################################################

# a sequence to cut fragments from: 400 kb of chr21 after the leading N run
# (soft-masked, so it has lowercase bases), then the 200 kb where the leading
# N run of chr21 ends
if [ -s "$CHR" ]; then
    { awk 'NR>1' "$CHR" | tr -d '\n' | cut -c 20000001-20400000 | tr -d '\n'
      awk 'NR>1' "$CHR" | tr -d '\n' | cut -c 4900001-5100000
    } > "$IN/src.txt"
else
    awk 'BEGIN{srand(5); s="ACGTacgtN"; for(i=0;i<600000;i++) printf "%s", substr(s, int(rand()*9)+1, 1)}' > "$IN/src.txt"
fi
echo >> "$IN/src.txt"

# frag_mix.fa: fragments of 1..300 bp, lowercase and N kept, one line each
awk -v n=6000 'BEGIN{srand(11)} {s=$0} END{
    L=length(s);
    for(i=0;i<n;i++){
	len=int(rand()*rand()*300)+1;
	p=int(rand()*(L-len))+1;
	printf(">frag%d:%d:%d\n%s\n", i, p, len, substr(s,p,len));
    }}' "$IN/src.txt" > "$IN/frag_mix.fa"

# frag_up.fa: the same in uppercase without Ns (no lowercase input path)
awk 'NR%2==0{gsub(/[Nn]/,"A"); $0=toupper($0)} {print}' "$IN/frag_mix.fa" > "$IN/frag_up.fa"

# frag_long.fa: every fragment longer than all the read lengths below
awk -v n=2000 'BEGIN{srand(13)} {s=$0} END{
    L=length(s);
    for(i=0;i<n;i++){
	len=300+int(rand()*200);
	p=int(rand()*(L-len))+1;
	printf(">long%d\n%s\n", i, substr(s,p,len));
    }}' "$IN/src.txt" > "$IN/frag_long.fa"

# frag_big.fa: 210000 fragments, enough for the progress lines on stderr
awk -v n=210000 'BEGIN{srand(17)} {s=$0} END{
    L=length(s);
    for(i=0;i<n;i++){
	len=int(rand()*120)+20;
	p=int(rand()*(L-len))+1;
	printf(">big%d\n%s\n", i, substr(s,p,len));
    }}' "$IN/src.txt" > "$IN/frag_big.fa"

# multi-line records (wrapped at 7 and 60), empty lines, empty records, a
# first line without '>' would be a parse error and has its own case
awk 'NR%2==1{print; next} {s=$0; w=(NR%4==0)?7:60; while(length(s)>w){print substr(s,1,w); s=substr(s,w+1)} print s; if(NR%10==0) print ""}' \
    "$IN/frag_mix.fa" | head -n 3000 > "$IN/multiline.fa"
printf '>emptyseq1\n>emptyseq2\n\n>x\nACGT\n>emptylast\n' >> "$IN/multiline.fa"

printf '>a\nACGTN\n>b\nacgtn\n>c\nAC' > "$IN/no_newline.fa"
printf '\n>a\nACGT\n' > "$IN/first_empty.fa"
: > "$IN/empty.fa"
printf '>a\nACGT\n>b\nACRT\n>c\nAAAA\n' > "$IN/invalid.fa"
printf '>a\r\nACGT\r\n' > "$IN/crlf.fa"
printf 'ACGT\n>a\nACGT\n' > "$IN/noheader.fa"
printf '>only\n' > "$IN/headeronly.fa"
head -c 50000 "$IN/frag_mix.fa" > "$IN/truncated.fa"
cat "$IN/frag_big.fa" "$IN/invalid.fa" > "$IN/big_invalid.fa"

gzip -c -6 "$IN/frag_mix.fa"  > "$IN/frag_mix.fa.gz"
gzip -c -1 "$IN/frag_long.fa" > "$IN/frag_long.fa.gz"
# two gzip members back to back
{ head -n 2000 "$IN/frag_up.fa" | gzip -c; tail -n +2001 "$IN/frag_up.fa" | gzip -c; } > "$IN/frag_up.multimember.gz"
# a truncated gzip stream
gzip -c "$IN/frag_mix.fa" | head -c 30000 > "$IN/trunc.fa.gz"
# a gzip stream corrupted in the middle
gzip -c "$IN/frag_big.fa" > "$IN/big.fa.gz"
python3 - "$IN/big.fa.gz" "$IN/corrupt.fa.gz" <<'EOF' 2>/dev/null || cp "$IN/trunc.fa.gz" "$IN/corrupt.fa.gz"
import sys
d = bytearray(open(sys.argv[1], 'rb').read())
for i in range(200000, 200040):
    d[i] ^= 0x5a
open(sys.argv[2], 'wb').write(bytes(d))
EOF

HAVE_BAM=0
if [ -x "$FRAGSIM" ]; then
    { echo ">src"; cat "$IN/src.txt"; } > "$IN/src_fa.fa"
    srclen=$(head -n 1 "$IN/src.txt" | tr -d '\n' | wc -c)
    printf 'src\t%s\t5\t%s\t%s\n' "$srclen" "$srclen" "$((srclen+1))" > "$IN/src_fa.fa.fai"
    awk 'BEGIN{srand(3); for(i=0;i<3000;i++) print int(rand()*150)+20}' > "$IN/sizes.txt"
    $NICE "$FRAGSIM" -n 3000 --seed 5 -s "$IN/sizes.txt" -b "$IN/frags.bam" "$IN/src_fa.fa" >/dev/null 2>&1
    if [ -s "$IN/frags.bam" ]; then HAVE_BAM=1; fi
fi

######################################################################
# running and comparing
######################################################################

# run_one OUTDIR BIN STDIN ARGS... : runs BIN in OUTDIR with argv[0]=adptSim,
# its stdin from STDIN, and records stdout, stderr and the exit code.  With
# nice in front, exec -a would rename nice and not adptSim, so nice runs a
# wrapper that execs the binary under the name adptSim.
mkdir -p "$W/bin"
cat > "$W/bin/as_adptSim" <<'EOF'
#!/usr/bin/env bash
bin=$1; shift
exec -a adptSim "$bin" "$@"
EOF
chmod +x "$W/bin/as_adptSim"

run_one() {
    local d=$1 bin=$2 sin=$3; shift 3
    rm -rf "$d"; mkdir -p "$d"
    ( cd "$d" && $NICE "$W/bin/as_adptSim" "$bin" "$@" < "$sin" > stdout 2> stderr )
    echo $? > "$d/exit"
}

# compare NAME STDIN ARGS... : runs both binaries and compares every file
# they wrote (the same names in both directories, byte for byte)
compare() {
    local name=$1 sin=$2; shift 2
    local dn=$W/run/new dbb=$W/run/base
    run_one "$dn"  "$NEW"  "$sin" "$@"
    run_one "$dbb" "$BASE" "$sin" "$@"
    local ok=1 why=""
    local ln lb
    ln=$(cd "$dn" && ls -A | sort | tr '\n' ' ')
    lb=$(cd "$dbb" && ls -A | sort | tr '\n' ' ')
    if [ "$ln" != "$lb" ]; then
	ok=0; why="different files: new=[$ln] base=[$lb]"
    else
	local f
	for f in $lb; do
	    if ! cmp -s "$dn/$f" "$dbb/$f"; then
		ok=0; why="$why $f differs;"
	    fi
	done
    fi
    if [ $ok = 1 ]; then
	npass=$((npass+1))
    else
	nfail=$((nfail+1))
	failures+=("$name: $why")
	echo "FAIL $name: $why" >&2
	cp -r "$dn" "$W/fail.$nfail.new"; cp -r "$dbb" "$W/fail.$nfail.base"
    fi
}

NUL=/dev/null

echo "comparing $NEW against $BASE in $W" >&2

# --- usage and option errors ------------------------------------------------
compare "no args"                $NUL
compare "-h"                     $NUL -h
compare "--help"                 $NUL --help
compare "-help"                  $NUL -help
compare "unknown option"         $NUL -zz "$IN/frag_mix.fa"
compare "-rr without -fr"        $NUL -rr r.fa.gz "$IN/frag_mix.fa"
compare "-fr with -bs"           $NUL -fr f.fa.gz -bs o.bam "$IN/frag_mix.fa"
compare "-fr with -artp"         $NUL -fr f.fa.gz -artp a.fa "$IN/frag_mix.fa"
compare "-bp with -arts"         $NUL -bp o.bam -arts a.fa "$IN/frag_mix.fa"
compare "missing input"          $NUL -l 50 "$IN/does_not_exist.fa"
compare "missing input -artp"    $NUL -l 50 -artp a.fa "$IN/does_not_exist.fa"
compare "missing input -bs"      $NUL -bs o.bam "$IN/does_not_exist.bam"
compare "unwritable -fr"         $NUL -fr /nonexistent_dir/f.fa.gz "$IN/frag_mix.fa"
compare "unwritable -rr"         $NUL -fr f.fa.gz -rr /nonexistent_dir/r.fa.gz "$IN/frag_mix.fa"
compare "unwritable -artp"       $NUL -artp /nonexistent_dir/a.fa "$IN/frag_mix.fa"
compare "unwritable -artp gz"    $NUL -artp /nonexistent_dir/a.fa.gz "$IN/frag_mix.fa"
compare "directory as input"     $NUL -l 50 --seed 1 "$IN"

# --- the main matrix: every output mode x lengths x naming x seeds ----------
MODES=(
    "stdout|"
    "fr|-fr f.fa.gz"
    "frrr|-fr f.fa.gz -rr r.fa.gz"
    "frrr_plainnames|-fr f.fa -rr r.fa"
    "arts|-arts a.fa"
    "arts_gz|-arts a.fa.gz"
    "artp|-artp a.fa"
    "artp_gz|-artp a.fa.gz"
    "arts_artp|-arts a.fa -artp a.fa"
    "artp_arts_gz|-artp a.fa.gz -arts a.fa.gz"
)
NAMING=(
    "plain|"
    "name|-name"
    "tag|-tag _TG"
    "nametag|-name -tag XYZ"
)
for m in "${MODES[@]}"; do
    mn=${m%%|*}; ma=${m#*|}
    for l in 75 150; do
	for nm in "${NAMING[@]}"; do
	    nn=${nm%%|*}; na=${nm#*|}
	    for s in $SEEDS; do
		# shellcheck disable=SC2086
		compare "mix $mn -l $l $nn seed $s" $NUL $ma $na -l $l --seed $s "$IN/frag_mix.fa"
	    done
	done
    done
    for l in 0 1 20 50 100 250 -5; do
	for s in $SEEDS; do
	    # shellcheck disable=SC2086
	    compare "mix $mn -l $l -name seed $s" $NUL $ma -name -l $l --seed $s "$IN/frag_mix.fa"
	done
    done
    for s in $SEEDS; do
	# shellcheck disable=SC2086
	{
	compare "long $mn seed $s"          $NUL $ma -l 100 --seed $s "$IN/frag_long.fa"
	compare "up $mn seed $s"            $NUL $ma -l 125 --seed $s "$IN/frag_up.fa"
	compare "gz input $mn seed $s"      $NUL $ma -l 90 -name --seed $s "$IN/frag_mix.fa.gz"
	compare "multimember $mn seed $s"   $NUL $ma -l 90 --seed $s "$IN/frag_up.multimember.gz"
	compare "stdin $mn seed $s"         "$IN/frag_mix.fa" $ma -l 110 -name --seed $s /dev/stdin
	compare "stdin gz $mn seed $s"      "$IN/frag_long.fa.gz" $ma -l 80 --seed $s /dev/stdin
	compare "multiline $mn seed $s"     $NUL $ma -l 130 -name --seed $s "$IN/multiline.fa"
	compare "custom adapters $mn seed $s" $NUL $ma -f ACGTTT -s ggccaa -l 60 -name --seed $s "$IN/frag_mix.fa"
	compare "long adapters $mn seed $s" $NUL $ma -f "$(printf 'A%.0s' {1..300})" -s "$(printf 'C%.0s' {1..300})" -l 200 --seed $s "$IN/frag_mix.fa"
	compare "empty adapters $mn seed $s" $NUL $ma -f "" -s "" -l 90 -name --seed $s "$IN/frag_mix.fa"
	}
    done
    # shellcheck disable=SC2086
    {
    compare "big $mn"                $NUL $ma -l 100 --seed 3 "$IN/frag_big.fa"
    compare "empty input $mn"        $NUL $ma -l 75 --seed 3 "$IN/empty.fa"
    compare "empty stdin $mn"        $NUL $ma -l 75 --seed 3 /dev/stdin
    compare "no final newline $mn"   $NUL $ma -l 20 --seed 3 "$IN/no_newline.fa"
    compare "first line empty $mn"   $NUL $ma -l 20 --seed 3 "$IN/first_empty.fa"
    compare "header only $mn"        $NUL $ma -l 20 --seed 3 "$IN/headeronly.fa"
    compare "invalid base $mn"       $NUL $ma -l 50 --seed 3 "$IN/invalid.fa"
    compare "invalid base late $mn"  $NUL $ma -l 50 --seed 3 "$IN/big_invalid.fa"
    compare "crlf $mn"               $NUL $ma -l 50 --seed 3 "$IN/crlf.fa"
    compare "no header $mn"          $NUL $ma -l 50 --seed 3 "$IN/noheader.fa"
    compare "truncated fasta $mn"    $NUL $ma -l 50 --seed 3 "$IN/truncated.fa"
    compare "truncated gz $mn"       $NUL $ma -l 50 --seed 3 "$IN/trunc.fa.gz"
    compare "corrupt gz $mn"         $NUL $ma -l 50 --seed 3 "$IN/corrupt.fa.gz"
    compare "invalid -s adapter $mn" $NUL $ma -s ACGXT -l 50 --seed 3 "$IN/frag_mix.fa"
    compare "invalid -f adapter $mn" $NUL $ma -f ACGXT -l 50 --seed 3 "$IN/frag_mix.fa"
    compare "invalid -s late $mn"    $NUL $ma -s ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTXACGT -l 70 --seed 3 "$IN/frag_mix.fa"
    compare "no seed, no padding $mn" $NUL $ma -l 20 "$IN/frag_long.fa"
    }
done

# outputs to /dev/stdout, with stderr in the same file (2>&1 ordering of the
# progress lines and the final message)
for m in "-artp /dev/stdout" "-arts /dev/stdout" "-fr /dev/stdout" "-fr /dev/stdout -rr /dev/stdout" ""; do
    for s in 1 2 3 4 5; do
	dn=$W/run/new; dbb=$W/run/base
	for side in new base; do
	    if [ $side = new ]; then b=$NEW; d=$dn; else b=$BASE; d=$dbb; fi
	    rm -rf "$d"; mkdir -p "$d"
	    # shellcheck disable=SC2086
	    ( cd "$d" && $NICE "$W/bin/as_adptSim" "$b" $m -l 90 -name --seed $s "$IN/frag_big.fa" > both 2>&1 )
	    echo $? > "$d/exit"
	done
	if cmp -s "$dn/both" "$dbb/both" && cmp -s "$dn/exit" "$dbb/exit"; then
	    npass=$((npass+1))
	else
	    nfail=$((nfail+1)); failures+=("2>&1 $m seed $s"); echo "FAIL 2>&1 $m seed $s" >&2
	fi
    done
done

# --- BAM ---------------------------------------------------------------------
if [ $HAVE_BAM = 1 ]; then
    for bm in "-bs o.bam" "-bp o.bam" "-bs o.bam -u" "-bp o.bam -u"; do
	for l in 30 75 200; do
	    for nm in "${NAMING[@]}"; do
		na=${nm#*|}
		for s in $SEEDS; do
		    # shellcheck disable=SC2086
		    compare "bam $bm -l $l $na seed $s" $NUL $bm $na -l $l --seed $s "$IN/frags.bam"
		done
	    done
	done
	# shellcheck disable=SC2086
	compare "bam $bm custom adapters" $NUL $bm -f AC -s gt -l 120 --seed 9 "$IN/frags.bam"
	compare "bam $bm invalid -s"      $NUL $bm -s AXC -l 120 --seed 9 "$IN/frags.bam"
	compare "bam $bm fasta input"     $NUL $bm -l 50 --seed 9 "$IN/frag_mix.fa"
    done
else
    nskip=$((nskip+1))
    echo "SKIP BAM cases: no fragSim to make the BAM input ($FRAGSIM)" >&2
fi

echo "adptSim compare: $npass identical, $nfail different, $nskip skipped" >&2
if [ $nfail -gt 0 ]; then
    printf '  %s\n' "${failures[@]}" >&2
    echo "failing outputs kept in $W/fail.*" >&2
    exit 1
fi
[ $CLEAN = 1 ] && rm -rf "$W"
exit 0
