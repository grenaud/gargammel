#!/usr/bin/env bash
#
# Differential test of gargammel.pl: runs the gargammel.pl of two trees over
# a matrix of options and seeds and checks that they leave byte-identical
# output directories (every file compared with cmp, gzip files included, so
# the compressed bytes too), the same stdout, the same exit code, and the
# same stderr once the paths of the trees and of the output directories are
# replaced by placeholders.
#
# Usage:  tests/speed/compare_pipeline.sh NEW_TREE BASELINE_TREE [WORKDIR]
#
#   NEW_TREE, BASELINE_TREE  gargammel checkouts with their programs built
#                            (gargammel.pl and src/fragSim, src/deamSim,
#                            src/seqSim, ...); this script builds nothing.
#   WORKDIR                  where the inputs and the runs go (default: a new
#                            directory under ${TMPDIR:-/tmp}); deleted at the
#                            end unless KEEP=1 or something differed.
#
# Environment: SEEDS (default "1 42 999 31337 2147483647"), TIMEOUT (seconds
# a run may take, default 600), CHR21 (a fasta
# whose start is cut into the test genomes, default the hg38 chr21 of the
# repository (testdata/chr21.fa) if it is there, random sequence otherwise), ONLY (a regular
# expression: run only the cases whose name matches it), NICE (default
# "nice -n 19").
#
# Every command runs under nice, one gargammel.pl at a time (each one runs at
# most 4 programs at once).  Exits 0 when every run matched, 1 otherwise.

set -u
export LC_ALL=C

if [ $# -lt 2 ]; then
    sed -n '2,/^$/p' "$0" | sed 's/^# \{0,1\}//'
    exit 2
fi

NEW=$(cd "$1" && pwd) || exit 2
BASE=$(cd "$2" && pwd) || exit 2
SEEDS=${SEEDS:-"1 42 999 31337 2147483647"}
NICE=${NICE:-"nice -n 19"}
ONLY=${ONLY:-}
TIMEOUT=${TIMEOUT:-600}
CHR21=${CHR21:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/testdata/chr21.fa}

for t in "$NEW" "$BASE"; do
    for p in gargammel.pl src/fragSim src/deamSim src/seqSim; do
	[ -e "$t/$p" ] || { echo "missing $t/$p (build the tree first)" >&2; exit 2; }
    done
done
for p in samtools perl gzip cmp; do
    command -v $p >/dev/null 2>&1 || { echo "$p is needed" >&2; exit 2; }
done

if [ $# -ge 3 ]; then
    WORK=$3
    mkdir -p "$WORK" || exit 2
else
    WORK=$(mktemp -d "${TMPDIR:-/tmp}/compare_pipeline.XXXXXX") || exit 2
fi
WORK=$(cd "$WORK" && pwd)
echo "work directory: $WORK"

HAVEART=""
if [ -x "$NEW/art_src_MountRainier/art_illumina" ] && [ -x "$BASE/art_src_MountRainier/art_illumina" ]; then
    HAVEART=1
fi

#####################################################################
# inputs
#####################################################################

IN=$WORK/inputs
rm -rf "$IN"
mkdir -p "$IN"

# A genome with lowercase (soft-masked) stretches and N runs: the start of
# chr21 after its leading Ns if it is there, random sequence otherwise.
# mkgenome OUT NAME:LEN[,NAME:LEN...] SEED OFFSET [SNPRATE]
mkgenome() {
    $NICE perl -e '
	my ($out, $spec, $seed, $off, $snp, $src) = @ARGV;
	srand($seed);
	my $pool = "";
	if (-e $src) {
	    open(my $fh, "<", $src) or die; <$fh>;
	    my $need = 5010000 + $off + 4000000;
	    while (my $l = <$fh>) { chomp $l; $pool .= $l; last if length($pool) > $need; }
	    close($fh);
	    $pool = substr($pool, 4990000 + $off);
	} else {
	    my @b = qw(A C G T); my @l = qw(a c g t);
	    while (length($pool) < 4000000) {
		my $r = rand();
		my $n = 50 + int(rand(3000));
		if    ($r < 0.05) { $pool .= "N" x $n; }
		elsif ($r < 0.35) { $pool .= join("", map { $l[int(rand(4))] } 1..$n); }
		else              { $pool .= join("", map { $b[int(rand(4))] } 1..$n); }
	    }
	}
	open(my $o, ">", $out) or die;
	my $pos = 0;
	foreach my $c (split(/,/, $spec)) {
	    my ($name, $len) = split(/:/, $c);
	    my $s = substr($pool, $pos, $len); $pos += $len;
	    if ($snp > 0) {
		my @b = qw(A C G T);
		for (my $i = 0; $i < length($s); $i++) {
		    substr($s, $i, 1) = $b[int(rand(4))] if (rand() < $snp && substr($s, $i, 1) ne "N");
		}
	    }
	    print $o ">$name\n";
	    for (my $i = 0; $i < length($s); $i += 60) { print $o substr($s, $i, 60), "\n"; }
	}
	close($o);
    ' "$1" "$2" "$3" "$4" "${5:-0}" "$CHR21"
}

# a bacterial genome: random, uppercase, with a short contig
mkbact() {
    $NICE perl -e '
	my ($out, $name, $len, $seed) = @ARGV; srand($seed);
	my @b = qw(A C G T);
	open(my $o, ">", $out) or die;
	foreach my $c ([$name."_1", $len], [$name."_2", 25], [$name."_3", int($len/3)]) {
	    my $s = join("", map { $b[int(rand(4))] } 1..$c->[1]);
	    print $o ">$c->[0]\n";
	    for (my $i = 0; $i < length($s); $i += 70) { print $o substr($s, $i, 70), "\n"; }
	}
    ' "$1" "$2" "$3" "$4"
}

# DA: haploid endogenous, two contaminant files (one with a 30bp contig,
# shorter than the fragments), three bacteria listed out of name order
mkdir -p "$IN/DA/endo" "$IN/DA/cont" "$IN/DA/bact"
mkgenome "$IN/DA/endo/endo.fa" chrE:2500000 1 0
mkgenome "$IN/DA/cont/c1.fa" cA:800000,cShort:30,cB:300000 2 2600000
mkgenome "$IN/DA/cont/c2.fa" cC:400000 3 3800000
mkbact "$IN/DA/bact/g1.fa" g1 200000 11
mkbact "$IN/DA/bact/g2.fa" g2 300000 12
mkbact "$IN/DA/bact/g3.fa" g3 100000 13
printf 'g2.fa\t0.5\ng1.fa\t0.3\ng3.fa\t0.2\n' > "$IN/DA/bact/list"

# DD: diploid endogenous (two haplotypes with the same contigs)
mkdir -p "$IN/DD/endo" "$IN/DD/cont" "$IN/DD/bact"
mkgenome "$IN/DD/endo/hap1.fa" chrA:900000,chrB:600000 4 0
mkgenome "$IN/DD/endo/hap2.fa" chrA:900000,chrB:600000 4 0 0.002
cp "$IN/DA/cont/c2.fa" "$IN/DD/cont/"
cp "$IN/DA/bact/g1.fa" "$IN/DD/bact/"
printf 'g1.fa\t1.0\n' > "$IN/DD/bact/list"

# DM: three haploid cells; DMD: two diploid cells
mkdir -p "$IN/DM/cont" "$IN/DM/bact" "$IN/DMD/cont" "$IN/DMD/bact"
for c in 0 1 2; do
    mkdir -p "$IN/DM/endo/C$c"
    mkgenome "$IN/DM/endo/C$c/cell.fa" chrM:700000 5 0 0.00$((c+1))
done
for c in 0 1; do
    mkdir -p "$IN/DMD/endo/C$c"
    mkgenome "$IN/DMD/endo/C$c/a.fa" chrA:500000 6 0 0.00$((c+1))
    mkgenome "$IN/DMD/endo/C$c/b.fa" chrA:500000 6 0 0.00$((c+3))
done
for d in DM DMD; do
    cp "$IN/DA/cont/c1.fa" "$IN/DA/cont/c2.fa" "$IN/$d/cont/"
    cp "$IN/DA/bact/g1.fa" "$IN/DA/bact/g2.fa" "$IN/DA/bact/g3.fa" "$IN/DA/bact/list" "$IN/$d/bact/"
done

# DE: an empty contaminant fasta (fragSim fails on it, which the pipeline
# does not stop for) next to a real one
mkdir -p "$IN/DE/endo" "$IN/DE/cont" "$IN/DE/bact"
cp "$IN/DA/endo/endo.fa" "$IN/DE/endo/"
: > "$IN/DE/cont/a_empty.fa"
cp "$IN/DA/cont/c2.fa" "$IN/DE/cont/"
cp "$IN/DA/bact/g1.fa" "$IN/DE/bact/"
printf 'g1.fa\t1.0\n' > "$IN/DE/bact/list"

# DNL: bacteria without the bact/list that gives their shares
mkdir -p "$IN/DNL"
cp -r "$IN/DA/endo" "$IN/DA/cont" "$IN/DA/bact" "$IN/DNL/"
rm "$IN/DNL/bact/list"

# DQ: DA in a directory with a space in its name
mkdir -p "$IN/D Q"
cp -r "$IN/DA/endo" "$IN/DA/cont" "$IN/DA/bact" "$IN/D Q/"

# index everything now, so that no run has to
find "$IN" -name '*.fa' -size +0 | while read -r f; do $NICE samtools faidx "$f" || exit 2; done
: > "$IN/DE/cont/a_empty.fa.fai"

# size files, damage files, quality profiles
SIZEFREQ="$IN/sizefreq.size.gz"; cp "$BASE/src/sizefreq.size.gz" "$SIZEFREQ"
SIZEDIST="$IN/sizedist.size.gz"; cp "$BASE/src/sizedist.size.gz" "$SIZEDIST"
MAT="$IN/mat"; mkdir -p "$MAT"; cp "$BASE"/src/matrices/*.dat "$MAT/"
MIS="$IN/misincorporation.txt"; cp "$BASE/examplesMapDamage/results_LaBrana/misincorporation.txt" "$MIS"
MIS2="$IN/misincorporation2.txt"; cp "$BASE/examplesMapDamage/results_Ust_Ishim/misincorporation.txt" "$MIS2"
DNACOMP="$IN/dnacomp.txt"; cp "$BASE/src/dnacomp.txt" "$DNACOMP"
BADMIS="$IN/bad_misincorporation.txt"; printf 'garbage\nnot a mapDamage file\n' > "$BADMIS"
PROF="$IN/prof/my"; mkdir -p "$IN/prof"
cp "$BASE/src/seqsim_profiles/EmpR75R1.txt" "${PROF}R1.txt"
cp "$BASE/src/seqsim_profiles/EmpR75R2.txt" "${PROF}R2.txt"
PROFSE="$IN/prof/se"
cp "$BASE/src/seqsim_profiles/EmpR50R1.txt" "${PROFSE}R1.txt"

#####################################################################
# running and comparing
#####################################################################

NRUN=0
NFAIL=0
NCASE=0
FAILED=""

# the stderr of a run, with the paths of its tree and output directory
# replaced by placeholders
normerr() {
    perl -pe 'BEGIN { $t = shift; $o = shift; } s/\Q$t\E/TREE/g; s/\Q$o\E/OUTDIR/g;' "$2" "$3" < "$1"
}

# A gzip that fails, after reading all of its input, when it writes to a
# file whose name ends with $FAKEGZIP_FAIL, and is the real gzip otherwise:
# a stage that fails the same way in every run, to check how failures are
# reported.
REALGZIP=$(command -v gzip)
mkdir -p "$WORK/fakebin"
cat > "$WORK/fakebin/gzip" <<EOF2
#!/usr/bin/env bash
out=\$(readlink /proc/\$\$/fd/1 2>/dev/null)
if [ -n "\${FAKEGZIP_FAIL:-}" ] && [ "\${out%\$FAKEGZIP_FAIL}" != "\$out" ]; then
    cat > /dev/null
    echo "gzip: simulated write error" >&2
    exit 1
fi
exec "$REALGZIP" "\$@"
EOF2
chmod +x "$WORK/fakebin/gzip"

# The same, with the lines that follow each "running cmd" line sorted: the
# programs of one pipeline (fragSim and gzip, or fragSim and bash reporting
# that it cannot write the output) write to stderr at the same time, so the
# order of their lines can change from one run to the next, the baseline's
# included.  The commands must still come in the same order.
normerr_blocks() {
    normerr "$@" | perl -ne '
	if (/^running cmd /) { print sort @b; @b = (); print; } else { push @b, $_; }
	END { print sort @b; }'
}

# one run of gargammel.pl from the tree $1 into the directory $2, with the
# failing gzip if FAIL is set
garg() {
    local tree=$1 dir=$2; shift 2
    if [ -n "${FAIL:-}" ]; then
	( cd "$dir" && PATH="$WORK/fakebin:$PATH" FAKEGZIP_FAIL="$FAIL" timeout "$TIMEOUT" $NICE perl "$tree/gargammel.pl" "$@" > "$dir.out" 2> "$dir.err"; echo $? > "$dir.rc" )
    else
	( cd "$dir" && timeout "$TIMEOUT" $NICE perl "$tree/gargammel.pl" "$@" > "$dir.out" 2> "$dir.err"; echo $? > "$dir.rc" )
    fi
}

# compare the runs in $1 (baseline) and $2 (new)
same_runs() {
    local a=$1 b=$2 why="" f
    [ "$(cat "$a.rc")" = "$(cat "$b.rc")" ] || why="$why exit code $(cat "$a.rc") vs $(cat "$b.rc");"
    if ! cmp -s <(normerr "$a.out" "$BASE" "$a") <(normerr "$b.out" "$NEW" "$b"); then
	why="$why stdout differs;"
    fi
    if ! cmp -s <(normerr "$a.err" "$BASE" "$a") <(normerr "$b.err" "$NEW" "$b"); then
	if cmp -s <(normerr_blocks "$a.err" "$BASE" "$a") <(normerr_blocks "$b.err" "$NEW" "$b"); then
	    echo "note  $(basename "$a"): stderr lines of one command interleaved differently (same lines, same commands in the same order)" >&2
	else
	    why="$why stderr differs;"
	fi
    fi
    if [ "$(cd "$a" && find . | sort)" != "$(cd "$b" && find . | sort)" ]; then
	why="$why different files: $(diff <(cd "$a" && find . | sort) <(cd "$b" && find . | sort) | grep '^[<>]' | tr '\n' ' ');"
    fi
    while IFS= read -r f; do
	if [ -f "$a/$f" ] && [ -f "$b/$f" ]; then
	    cmp -s "$a/$f" "$b/$f" || why="$why $f differs;"
	fi
    done < <(cd "$a" && find . -type f | sort)
    if [ -n "$why" ]; then
	echo "$why"
	return 1
    fi
    return 0
}

# case NAME DATASET SETUP ARGS...
#   SETUP: "" (empty output directory), "prefill" (stale files of the same
#   names in it), "rofile" (a read-only stale .e.fa.gz), "nodir" (-o into a
#   directory that does not exist), "fail:SUFFIX" (gzip fails when it
#   writes to the output file whose name ends with SUFFIX), "devnull:SUFFIX"
#   (that output file is a symbolic link to /dev/null), "hardlink:S1:S2"
#   (the output files ending with S1 and S2 are one file, stale).  Every run
#   is seeded.  The output prefix is OUTDIR/sim unless ARGS has its own -o
#   with the word OUTDIR in it.
case_() {
    local name=$1 data=$2 setup=$3; shift 3
    if [ -n "$ONLY" ] && ! [[ $name =~ $ONLY ]]; then return; fi
    NCASE=$((NCASE+1))
    local seed tag dir okseeds=0 rcs=""
    for seed in $SEEDS; do
	local -a args=()
	local hasout=""
	for a in "$@"; do
	    case "$a" in *OUTDIR*) hasout=1;; esac
	    args+=("$a")
	done
	for tag in base new; do
	    local tree=$BASE; [ $tag = new ] && tree=$NEW
	    dir=$WORK/runs/$name.$seed.$tag
	    rm -rf "$dir" "$dir.out" "$dir.err" "$dir.rc"
	    mkdir -p "$dir"
	    local -a targs=()
	    for a in "${args[@]}"; do targs+=("${a//OUTDIR/$dir}"); done
	    local prefix="$dir/sim"
	    case "$setup" in
		prefill)
		    for s in .e.fa.gz .c.fa.gz .b.fa.gz _d.fa.gz _s1.fq.gz _s2.fq.gz _s.fq.gz; do
			echo "stale" > "$prefix$s"
		    done;;
		rofile)
		    echo "stale" > "$prefix.e.fa.gz"; chmod a-w "$prefix.e.fa.gz";;
		nodir)
		    prefix="$dir/nosuchdir/sim";;
		devnull:*)
		    ln -s /dev/null "$prefix${setup#devnull:}";;
		hardlink:*)
		    local s12=${setup#hardlink:}
		    echo "stale" > "$prefix${s12%%:*}"; ln "$prefix${s12%%:*}" "$prefix${s12#*:}";;
	    esac
	    local FAIL=""
	    case "$setup" in fail:*) FAIL=${setup#fail:};; esac
	    if [ -n "$hasout" ]; then
		garg "$tree" "$dir" "${targs[@]}" --seed "$seed" "$IN/$data"
	    else
		garg "$tree" "$dir" "${targs[@]}" --seed "$seed" -o "$prefix" "$IN/$data"
	    fi
	done
	NRUN=$((NRUN+1))
	rcs="$rcs $(cat "$WORK/runs/$name.$seed.base.rc")"
	if [ "$(cat "$WORK/runs/$name.$seed.base.rc")" = 124 ]; then
	    echo "TIMEOUT  $name --seed $seed: the baseline did not finish in $TIMEOUT s"
	fi
	local why
	if why=$(same_runs "$WORK/runs/$name.$seed.base" "$WORK/runs/$name.$seed.new"); then
	    okseeds=$((okseeds+1))
	    chmod -R u+w "$WORK/runs/$name.$seed.base" "$WORK/runs/$name.$seed.new"
	    rm -rf "$WORK/runs/$name.$seed".*
	else
	    NFAIL=$((NFAIL+1))
	    FAILED="$FAILED $name.$seed"
	    echo "DIFF  $name --seed $seed:$why"
	fi
    done
    printf '%-28s %s/%s seeds identical (exit codes:%s)\n' "$name" "$okseeds" "$(echo $SEEDS | wc -w)" "$rcs"
}

DMG="-damage 0.03,0.4,0.01,0.3"
mkdir -p "$WORK/runs"

# --- the three groups, the damage models, the fragment sizes ---------------
case_ endo_nodamage        DA "" --comp 0,0,1 -n 3000 -l 40
case_ three_damage_f       DA "" --comp 0.1,0.05,0.85 -n 5000 -f "$SIZEFREQ" $DMG
case_ three_mapdamage_s    DA "" --comp 0.2,0.3,0.5 -n 4000 -s "$SIZEDIST" -mapdamage "$MIS" double
case_ three_mapdamage_ss   DA "" --comp 0.2,0.3,0.5 -n 3000 -l 45 -mapdamage "$MIS2" single
case_ three_matfile_loc    DA "" --comp 0.3,0.3,0.4 -n 3000 --loc 4.1 --scale 0.36 -matfile "$MAT/single-"
case_ three_nodamage       DA "" --comp 0.25,0.25,0.5 -n 3000 -l 50
case_ bact_only            DA "" --comp 1,0,0 -n 2000 -l 50
case_ bact_only_damage     DA "" --comp 1,0,0 -n 2000 -l 50 $DMG
case_ cont_only            DA "" --comp 0,1,0 -n 2000 -l 50 $DMG
case_ no_endo_damage       DA "" --comp 0.5,0.5,0 -n 2000 -l 40 $DMG
case_ no_bact              DA "" --comp 0,0.4,0.6 -n 2000 -l 40 $DMG
case_ damagelegacy         DA "" --comp 0.1,0.1,0.8 -n 2000 -l 40 $DMG -damagelegacy
case_ minmax_size          DA "" --comp 0.1,0.1,0.8 -n 2000 -f "$SIZEFREQ" --minsize 30 --maxsize 80 $DMG
case_ per_group_damage     DA "" --comp 0.2,0.3,0.5 -n 3000 -l 40 -damagee 0.03,0.4,0.01,0.3 -damageb 0.02,0.3,0.02,0.4 -damagec 0.01,0.2,0.01,0.1
case_ per_group_mixed      DA "" --comp 0.2,0.3,0.5 -n 3000 -l 40 -mapdamagee "$MIS" single -matfileb "$MAT/double-"
case_ per_group_cont_only  DA "" --comp 0.2,0.3,0.5 -n 3000 -l 40 -matfilec "$MAT/single-"
case_ misincorporation     DA "" --comp 0.2,0.2,0.6 -n 3000 -l 40 --misince "$DNACOMP" --misincc "$DNACOMP" --misincb "$DNACOMP" --distmis 2 $DMG
case_ misincorporation_dip DD "" --comp 0.2,0.2,0.6 -n 3000 -l 40 --misince "$DNACOMP"
case_ methylation          DA "" --comp 0.2,0.2,0.6 -n 3000 -l 40 --methyl -matfilenonmeth "$MAT/single-" -matfilemeth "$MAT/double-"
case_ coverage             DA "" -c 0.05 --comp 0.1,0.1,0.8 -l 40 $DMG
case_ coverage_se          DA "" -c 0.05 --comp 0.1,0.1,0.8 -l 100 -se -rl 50
case_ uniq                 DA "" --comp 0.3,0.3,0.4 -n 3000 -l 40 -uniq $DMG
case_ adapters_with_N      DA "" --comp 0.1,0.1,0.8 -n 1000 -l 40 -fa AGATCNNNNGGAAGAGC -sa agatcnnnnnagcgtcg

# --- sequencing --------------------------------------------------------------
case_ single_end           DA "" --comp 0,0.1,0.9 -n 2000 -l 40 -se -rl 60
case_ hs20_noindel_qs      DA "" --comp 0.1,0.1,0.8 -n 2000 -f "$SIZEFREQ" -rl 100 -ss HS20 --noindel -qs 5 -qs2 -3 $DMG
case_ qs_high              DA "" --comp 0,0,1 -n 1000 -l 60 -qs 60 -qs2 93
case_ msv3_long            DA "" --comp 0,0.2,0.8 -n 1000 -l 300 -ss MSv3 -rl 250
case_ ga1_default_rl       DA "" -ss GA1 --comp 0,0,1 -n 1000 -l 35
case_ mins_se              DA "" -ss MinS -se --comp 0,0,1 -n 1000 -l 35
case_ hsxn                 DA "" -ss HSXn --comp 0.1,0.1,0.8 -n 1000 -l 80 $DMG
case_ profile_prefix       DA "" --profile-prefix "$PROF" --comp 0.1,0.1,0.8 -n 2000 -l 40 $DMG
case_ profile_prefix_se    DA "" --profile-prefix "$PROFSE" -se --comp 0.1,0.1,0.8 -n 2000 -l 40
case_ sim_seqsim           DA "" --sim seqsim --comp 0.1,0.1,0.8 -n 2000 -l 40 $DMG
if [ -n "$HAVEART" ]; then
    case_ sim_art          DA "" --sim art --comp 0.1,0.1,0.8 -n 2000 -l 40 $DMG
    case_ sim_art_se       DA "" --sim art -se -rl 60 --comp 0,0.2,0.8 -n 2000 -l 40
else
    echo "--sim art: skipped, art_illumina is not built in both trees"
fi

# --- --threads ---------------------------------------------------------------
for t in 1 2 3 4; do
    case_ threads_$t       DA "" --threads $t --comp 0.1,0.05,0.85 -n 5000 -f "$SIZEFREQ" $DMG
    case_ threads_${t}_nodmg DD "" --threads $t --comp 0.2,0.2,0.6 -n 3000 -l 40
done

# --- diploid, several cells --------------------------------------------------
case_ diploid_damage       DD "" --comp 0.1,0.1,0.8 -n 3000 -l 40 $DMG
case_ diploid_nodamage     DD "" --comp 0,0,1 -n 3000 -l 40
case_ diploid_uniq         DD "" --comp 0,0,1 -n 3000 -l 40 -uniq $DMG
case_ diploid_coverage     DD "" -c 0.1 --comp 0.1,0.1,0.8 -l 40
case_ cells_haploid_damage DM "" --comp 0.1,0.1,0.8 -n 3000 -l 40 $DMG
case_ cells_haploid_nodmg  DM "" --comp 0.1,0.1,0.8 -n 3000 -l 40
case_ cells_diploid_damage DMD "" --comp 0.1,0.1,0.8 -n 3000 -l 40 $DMG
case_ cells_diploid_nodmg  DMD "" --comp 0,0,1 -n 3000 -l 40

# --- larger runs, where the concurrent stages stream a lot of data -----------
case_ large_damage         DA "" --comp 0.1,0.05,0.85 -n 100000 -f "$SIZEFREQ" $DMG
case_ large_nodamage_dip   DD "" --comp 0.1,0.1,0.8 -n 60000 -l 60
case_ large_cells          DMD "" --comp 0.2,0.1,0.7 -n 60000 -f "$SIZEFREQ" -matfile "$MAT/double-"

# --- failures inside the pipeline that it does not stop for -------------------
case_ fragsim_fails        DE "" --comp 0.1,0.5,0.4 -n 2000 -l 40 $DMG
case_ fragsim_fails_nodmg  DE "" --comp 0,1,0 -n 2000 -l 40
case_ deamsim_fails        DA "" --comp 0.2,0.2,0.6 -n 2000 -l 40 -mapdamage "$BADMIS" double
case_ deamsim_fails_c      DA "" --comp 0.2,0.2,0.6 -n 2000 -l 40 -mapdamagec "$BADMIS" double -damagee 0.03,0.4,0.01,0.3

# --- names, stale outputs, --mock ---------------------------------------------
case_ quoted_names         "D Q" "" --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG -o "OUTDIR/it's a run"
case_ stale_outputs        DA prefill --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ stale_outputs_se     DA prefill --comp 0.2,0.2,0.6 -n 2000 -l 40 -se
case_ devnull_e_nodmg      DA devnull:.e.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ devnull_e_nodmg_t1   DA devnull:.e.fa.gz --threads 1 --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ devnull_d_damage     DA devnull:_d.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ hardlink_e_b_nodmg   DA hardlink:.e.fa.gz:.b.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ hardlink_e_b_nodmg_t1 DA hardlink:.e.fa.gz:.b.fa.gz --threads 1 --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ mock                 DA "" --mock --comp 0.1,0.05,0.85 -n 5000 -f "$SIZEFREQ" $DMG
case_ mock_cells           DMD "" --mock --comp 0.1,0.1,0.8 -n 3000 -l 40

# --- errors ------------------------------------------------------------------
case_ err_gzip_fails_e     DA fail:.e.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ err_gzip_fails_c2    DA fail:.c.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ err_gzip_fails_b     DA fail:.b.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ err_gzip_fails_d     DA fail:_d.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ err_gzip_fails_d_dip DD fail:_d.fa.gz --comp 0.2,0.2,0.6 -n 2000 -l 40
case_ err_readonly_output  DA rofile --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG
case_ err_no_output_dir    DA nodir --comp 0.2,0.2,0.6 -n 2000 -l 40 $DMG -o OUTDIR/nosuchdir/sim
case_ err_comp_sum         DA "" --comp 0.2,0.2,0.2 -n 2000
case_ err_comp_fields      DA "" --comp 0.2,0.8 -n 2000
case_ err_qs               DA "" -qs 100 -n 2000
case_ err_qs2_se           DA "" -se -qs2 3 -n 2000
case_ err_sim              DA "" --sim foo -n 2000
case_ err_threads0         DA "" --threads 0 -n 2000
case_ err_ss               DA "" -ss XYZ -n 2000
case_ err_rl_too_long      DA "" -ss NS50 -rl 76 -n 2000
case_ err_rl_zero          DA "" -rl 0 -n 200 -l 40
case_ err_mins_pe          DA "" -ss MinS -n 2000
case_ err_damage_args      DA "" -damage 0.1,0.2 -n 2000
case_ err_matfile_missing  DA "" -matfile "$IN/nosuch-" -n 2000
case_ err_l_and_s          DA "" -l 50 -s "$SIZEDIST" -n 2000
case_ err_missing_input    nosuchdir "" -n 2000
case_ err_bad_option       DA "" --nosuchoption -n 2000
case_ err_profile_and_ss   DA "" --profile-prefix "$PROF" -ss HS25 -n 2000
case_ err_bact_no_list     DNL "" --comp 0.5,0,0.5 -n 2000 -l 40
case_ no_bact_no_list      DNL "" --comp 0,0.5,0.5 -n 2000 -l 40 $DMG
case_ empty_endo_dir       DE "" --comp 0,0,1 -n 0 -l 40

echo
echo "$NCASE configurations, $NRUN comparisons (baseline vs new), $NFAIL with a difference"
if [ $NFAIL -ne 0 ]; then
    echo "differences:$FAILED"
    echo "the runs that differ are kept in $WORK/runs"
    exit 1
fi
if [ -z "${KEEP:-}" ] && [ $# -lt 3 ]; then
    rm -rf "$WORK"
fi
exit 0
