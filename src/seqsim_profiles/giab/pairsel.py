#!/usr/bin/env python3
"""Select the read pairs to profile, from an alignment given as name-grouped SAM
text on stdin (samtools collate | samtools view).

Keeps a pair when both primary records are mapped to the same contig, on
opposite strands, facing each other (FR), and the insert measured between the
UNCLIPPED 5' ends (soft and hard clips added back, so the measure does not
depend on how the aligner clipped) is at least the longer read's length plus
MARGIN and at most MAXINS.  Such a pair cannot contain adapter read-through, so
no adapter base is counted as a sequencing error when the reads are realigned
and their clipped ends compared with the reference (unclip.py).  The choice does not look
at mismatches, qualities or clips, so it does not favor good reads.

Writes the kept pairs as FASTQ in sequencing orientation (reverse-strand
records reverse-complemented back) to OUT1 and OUT2, and counts to stderr.

usage: pairsel.py OUT1.fq OUT2.fq [MARGIN=10] [MAXINS=2000]
"""
import sys, re

out1 = open(sys.argv[1], "w")
out2 = open(sys.argv[2], "w")
MARGIN = int(sys.argv[3]) if len(sys.argv) > 3 else 10
MAXINS = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
cnt = dict(names=0, pairs_kept=0, not_two_primaries=0, unmapped_or_other_contig=0,
           same_strand_or_RF=0, short_insert=0, long_insert=0)


def ends(f):
    """unclipped leftmost and rightmost reference coordinates (1-based)"""
    pos = int(f[3])
    cig = CIG.findall(f[5])
    lead = 0
    for n, op in cig:
        if op in "SH": lead += int(n)
        else: break
    trail = 0
    for n, op in reversed(cig):
        if op in "SH": trail += int(n)
        else: break
    span = sum(int(n) for n, op in cig if op in "MDN=X")
    return pos - lead, pos + span - 1 + trail


def fq(f):
    s, q = f[9], f[10]
    if int(f[1]) & 0x10:
        s = s.translate(COMP)[::-1]
        q = q[::-1]
    return "@%s\n%s\n+\n%s\n" % (f[0], s, q)


def handle(recs):
    cnt["names"] += 1
    prim = [f for f in recs if not (int(f[1]) & 0x900)]
    r1 = [f for f in prim if int(f[1]) & 0x40]
    r2 = [f for f in prim if int(f[1]) & 0x80]
    if len(prim) != 2 or len(r1) != 1 or len(r2) != 1:
        cnt["not_two_primaries"] += 1; return
    a, b = r1[0], r2[0]
    fa, fb = int(a[1]), int(b[1])
    if (fa & 0x4) or (fb & 0x4) or a[2] != b[2] or a[2] == "*":
        cnt["unmapped_or_other_contig"] += 1; return
    if bool(fa & 0x10) == bool(fb & 0x10):
        cnt["same_strand_or_RF"] += 1; return
    fwd, rev = (a, b) if not (fa & 0x10) else (b, a)
    fl, _ = ends(fwd)
    _, rr = ends(rev)
    ins = rr - fl + 1
    if ins <= 0:
        cnt["same_strand_or_RF"] += 1; return
    L = max(len(a[9]), len(b[9]))
    if ins < L + MARGIN:
        cnt["short_insert"] += 1; return
    if ins > MAXINS:
        cnt["long_insert"] += 1; return
    out1.write(fq(a)); out2.write(fq(b))
    cnt["pairs_kept"] += 1


cur, recs = None, []
for line in sys.stdin:
    if line[0] == "@": continue
    f = line.rstrip("\n").split("\t")
    if f[0] != cur:
        if recs: handle(recs)
        cur, recs = f[0], []
    recs.append(f)
if recs: handle(recs)
out1.close(); out2.close()
sys.stderr.write(" ".join("%s=%d" % kv for kv in cnt.items()) + "\n")
