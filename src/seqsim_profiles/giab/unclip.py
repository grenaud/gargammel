#!/usr/bin/env python3
"""Turn soft clips of a local alignment into ungapped matches (S -> M), for seqProf.

The clipped bases are then compared with the reference one by one, continuing the
alignment without gaps.  At the start of the read POS moves left; a record whose new
POS would fall before the contig start is left as is.  NM and MD are dropped.  SAM on
stdin, SAM on stdout; sort again afterwards.  Counts on stderr.
"""
import sys, re
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
n = dict(records=0, unclipped=0, skipped_contig_start=0)
for line in sys.stdin:
    if line[0] == "@":
        sys.stdout.write(line); continue
    n["records"] += 1
    f = line.rstrip("\n").split("\t")
    if int(f[1]) & 0x4 or "S" not in f[5]:
        sys.stdout.write(line); continue
    ops = [(int(l), o) for l, o in CIG.findall(f[5])]
    pos = int(f[3])
    if ops[0][1] == "S":
        if pos - ops[0][0] < 1:
            n["skipped_contig_start"] += 1; sys.stdout.write(line); continue
        pos -= ops[0][0]
    ops = [(l, "M" if o == "S" else o) for l, o in ops]
    out = []
    for l, o in ops:
        if out and out[-1][1] == o: out[-1] = (out[-1][0] + l, o)
        else: out.append((l, o))
    f[3] = str(pos); f[5] = "".join("%d%s" % lo for lo in out)
    f = f[:11] + [t for t in f[11:] if not (t.startswith("NM:i:") or t.startswith("MD:Z:"))]
    sys.stdout.write("\t".join(f) + "\n"); n["unclipped"] += 1
sys.stderr.write(" ".join("%s=%d" % kv for kv in n.items()) + "\n")
