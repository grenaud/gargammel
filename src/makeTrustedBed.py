#!/usr/bin/env python3
"""
makeTrustedBed.py: combines BED tracks (and VCF files) into the BED of
"trusted" regions that seqProf counts errors in: what every --include track
covers, minus everything an --exclude track or an --exclude-vcf variant
touches (padded by --pad bases on each side), restricted to --contigs, without
the pieces shorter than --min-len.

    makeTrustedBed.py --include mappable.bed.gz [--include callable.bed ...]
                      [--exclude segdups.bed.gz ...] [--exclude-vcf variants.vcf.gz ...]
                      [--genome ref.fa.fai] [--contigs chrX,chrM] [--pad 5]
                      [--min-len 100] [-o trusted.bed]

Without --include, the start is every contig of --genome (a .fai or any
"name<TAB>length" file).  Inputs may be gzipped.  BED coordinates are 0-based,
half-open; a VCF record excludes the reference bases it spans (POS to
POS+len(REF)-1).

Uses bedtools when it is on the PATH (faster and lighter on memory for
genome-wide tracks), otherwise the same operations in pure Python; the result
is the same either way.  --no-bedtools forces the Python code.

No data is downloaded: see the README section "Building a sequencing-error
profile from your own data" for where to get the tracks.
"""

import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile


def open_text(fn):
    if fn == '-':
        return sys.stdin
    with open(fn, 'rb') as f:
        magic = f.read(2)
    if magic == b'\x1f\x8b':
        return gzip.open(fn, 'rt')
    return open(fn)


def read_bed(fn, contigs):
    """{contig: sorted merged [(start, end)]}"""
    iv = {}
    with open_text(fn) as f:
        for n, line in enumerate(f, 1):
            if not line.strip() or line.startswith(('#', 'track', 'browser')):
                continue
            p = line.split()
            if len(p) < 3:
                sys.exit("%s line %d: fewer than 3 fields" % (fn, n))
            if contigs and p[0] not in contigs:
                continue
            try:
                s, e = int(p[1]), int(p[2])
            except ValueError:
                sys.exit("%s line %d: start/end are not integers" % (fn, n))
            if e > s:
                iv.setdefault(p[0], []).append((s, e))
    return {c: merge(v) for c, v in iv.items()}


def read_vcf(fn, contigs, pad):
    iv = {}
    with open_text(fn) as f:
        for line in f:
            if line.startswith('#'):
                continue
            p = line.split('\t', 5)
            if len(p) < 4 or (contigs and p[0] not in contigs):
                continue
            s = int(p[1]) - 1
            iv.setdefault(p[0], []).append((max(0, s - pad), s + len(p[3]) + pad))
    return {c: merge(v) for c, v in iv.items()}


def read_genome(fn, contigs):
    g = {}
    with open_text(fn) as f:
        for line in f:
            p = line.split('\t')
            if len(p) >= 2 and (not contigs or p[0] in contigs):
                g[p[0]] = int(p[1])
    return g


def merge(v):
    v.sort()
    out = []
    for s, e in v:
        if out and s <= out[-1][1]:
            if e > out[-1][1]:
                out[-1] = (out[-1][0], e)
        else:
            out.append((s, e))
    return out


def intersect(a, b):
    out = {}
    for c in a:
        if c not in b:
            continue
        x, y = a[c], b[c]
        i = j = 0
        r = []
        while i < len(x) and j < len(y):
            s = max(x[i][0], y[j][0])
            e = min(x[i][1], y[j][1])
            if s < e:
                r.append((s, e))
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        if r:
            out[c] = r
    return out


def subtract(a, b):
    out = {}
    for c, x in a.items():
        y = b.get(c, [])
        r = []
        j = 0
        for s, e in x:
            while j < len(y) and y[j][1] <= s:
                j += 1
            k = j
            cur = s
            while k < len(y) and y[k][0] < e:
                if y[k][0] > cur:
                    r.append((cur, y[k][0]))
                cur = max(cur, y[k][1])
                k += 1
            if cur < e:
                r.append((cur, e))
        if r:
            out[c] = r
    return out


def pad_all(iv, pad):
    if pad <= 0:
        return iv
    return {c: merge([(max(0, s - pad), e + pad) for s, e in v]) for c, v in iv.items()}


def total(iv):
    return sum(e - s for v in iv.values() for s, e in v)


# --- bedtools path -------------------------------------------------------

def run(cmd, out):
    with open(out, 'w') as f:
        subprocess.run(cmd, stdout=f, check=True)


def bedtools_path(args, contigs, tmp):
    """Writes each input as a sorted, merged, filtered, padded BED and lets
    bedtools intersect/subtract them.  Returns the result as a dict."""
    def prep(src, kind, n):
        raw = os.path.join(tmp, '%s%d.raw.bed' % (kind, n))
        with open(raw, 'w') as w:
            if kind == 'vcf':
                with open_text(src) as f:
                    for line in f:
                        if line.startswith('#'):
                            continue
                        p = line.split('\t', 5)
                        if len(p) < 4 or (contigs and p[0] not in contigs):
                            continue
                        s = int(p[1]) - 1
                        w.write('%s\t%d\t%d\n' % (p[0], max(0, s - args.pad), s + len(p[3]) + args.pad))
            else:
                pad = args.pad if kind == 'exc' else 0
                with open_text(src) as f:
                    for line in f:
                        if not line.strip() or line.startswith(('#', 'track', 'browser')):
                            continue
                        p = line.split()
                        if contigs and p[0] not in contigs:
                            continue
                        s, e = int(p[1]), int(p[2])
                        if e > s:
                            w.write('%s\t%d\t%d\n' % (p[0], max(0, s - pad), e + pad))
        srt = os.path.join(tmp, '%s%d.bed' % (kind, n))
        run(['bedtools', 'sort', '-i', raw], srt + '.s')
        run(['bedtools', 'merge', '-i', srt + '.s'], srt)
        return srt

    if args.include:
        cur = prep(args.include[0], 'inc', 0)
        for n, fn in enumerate(args.include[1:], 1):
            nxt = prep(fn, 'inc', n)
            out = os.path.join(tmp, 'cur%d.bed' % n)
            run(['bedtools', 'intersect', '-a', cur, '-b', nxt], out + '.u')
            run(['bedtools', 'sort', '-i', out + '.u'], out + '.s')
            run(['bedtools', 'merge', '-i', out + '.s'], out)
            cur = out
    else:
        cur = os.path.join(tmp, 'genome.bed')
        g = read_genome(args.genome, contigs)
        with open(cur, 'w') as w:
            for c in g:
                w.write('%s\t0\t%d\n' % (c, g[c]))
    excl = [prep(fn, 'exc', n) for n, fn in enumerate(args.exclude)]
    excl += [prep(fn, 'vcf', n) for n, fn in enumerate(args.exclude_vcf)]
    for n, x in enumerate(excl):
        out = os.path.join(tmp, 'sub%d.bed' % n)
        run(['bedtools', 'subtract', '-a', cur, '-b', x], out)
        cur = out
    res = {}
    with open(cur) as f:
        for line in f:
            p = line.split()
            res.setdefault(p[0], []).append((int(p[1]), int(p[2])))
    return {c: merge(v) for c, v in res.items()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[1], formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--include', action='append', default=[], metavar='BED',
                    help='regions to keep (several: their intersection), e.g. a mappability track')
    ap.add_argument('--exclude', action='append', default=[], metavar='BED',
                    help='regions to remove, e.g. segmental duplications, repeats, known variable sites')
    ap.add_argument('--exclude-vcf', action='append', default=[], metavar='VCF',
                    help='variants to remove, e.g. a population panel or the sample\'s own calls')
    ap.add_argument('--genome', metavar='FAI', help='contig lengths (.fai): the start when there is no --include, and the bound for padding')
    ap.add_argument('--contigs', help='comma-separated contigs to keep (e.g. chrX), others are ignored')
    ap.add_argument('--pad', type=int, default=0, help='bases added on each side of every excluded feature (default 0)')
    ap.add_argument('--min-len', type=int, default=1, help='drop trusted pieces shorter than this (default 1)')
    ap.add_argument('--no-bedtools', action='store_true', help='use the pure-Python code even if bedtools is installed')
    ap.add_argument('-o', '--out', default='-', help='output BED (default: stdout)')
    args = ap.parse_args()

    if not args.include and not args.genome:
        ap.error('give at least one --include track, or --genome to start from whole contigs')
    contigs = set(args.contigs.split(',')) if args.contigs else None

    use_bt = (not args.no_bedtools) and shutil.which('bedtools') is not None
    if use_bt:
        tmp = tempfile.mkdtemp(prefix='trustedbed.')
        try:
            res = bedtools_path(args, contigs, tmp)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    else:
        if args.include:
            res = read_bed(args.include[0], contigs)
            for fn in args.include[1:]:
                res = intersect(res, read_bed(fn, contigs))
        else:
            res = {c: [(0, n)] for c, n in read_genome(args.genome, contigs).items()}
        for fn in args.exclude:
            res = subtract(res, pad_all(read_bed(fn, contigs), args.pad))
        for fn in args.exclude_vcf:
            res = subtract(res, read_vcf(fn, contigs, args.pad))

    if args.genome:
        g = read_genome(args.genome, contigs)
        res = {c: [(s, min(e, g[c])) for s, e in v if s < g[c]] for c, v in res.items() if c in g}
    res = {c: [(s, e) for s, e in v if e - s >= args.min_len] for c, v in res.items()}
    res = {c: v for c, v in res.items() if v}

    out = sys.stdout if args.out == '-' else open(args.out, 'w')
    for c in sorted(res):
        for s, e in res[c]:
            out.write('%s\t%d\t%d\n' % (c, s, e))
    if out is not sys.stdout:
        out.close()
    sys.stderr.write('makeTrustedBed: %d regions, %d bp on %d contig(s)%s\n' % (
        sum(len(v) for v in res.values()), total(res), len(res), ' (bedtools)' if use_bt else ''))
    if not res:
        sys.stderr.write('makeTrustedBed: warning: nothing is left; do the contig names of the inputs agree (chr1 vs 1)?\n')


if __name__ == '__main__':
    main()
