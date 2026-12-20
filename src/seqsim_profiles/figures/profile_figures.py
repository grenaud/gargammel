#!/usr/bin/env python3
"""Figures of seqSim's built-in quality profiles and error models.

For every built-in system (-ss) and read length, one figure:
  * the quality-score distribution per cycle, first and second read (heatmap),
  * the quality-score distribution over all cycles (histogram),
  * the substitution matrix seqSim produces with that profile (reference base
    -> read base, per reference base, read orientation), computed exactly from
    the profile, e being the mean of 10^(-q/10) over it: for art_illumina's
    systems seqSim draws the new base uniformly among the three others, so
    every off-diagonal cell is e/3; for the measured systems it follows their
    error model, so cell a>b is e * f_a * P(b|a), f_a being base a's error
    rate over the mean one and P(b|a) the measured share of a>b;
  * the substitution rate along the read that the profile gives seqSim (the
    mean of 10^(-q/10) at each cycle).
For the systems measured with seqProf (NOV6, NOVX, AVTI, BGI5, G400) also:
  * the substitution matrix observed in the HG002 reads the profile was built
    from (chr20 trusted regions, variation mask on, soft clips counted, every
    read kept);
  * the substitution rate along the read, observed in HG002 and in reads that
    seqSim simulated with the built-in profile and error model, which were
    then aligned and profiled the same way;
  * the 12 substitution types along the read (HG002);
  * the calibration of the qualities: the error rate measured at each quality,
    for the qualities the instrument reported and for seqSim's qualities;
  * the insertion and deletion length distributions and their rates along the
    read, in HG002 and in the seqSim reads.

Usage: profile_figures.py [--svg] SRC_DIR DATA_DIR OUT_DIR
  SRC_DIR   gargammel's src/ (for seqsim_profiles/ and the BUILTINS table)
  DATA_DIR  seqProf's outputs, SYS = NOV6, NOVX, AVTI, BGI5, G400:
              SYS.observed.stats.tsv, SYS.observed.log   the HG002 reads
              SYS.simulated.stats.tsv                    the seqSim reads
  OUT_DIR   where the figures (PNG, one PDF with all of them, SVG with --svg)
            and TSVs of the numbers plotted are written
"""
import math
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
import numpy as np

BASES = "ACGT"
SUB_COLS = [a + ">" + b for a in BASES for b in BASES if a != b]  # stats.tsv order

# validated reference palette (dataviz skill): series 1 and 2, blue ramp
R1_COLOR, R2_COLOR = "#257de0", "#f47230"
READ_COLOR = {"R1": R1_COLOR, "R2": R2_COLOR}
TEXT, TEXT2, GRID, SURF = "#191919", "#666666", "#e5e5e5", "#ffffff"
BLUE_RAMP = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced",
             "#2370cd", "#1757ac", "#0f4a96", "#0e3d7e"]
CMAP = LinearSegmentedColormap.from_list("blue", BLUE_RAMP)
CMAP.set_bad("#efefef")
SUB_NORM = LogNorm(vmin=1e-6, vmax=1e-1)   # same scale in every figure
TYPES_NORM = LogNorm(vmin=1e-5, vmax=1e-2)  # substitution types along the read

# the built-in systems measured with seqProf; their data files in DATA_DIR are
# SYS.observed.* (HG002) and SYS.simulated.* (seqSim reads)
MEASURED = ("NOV6", "NOVX", "AVTI", "BGI5", "G400")

# art_illumina's default indel rates (per base, every indel 1 bp), which seqSim
# keeps for the ART systems: -ir -dr (first read), -ir2 -dr2 (second read)
ART_INDELS = {"R1": (9e-5, 1.1e-4), "R2": (1.5e-4, 2.3e-4)}

# columns of the CYCLE rows of seqProf's stats.tsv
C_CYCLE, C_BASES, C_MM, C_TYPES, C_INS, C_DEL = 2, 5, 6, 8, 21, 23
OBS_STYLE = dict(linestyle="-", linewidth=1.3)              # HG002
SIM_STYLE = dict(linestyle=(0, (4, 2)), linewidth=1.3)      # seqSim reads
EXP_STYLE = dict(linestyle=(0, (1, 1.2)), linewidth=1.7)    # from the profile
LEN_MAX = 20      # indel lengths above this are pooled into one last point
CYC_BIN = 10      # cycles per bin for the indel rates along the read
MIN_QBASES = 10000  # calibration points need this many bases


def builtins(src):
    """(code, name, length, R1 file, R2 file or None, model or None) from seqSim.cpp."""
    text = open(os.path.join(src, "seqSim.cpp")).read()
    block = text[text.index("static const BuiltIn BUILTINS[]"):]
    block = block[:block.index("};")]
    out = []
    for m in re.finditer(r'\{\s*"(\w+)",\s*"([^"]+)",\s*(\d+),\s*"(\w+)",\s*(NULL|"\w+"),\s*(NULL|"\w+")\s*\}', block):
        r2 = None if m.group(5) == "NULL" else m.group(5).strip('"')
        model = None if m.group(6) == "NULL" else m.group(6).strip('"')
        out.append((m.group(1), m.group(2), int(m.group(3)), m.group(4), r2, model))
    return out


def read_profile(path):
    """Per cycle: (qualities, probabilities), exactly as seqSim draws them.

    seqSim (art_illumina) maps each cumulative count c_k to the key
    ceil(c_k / (c_last / 1e6)) in a std::map<key, quality>; on a key collision
    the later (higher) quality overwrites the earlier one.  A draw takes
    cc = ceil(u * 1e6) and the first key >= cc, so the quality of key k_j has
    probability (k_j - k_{j-1}) / 1e6, with k_0 = 0.
    """
    rows = [l.rstrip("\n").split("\t") for l in open(path) if l.startswith(".\t")]
    cycles = []
    for i in range(0, len(rows), 2):
        quals = [int(x) for x in rows[i][2:]]
        cum = [int(x) for x in rows[i + 1][2:]]
        assert int(rows[i][1]) == int(rows[i + 1][1]) == len(cycles), path
        assert len(quals) == len(cum), path
        denom = cum[-1] / 1e6
        dist = {}
        for c, q in zip(cum, quals):
            dist[math.ceil(c / denom)] = q
        keys = sorted(dist)
        # floating point can put the last key at 1000001 (also in seqSim, which
        # computes the same doubles); draws never exceed 1000000
        assert keys[-1] in (1000000, 1000001), (path, keys[-1])
        qs, ps, prev = [], [], 0
        for k in keys:
            k = min(k, 1000000)
            qs.append(dist[keys[len(qs)]])
            ps.append((k - prev) / 1e6)
            prev = k
        cycles.append((qs, ps))
    return cycles


def read_model(path):
    """Per read: (bases[4], subst[4][4]) from a seqSim error model file."""
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "bases":
            out.setdefault(f[1], [None, None])[0] = np.array([float(x) for x in f[2:6]])
        elif f[0] == "subst":
            m = np.zeros((4, 4))
            for k, col in enumerate(SUB_COLS):
                m[BASES.index(col[0]), BASES.index(col[2])] = float(f[2 + k])
            out.setdefault(f[1], [None, None])[1] = m
    return out


def sim_matrix(e, model=None):
    """seqSim's substitution matrix (per reference base) for mean error e."""
    mat = np.full((4, 4), e / 3)
    if model is not None:
        bases, sub = model
        tot = sub.sum(axis=1)
        mean = tot.sum() / bases.sum()
        for a in range(4):
            fa = (tot[a] / bases[a]) / mean if bases[a] and mean else 1.0
            for b in range(4):
                if b != a:
                    mat[a, b] = e * fa * (sub[a, b] / tot[a] if tot[a] else 1 / 3)
    for a in range(4):
        mat[a, a] = 1 - sum(mat[a, b] for b in range(4) if b != a)
    return mat


def qual_matrix(cycles, qmax):
    m = np.zeros((qmax + 1, len(cycles)))
    for c, (qs, ps) in enumerate(cycles):
        for q, p in zip(qs, ps):
            m[q, c] += p
    return m


def sim_error(cycles):
    """Mean over cycles of sum_q P(q) 10^(-q/10): seqSim's substitution rate."""
    per = [sum(p * 10 ** (-q / 10) for q, p in zip(qs, ps)) for qs, ps in cycles]
    return float(np.mean(per)), per


def measured(data_dir, code):
    """Observed substitution matrix per read from seqProf's stats.tsv.

    stats.tsv has the off-diagonal counts per cycle but not the number of
    compared bases per reference base; those come from the per-reference-base
    rates in the log (3 significant digits): n_a = sum_b count(a>b) / sum_b
    rate(a>b), good to about 0.1%.
    """
    run = code + ".observed"
    counts = {r: np.zeros((4, 4)) for r in ("R1", "R2")}
    bases = {"R1": 0.0, "R2": 0.0}
    for line in open(os.path.join(data_dir, run + ".stats.tsv")):
        f = line.rstrip("\n").split("\t")
        if f[0] != "CYCLE":
            continue
        r = f[1]
        bases[r] += float(f[C_BASES])
        for k, col in enumerate(SUB_COLS):
            a, b = BASES.index(col[0]), BASES.index(col[2])
            counts[r][a, b] += float(f[C_TYPES + k])
    log = open(os.path.join(data_dir, run + ".log")).read()
    rates = {}
    for r in ("R1", "R2"):
        sec = log[log.index("\n" + r + ":"):]
        sec = sec[sec.index("by type (per reference base):"):]
        rates[r] = {m.group(1): float(m.group(2))
                    for m in re.finditer(r"([ACGT]>[ACGT]) ([0-9.e+-]+)", sec[:400])}
    out = {}
    for r in ("R1", "R2"):
        c = counts[r]
        n = np.zeros(4)
        for a in range(4):
            off = [b for b in range(4) if b != a]
            n[a] = sum(c[a, b] for b in off) / sum(rates[r][BASES[a] + ">" + BASES[b]] for b in off)
        mat = c / n[:, None]
        for a in range(4):
            mat[a, a] = 1 - sum(mat[a, b] for b in range(4) if b != a)
        out[r] = dict(mat=mat, counts=c, n=n, total=bases[r],
                      sub_rate=sum(c[a, b] for a in range(4) for b in range(4) if a != b) / bases[r])
    return out


def read_stats(path):
    """seqProf stats.tsv: per read, the CYCLE rows (split, by cycle), the QUAL
    rows (quality -> (bases, mismatches)) and the INDEL rows
    (ins/del -> {length: events})."""
    cyc, qual, indel = {}, {}, {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if f[0] == "CYCLE":
            cyc.setdefault(f[1], []).append(f)
        elif f[0] == "QUAL":
            qual.setdefault(f[1], {})[int(f[2])] = (int(f[3]), int(f[4]))
        elif f[0] == "INDEL":
            indel.setdefault(f[1], {}).setdefault(f[2], {})[int(f[3])] = int(f[4])
    for r in cyc:
        cyc[r].sort(key=lambda f: int(f[C_CYCLE]))
    return dict(cycle=cyc, qual=qual, indel=indel)


def cycle_cols(st, r, col):
    """(cycles, counts of column col or of the 12 types, bases compared) of
    read r, for the cycles with compared bases."""
    rows = [f for f in st["cycle"].get(r, []) if float(f[C_BASES]) > 0]
    x = np.array([int(f[C_CYCLE]) for f in rows])
    n = np.array([float(f[C_BASES]) for f in rows])
    if col == "types":
        v = np.array([[float(f[C_TYPES + k]) for k in range(12)] for f in rows])
    else:
        v = np.array([float(f[col]) for f in rows])
    return x, v, n


def binned(x, num, den, width):
    """Sums of num and den over bins of `width` cycles: (bin centres, num/den)."""
    b = (x - 1) // width
    last = b.max()
    if last > 0 and (b == last).sum() < width / 2:   # a short last bin joins the one before
        b[b == last] = last - 1
    cs, vs = [], []
    for k in np.unique(b):
        s = b == k
        if den[s].sum() > 0:
            cs.append(x[s].mean())
            vs.append(num[s].sum() / den[s].sum())
    return np.array(cs), np.array(vs)


def length_dist(d):
    """{length: events} -> (x positions, share of events, events): lengths
    1..LEN_MAX, then one point at LEN_MAX+2 pooling every length above LEN_MAX."""
    tot = float(sum(d.values()))
    ls = np.append(np.arange(1, LEN_MAX + 1), LEN_MAX + 2)
    v = np.zeros(len(ls))
    for l, n in d.items():
        v[min(l, LEN_MAX + 1) - 1] += n
    return ls, (v / tot if tot else v), int(tot)


def mean_len(d):
    tot = sum(d.values())
    return sum(l * n for l, n in d.items()) / tot if tot else float("nan")


def total_bases(st, r):
    return sum(float(f[C_BASES]) for f in st["cycle"].get(r, []))


def emp_quality(qd):
    """quality -> (bases, mismatches) to (qualities, empirical qualities,
    bases), for the qualities with MIN_QBASES bases and a mismatch."""
    qs, es, ns = [], [], []
    for q in sorted(qd):
        n, mm = qd[q]
        if n >= MIN_QBASES and mm > 0:
            qs.append(q)
            es.append(-10 * math.log10(mm / n))
            ns.append(n)
    return np.array(qs), np.array(es), np.array(ns)


def style(ax):
    ax.tick_params(colors=TEXT2, labelsize=8, length=3)
    for s in ax.spines.values():
        s.set_color(GRID)
    ax.title.set_color(TEXT)
    ax.xaxis.label.set_color(TEXT2)
    ax.yaxis.label.set_color(TEXT2)


def grid(ax, axis="both"):
    ax.grid(axis=axis, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def colorbar(fig, im, cax, label):
    cb = fig.colorbar(im, cax=cax)
    cb.set_label(label, fontsize=7.5, color=TEXT2)
    cb.ax.tick_params(labelsize=7, colors=TEXT2)
    cb.outline.set_edgecolor(GRID)
    return cb


def source_legend(ax, reads, sources, loc="best", fontsize=7, ncol=1):
    """Legend: one colour per read, one line style per source."""
    h = [Line2D([], [], color=READ_COLOR[r], linewidth=2.2, label=r) for r in reads]
    names = {"obs": ("HG002 reads", OBS_STYLE), "sim": ("seqSim reads", SIM_STYLE),
             "exp": ("expected from the profile", EXP_STYLE)}
    for s in sources:
        lab, sty = names[s]
        h.append(Line2D([], [], color=TEXT2, label=lab, **sty))
    ax.legend(handles=h, frameon=False, fontsize=fontsize, loc=loc, ncol=ncol,
              handlelength=2.6, labelcolor=TEXT2)


def draw_heat(ax, m, title, qmax):
    data = np.ma.masked_where(m <= 0, m)
    im = ax.imshow(data, origin="lower", aspect="auto", cmap=CMAP,
                   norm=LogNorm(vmin=1e-6, vmax=1),
                   extent=(0.5, m.shape[1] + 0.5, -0.5, qmax + 0.5), interpolation="nearest")
    ax.set_facecolor(SURF)
    ax.set_title(title, fontsize=9, loc="left")
    ax.set_xlabel("cycle", fontsize=8)
    ax.set_ylabel("quality score", fontsize=8)
    style(ax)
    return im


def draw_sub(ax, mat, title):
    off = np.array(mat, dtype=float)
    shown = np.ma.masked_where(np.eye(4, dtype=bool), off)
    im = ax.imshow(shown, cmap=CMAP, norm=SUB_NORM)
    ax.set_xticks(range(4))
    ax.set_xticklabels(list(BASES))
    ax.set_yticks(range(4))
    ax.set_yticklabels(list(BASES))
    ax.set_xlabel("read base", fontsize=8)
    ax.set_ylabel("reference base", fontsize=8)
    ax.set_title(title, fontsize=9, loc="left")
    for a in range(4):
        for b in range(4):
            if a == b:
                ax.text(b, a, "—", ha="center", va="center", fontsize=7, color=TEXT2)
                continue
            v = off[a, b]
            lum = SUB_NORM(max(v, 1e-6))
            ax.text(b, a, fmt_rate(v), ha="center", va="center", fontsize=6.5,
                    color="#ffffff" if lum > 0.5 else TEXT)
    style(ax)
    ax.tick_params(length=0)
    return im


def fmt_rate(v):
    if v <= 0:
        return "0"
    e = int(math.floor(math.log10(v)))
    m = v / 10 ** e
    if round(m, 1) >= 10:
        e += 1
        m = v / 10 ** e
    return "%.1fe%d" % (m, e)


def draw_rate_by_cycle(ax, reads, prof, obs, sim, rows):
    """Substitution rate along the read: expected from the profile, and, if
    given, observed in HG002 (obs) and in the seqSim reads (sim)."""
    for r in reads:
        col = READ_COLOR[r]
        _, per = sim_error(prof[r])
        x = np.arange(1, len(per) + 1)
        ax.plot(x, per, color=col, **EXP_STYLE)
        for name, st, sty in (("observed_HG002", obs, OBS_STYLE), ("seqSim_reads", sim, SIM_STYLE)):
            if st is None:
                continue
            cx, mm, n = cycle_cols(st, r, C_MM)
            ax.plot(cx, mm / n, color=col, **sty)
            for c, v in zip(cx, mm / n):
                rows.append((r, int(c), name, v))
        for c, v in zip(x, per):
            rows.append((r, int(c), "expected_from_profile", v))
    ax.set_yscale("log")
    ax.yaxis.set_major_locator(LogLocator(subs=(1, 2, 5)))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: fmt_rate(v).replace(".0e", "e")))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel("cycle", fontsize=8)
    ax.set_ylabel("substitutions per base", fontsize=8)
    ax.set_title("substitution rate along the read", fontsize=9, loc="left")
    grid(ax)
    style(ax)
    source_legend(ax, reads, (["obs", "sim"] if obs is not None else []) + ["exp"],
                  loc="upper left" if obs is not None else "best")


def draw_calibration(ax, reads, obs, sim, rows, title=True, legend=True):
    """Empirical quality (-10 log10 of the mismatch rate) against the quality
    in the read: as reported by the instrument (HG002) and as drawn by seqSim
    from the calibrated profile (seqSim reads)."""
    top = 0
    for r in reads:
        col = READ_COLOR[r]
        for name, st, sty, mfc in (("observed_HG002", obs, OBS_STYLE, col),
                                   ("seqSim_reads", sim, SIM_STYLE, SURF)):
            qs, es, ns = emp_quality(st["qual"].get(r, {}))
            if not len(qs):
                continue
            ax.plot(qs, es, color=col, marker="o", markersize=3.6, markerfacecolor=mfc,
                    markeredgecolor=col, markeredgewidth=1, **sty)
            top = max(top, qs.max(), es.max())
            for q, e, n in zip(qs, es, ns):
                rows.append((r, int(q), name, int(n), e))
    lim = math.ceil((top + 2) / 5) * 5
    ax.plot([0, lim], [0, lim], color="#b0b0b0", linewidth=1, zorder=0)
    ax.text(lim * 0.97, lim * 0.97 - 1.5, "calibrated", rotation=45, ha="right", va="top",
            fontsize=6.5, color=TEXT2, rotation_mode="anchor")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("quality in the read", fontsize=8)
    ax.set_ylabel("measured quality, -10 log10(error rate)", fontsize=8)
    if title:
        ax.set_title("quality calibration", fontsize=9, loc="left")
    grid(ax)
    style(ax)
    if legend:
        source_legend(ax, reads, ["obs", "sim"], loc="upper left", fontsize=6.5)


def draw_types(ax, st, r):
    """The 12 substitution types along the read, per compared base (HG002)."""
    cx, v, n = cycle_cols(st, r, "types")
    L = int(cx.max())
    m = np.zeros((12, L))
    for c, row, nn in zip(cx, v, n):
        m[:, c - 1] = row / nn
    im = ax.imshow(np.ma.masked_where(m <= 0, m), origin="upper", aspect="auto", cmap=CMAP,
                   norm=TYPES_NORM, extent=(0.5, L + 0.5, 11.5, -0.5), interpolation="nearest")
    ax.set_yticks(range(12))
    ax.set_yticklabels(SUB_COLS, fontsize=6.5)
    ax.set_xlabel("cycle", fontsize=8)
    ax.set_title("%s substitution types along the read\n(HG002, per compared base)" % r,
                 fontsize=9, loc="left")
    style(ax)
    return im


def draw_indel_lengths(ax, reads, obs, sim, typ, rows):
    word = "insertion" if typ == "ins" else "deletion"
    lines = []
    for r in reads:
        col = READ_COLOR[r]
        for name, st, sty, mfc in (("observed_HG002", obs, OBS_STYLE, col),
                                   ("seqSim_reads", sim, SIM_STYLE, SURF)):
            d = st["indel"].get(r, {}).get(typ, {})
            ls, v, tot = length_dist(d)
            vv = np.where(v > 0, v, np.nan)       # no line across lengths with no event
            vv[-1] = np.nan                         # the pooled point stands alone
            ax.plot(ls, vv, color=col, marker="o", markersize=3.2, markerfacecolor=mfc,
                    markeredgecolor=col, markeredgewidth=1, **sty)
            if v[-1] > 0:
                ax.plot([ls[-1]], [v[-1]], color=col, marker="o", markersize=3.2, markerfacecolor=mfc,
                        markeredgecolor=col, markeredgewidth=1, linestyle="none")
            for l, x in zip(ls, v):
                rows.append((r, typ, name, int(l) if l <= LEN_MAX else ">%d" % LEN_MAX, x, tot))
        do = obs["indel"].get(r, {}).get(typ, {})
        ds = sim["indel"].get(r, {}).get(typ, {})
        lines.append("%s: %s/base, mean %.2f bp, %d events in HG002;\n      %s/base, mean %.2f bp, %d in seqSim reads" % (
            r, fmt_rate(sum(do.values()) / total_bases(obs, r)), mean_len(do), sum(do.values()),
            fmt_rate(sum(ds.values()) / total_bases(sim, r)), mean_len(ds), sum(ds.values())))
    ax.set_yscale("log")
    ax.set_xticks([1, 5, 10, 15, 20, LEN_MAX + 2])
    ax.set_xticklabels(["1", "5", "10", "15", "20", ">%d" % LEN_MAX])
    ax.set_xlim(0.3, LEN_MAX + 2.7)
    ax.set_xlabel("%s length (bp)" % word, fontsize=8)
    ax.set_ylabel("share of %s events" % word, fontsize=8)
    txt = "\n".join(lines)
    ax.text(0.0, 1.02, txt, transform=ax.transAxes, fontsize=6.6, color=TEXT2, va="bottom",
            linespacing=1.2)
    ax.set_title("%s lengths" % word, fontsize=9, loc="left", pad=5 + 8.3 * (txt.count("\n") + 1))
    grid(ax)
    style(ax)


def draw_indel_cycles(ax, reads, obs, sim, typ, rows):
    word = "insertion" if typ == "ins" else "deletion"
    col_i = C_INS if typ == "ins" else C_DEL
    for r in reads:
        col = READ_COLOR[r]
        for name, st, sty, mfc in (("observed_HG002", obs, OBS_STYLE, col),
                                   ("seqSim_reads", sim, SIM_STYLE, SURF)):
            cx, ev, n = cycle_cols(st, r, col_i)
            bx, bv = binned(cx, ev, n, CYC_BIN)
            ax.plot(bx, bv * 1e6, color=col, marker="o", markersize=3, markerfacecolor=mfc,
                    markeredgecolor=col, markeredgewidth=1, **sty)
            for c, v in zip(bx, bv):
                rows.append((r, typ, name, c, v))
    ax.set_ylim(bottom=0)
    ax.set_xlabel("cycle (bins of about %d)" % CYC_BIN, fontsize=8)
    ax.set_ylabel("%s events per million bases" % word, fontsize=8)
    ax.set_title("%s events along the read" % word, fontsize=9, loc="left")
    grid(ax)
    style(ax)


def main():
    args = sys.argv[1:]
    svg = "--svg" in args
    args = [a for a in args if a != "--svg"]
    if len(args) != 3:
        sys.exit(__doc__)
    src, data_dir, out = args
    os.makedirs(out, exist_ok=True)
    pdir = os.path.join(src, "seqsim_profiles")
    systems = builtins(src)
    tsv = open(os.path.join(out, "substitution_matrices.tsv"), "w")
    tsv.write("#system\tname\tlength\tread\tsource\tmean_quality\tsubstitution_rate\t"
              + "\t".join(SUB_COLS) + "\n")
    qtsv = open(os.path.join(out, "quality_distributions.tsv"), "w")
    qtsv.write("#system\tlength\tread\tquality\tfraction_of_bases\n")
    ctsv = open(os.path.join(out, "per_cycle_substitution_rates.tsv"), "w")
    ctsv.write("#system\tlength\tread\tcycle\tsource\tsubstitutions_per_base\n")
    katsv = open(os.path.join(out, "calibration.tsv"), "w")
    katsv.write("#system\tread\tquality_in_read\tsource\tbases\tmeasured_quality\n")
    ltsv = open(os.path.join(out, "indel_lengths.tsv"), "w")
    ltsv.write("#system\tread\ttype\tsource\tlength\tshare_of_events\tevents\n")
    itsv = open(os.path.join(out, "indel_rates_along_read.tsv"), "w")
    itsv.write("#system\tread\ttype\tsource\tmean_cycle_of_bin\tevents_per_base\n")
    pdf = PdfPages(os.path.join(out, "seqsim_profiles.pdf"))
    plt.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "normal",
                         "svg.hashsalt": "seqsim", "pdf.compression": 9})
    summary = []
    stats_cache = {}

    def save(fig, base, dpi):
        fig.savefig(os.path.join(out, base + ".png"), dpi=dpi, facecolor=SURF)
        if svg:
            fig.savefig(os.path.join(out, base + ".svg"), facecolor=SURF)
        pdf.savefig(fig, facecolor=SURF)
        plt.close(fig)

    for code, name, length, f1, f2, mname in systems:
        model = read_model(os.path.join(pdir, mname + ".txt")) if mname else None
        reads = [("R1", f1)] + ([("R2", f2)] if f2 else [])
        rnames = [r for r, _ in reads]
        prof = {r: read_profile(os.path.join(pdir, f + ".txt")) for r, f in reads}
        qmax = max(q for cyc in prof.values() for qs, _ in cyc for q in qs)
        qmax = max(qmax, 41)
        meas = measured(data_dir, code) if code in MEASURED else None
        obs = sim = None
        if meas:
            obs = read_stats(os.path.join(data_dir, code + ".observed.stats.tsv"))
            sim = read_stats(os.path.join(data_dir, code + ".simulated.stats.tsv"))
            stats_cache[code] = (obs, sim, rnames)

        if meas:
            fig = plt.figure(figsize=(14, 17.5), facecolor=SURF)
            outer = fig.add_gridspec(4, 1, height_ratios=[1.1, 1, 1.05, 0.95], hspace=0.5,
                                     left=0.05, right=0.95, top=0.905, bottom=0.088)
        else:
            fig = plt.figure(figsize=(14, 12.6), facecolor=SURF)
            outer = fig.add_gridspec(3, 1, height_ratios=[1.1, 1, 0.95], hspace=0.48,
                                     left=0.05, right=0.95, top=0.87, bottom=0.08)
        fh = fig.get_figheight()
        top = outer[0].subgridspec(1, 5, width_ratios=[1, 1, 0.05, 0.32, 2.0], wspace=0.25)
        bot = outer[1].subgridspec(1, 5, width_ratios=[1, 1, 1, 1, 0.06], wspace=0.45)
        fig.suptitle("%s  %s, %d bp%s" % (code, name, length, "" if f2 else ", single-end"),
                     x=0.05, y=1 - 0.35 / fh, ha="left", va="top", fontsize=13, color=TEXT)
        src_note = ("profile and error model measured by seqProf on Genome in a Bottle HG002 reads "
                    "(chr20 trusted regions), qualities calibrated"
                    if meas else "profile from ART (art_illumina's built-in profile)")
        fig.text(0.05, 1 - 0.75 / fh, src_note + ";  files: " + ", ".join(f + ".txt" for _, f in reads)
                 + (", " + mname + ".txt" if mname else ""),
                 fontsize=8.5, color=TEXT2, va="top")

        # row 1: per-cycle heatmaps and the overall histogram
        im = None
        for i, (r, _) in enumerate(reads):
            ax = fig.add_subplot(top[0, i])
            m = qual_matrix(prof[r], qmax)
            im = draw_heat(ax, m, "%s: quality by cycle" % r, qmax)
            if i:
                ax.set_ylabel("")
        cax = (fig.add_subplot(top[0, 2]) if f2 else
               fig.axes[-1].inset_axes([1.06, 0, 0.05, 1]))
        cb = fig.colorbar(im, cax=cax, extend="min")
        cb.set_label("fraction of bases at that cycle", fontsize=7.5, color=TEXT2)
        cb.ax.tick_params(labelsize=7, colors=TEXT2)
        cb.outline.set_edgecolor(GRID)
        hax = fig.add_subplot(top[0, 4])
        width = 0.4
        stats = {}
        for i, (r, _) in enumerate(reads):
            m = qual_matrix(prof[r], qmax)
            dist = m.sum(axis=1) / m.shape[1]
            qs = np.arange(qmax + 1)
            off = (i - (len(reads) - 1) / 2) * width
            hax.bar(qs[dist > 0] + off, dist[dist > 0], width=width * 0.9,
                    color=READ_COLOR[r], label=r, linewidth=0)
            meanq = float((qs * dist).sum())
            e, per = sim_error(prof[r])
            low = float(np.mean([sum(p * 10 ** (-q / 10) for q, p in zip(a, b) if q <= 2) for a, b in prof[r]]))
            stats[r] = (meanq, e, per, float(dist[:3].sum()), low)
            for q in qs[dist > 0]:
                qtsv.write("%s\t%d\t%s\t%d\t%.6g\n" % (code, length, r, q, dist[q]))
        hax.set_yscale("log")
        hax.set_ylim(1e-7, 2)
        hax.set_xlim(-1, qmax + 1)
        hax.set_xlabel("quality score", fontsize=8)
        hax.set_ylabel("fraction of bases (log scale)", fontsize=8)
        grid(hax, "y")
        style(hax)
        if len(reads) > 1:
            hax.legend(frameon=False, fontsize=8, loc="upper left")
        lines = []
        for r, _ in reads:
            mq, e, _, f2q, low = stats[r]
            l = "%s: mean Q %.2f; simulated substitution rate %.2e" % (r, mq, e)
            if f2q > 0:
                l += "\n      Q0-2: %.2g%% of bases, %.2g%% of the rate" % (100 * f2q, 100 * low / e)
            lines.append(l)
        txt = "\n".join(lines)
        hax.text(0.0, 1.02, txt, transform=hax.transAxes, fontsize=7.3,
                 color=TEXT2, va="bottom", linespacing=1.25)
        hax.set_title("quality-score distribution, all cycles pooled", fontsize=9, loc="left",
                      pad=5 + 9.4 * (txt.count("\n") + 1))

        # row 2: substitution matrices
        panels = []
        if meas:
            for r, _ in reads:
                panels.append(("%s observed in HG002\n(rate %.2e, %d M bases)" %
                               (r, meas[r]["sub_rate"], round(meas[r]["total"] / 1e6)),
                               meas[r]["mat"], r, "observed_HG002"))
        for r, _ in reads:
            e = stats[r][1]
            mat = sim_matrix(e, model[r] if model else None)
            panels.append(("%s simulated by seqSim\n(rate %.2e, %s)" % (
                r, e, "measured error model" if model else "uniform by construction"),
                mat, r, "seqSim_model"))
        sub_axes = []
        for j, (title, mat, r, source) in enumerate(panels):
            ax = fig.add_subplot(bot[0, j])
            sim_im = draw_sub(ax, mat, title)
            sub_axes.append(ax)
            meanq = stats[r][0]
            rate = (meas[r]["sub_rate"] if source == "observed_HG002" else stats[r][1])
            if j:
                ax.set_ylabel("")
            tsv.write("%s\t%s\t%d\t%s\t%s\t%.4f\t%.6g\t%s\n" % (
                code, name, length, r, source, meanq, rate,
                "\t".join("%.6g" % mat[BASES.index(c[0]), BASES.index(c[2])] for c in SUB_COLS)))
            summary.append((code, length, r, source, meanq, rate))
        colorbar(fig, sim_im, (fig.add_subplot(bot[0, 4]) if f2 else
                               sub_axes[-1].inset_axes([1.08, 0, 0.06, 1])),
                 "substitutions per reference base")

        # row 3: along the read
        crow = []
        if meas:
            g3 = outer[2].subgridspec(1, 5, width_ratios=[1.3, 0.95, 1, 1, 0.05], wspace=0.42)
            draw_rate_by_cycle(fig.add_subplot(g3[0, 0]), rnames, prof, obs, sim, crow)
            kal = []
            draw_calibration(fig.add_subplot(g3[0, 1]), rnames, obs, sim, kal)
            for r, q, s, n, e in kal:
                katsv.write("%s\t%s\t%d\t%s\t%d\t%.3f\n" % (code, r, q, s, n, e))
            for i, r in enumerate(rnames):
                ax = fig.add_subplot(g3[0, 2 + i])
                tim = draw_types(ax, obs, r)
                if i:
                    ax.set_yticklabels([])
            colorbar(fig, tim, fig.add_subplot(g3[0, 4]), "substitutions per compared base")
        else:
            g3 = outer[2].subgridspec(1, 3, width_ratios=[1.3, 1.6, 0.6], wspace=0.3)
            draw_rate_by_cycle(fig.add_subplot(g3[0, 0]), rnames, prof, None, None, crow)
            tax = fig.add_subplot(g3[0, 1])
            tax.axis("off")
            itext = ["Indels (art_illumina's model, which seqSim keeps for this system):",
                     "every insertion and deletion is 1 bp; the number of each per read is binomial,",
                     "at a fixed rate per base, and they sit anywhere in the read."]
            for r in rnames:
                ir, dr = ART_INDELS[r]
                itext.append("   %s: insertions %s per base, deletions %s per base" % (r, fmt_rate(ir), fmt_rate(dr)))
            itext += ["Options -ir/-dr/-ir2/-dr2 change the rates, --noindel turns them off.",
                      "",
                      "No HG002 data were measured for this system: its profile is art_illumina's,",
                      "so there is no observed substitution rate, calibration or indel distribution."]
            tax.text(0.02, 0.92, "\n".join(itext), transform=tax.transAxes, fontsize=8,
                     color=TEXT2, va="top", linespacing=1.5)
            tax.set_title("indels", fontsize=9, loc="left")
        for r, c, s, v in crow:
            ctsv.write("%s\t%d\t%s\t%d\t%s\t%.6g\n" % (code, length, r, c, s, v))

        # row 4: indels (measured systems)
        if meas:
            g4 = outer[3].subgridspec(1, 4, wspace=0.38)
            lrow, irow = [], []
            for k, typ in enumerate(("ins", "del")):
                draw_indel_lengths(fig.add_subplot(g4[0, k]), rnames, obs, sim, typ, lrow)
                draw_indel_cycles(fig.add_subplot(g4[0, 2 + k]), rnames, obs, sim, typ, irow)
            source_legend(fig.axes[-4], rnames, ["obs", "sim"], loc="upper right", fontsize=6.5)
            for r, typ, s, l, x, tot in lrow:
                ltsv.write("%s\t%s\t%s\t%s\t%s\t%.6g\t%d\n" % (code, r, typ, s, l, x, tot))
            for r, typ, s, c, v in irow:
                itsv.write("%s\t%s\t%s\t%s\t%.1f\t%.6g\n" % (code, r, typ, s, c, v))

        if model:
            note = ("Matrices are in read orientation: the reference base as the sequencer read it.  "
                    "seqSim makes a base of quality q and reference base a an error with probability f_a 10^(-q/10) and picks b "
                    "in the measured proportions of a>b,\nso cell a>b is e f_a P(b|a), e being the mean of 10^(-q/10) over the "
                    "profile, f_a a's measured error rate over the mean one.  The profile's qualities are calibrated (seqProf --recal --no-ncalls).")
        else:
            note = ("Matrices are in read orientation: the reference base as the sequencer read it.  "
                    "seqSim (like art_illumina) makes a base of quality q an error with probability 10^(-q/10) "
                    "and picks the wrong base uniformly,\nso its matrix is flat: e/3 in every cell, e being the mean of 10^(-q/10) over the profile.  "
                    "The expected rate along the read is the mean of 10^(-q/10) at each cycle.")
        if meas:
            note += ("\nHG002: chr20 GIAB-benchmark regions minus HG002 variants, seqProf's variation mask on, "
                     "MAPQ >= 30, duplicate-marked reads skipped%s;\nsoft-clipped bases compared ungapped, no read dropped for mismatches, N calls not counted."
                     % (" (this AVITI BAM has no duplicate marks)" if code == "AVTI" else
                        " (GRCh37: chromosome 20 of hs37d5)" if code == "BGI5" else ""))
            note += ("\nseqSim reads: 1.5 M pairs simulated with -ss %s --seed 1 from 300-500 bp chr20 fragments (GRCh38), aligned with bwa mem, soft clips undone, "
                     "profiled by seqProf --max-mm 1 on the same chr20 regions;\n"
                     "quality calibration: points with at least %d bases;  indel lengths above %d bp pooled; seqSim places indels uniformly along the read." % (code, MIN_QBASES, LEN_MAX))
        else:
            note += "\nART's source data are not available, so no observed matrix."
        fig.text(0.05, 0.25 / fh, note, fontsize=7.2, color=TEXT2, va="bottom")
        save(fig, "%s_%dbp" % (code, length), 130)

    # overview: quality distribution of every profile, one small multiple each
    n = len(systems)
    cols = 4
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(14, 2.3 * rows + 0.8), sharex=True, sharey=True,
                             facecolor=SURF)
    for ax, (code, name, length, f1, f2, _m) in zip(axes.flat, systems):
        for r, f in [("R1", f1)] + ([("R2", f2)] if f2 else []):
            cyc = read_profile(os.path.join(pdir, f + ".txt"))
            m = qual_matrix(cyc, max(45, max(q for qs, _ in cyc for q in qs)))
            dist = m.sum(axis=1) / m.shape[1]
            qs = np.arange(len(dist))
            two = bool(f2)
            off = (-0.22 if r == "R1" else 0.22) if two else 0.0
            ax.bar(qs[dist > 0] + off, dist[dist > 0], width=0.42 if two else 0.8,
                   color=READ_COLOR[r], label=r, linewidth=0)
        e1, _ = sim_error(read_profile(os.path.join(pdir, f1 + ".txt")))
        ax.set_title("%s %d bp  (%s)\nsimulated subst. rate R1 %.1e%s" % (
            code, length, name, e1,
            "" if not f2 else ", R2 %.1e" % sim_error(read_profile(os.path.join(pdir, f2 + ".txt")))[0]),
            fontsize=8, loc="left")
        ax.set_yscale("log")
        ax.set_ylim(1e-7, 2)
        grid(ax, "y")
        style(ax)
    for ax in list(axes.flat)[n:]:
        ax.axis("off")
    for ax in list(axes.flat)[:n]:
        ax.tick_params(labelbottom=True)
        ax.set_xlabel("quality score", fontsize=7.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("fraction of bases", fontsize=8)
    axes.flat[0].legend(frameon=False, fontsize=8)
    fig.suptitle("Quality-score distributions of seqSim's built-in profiles (all cycles pooled; log scale)",
                 x=0.03, ha="left", fontsize=12, color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "overview_quality", 130)

    # overview: observed vs simulated substitution matrices of the measured systems
    fig, axes = plt.subplots(2, 10, figsize=(26, 6.2), facecolor=SURF)
    k = 0
    for code in MEASURED:
        sysrow = [s for s in systems if s[0] == code][0]
        meas = measured(data_dir, code)
        model = read_model(os.path.join(pdir, sysrow[5] + ".txt"))
        for r, f in (("R1", sysrow[3]), ("R2", sysrow[4])):
            e, _ = sim_error(read_profile(os.path.join(pdir, f + ".txt")))
            mat = sim_matrix(e, model[r])
            im = draw_sub(axes[0, k], meas[r]["mat"], "%s %s observed\n(rate %.2e)" % (code, r, meas[r]["sub_rate"]))
            draw_sub(axes[1, k], mat, "%s %s seqSim\n(rate %.2e)" % (code, r, e))
            if k:
                axes[0, k].set_ylabel("")
                axes[1, k].set_ylabel("")
            k += 1
    cb = fig.colorbar(im, ax=axes, fraction=0.015, pad=0.01)
    cb.set_label("substitutions per reference base", fontsize=8, color=TEXT2)
    cb.ax.tick_params(labelsize=7, colors=TEXT2)
    fig.suptitle("Substitution matrices: observed in HG002 (top) and produced by seqSim from the profile and error model (bottom)",
                 x=0.03, ha="left", fontsize=12, color=TEXT)
    save(fig, "overview_substitutions", 110)

    # overview: quality calibration of the measured systems
    fig, axes = plt.subplots(1, len(MEASURED), figsize=(17, 4.4), facecolor=SURF)
    for ax, code in zip(axes, MEASURED):
        obs, sim, rnames = stats_cache[code]
        draw_calibration(ax, rnames, obs, sim, [], title=False, legend=(code == MEASURED[0]))
        ax.set_title(code, fontsize=10, loc="left")
        if code != MEASURED[0]:
            ax.set_ylabel("")
    fig.suptitle("Quality calibration: error rate measured at each quality, for the qualities the instrument "
                 "reported (HG002) and those seqSim draws from the calibrated profile (seqSim reads)",
                 x=0.02, ha="left", fontsize=11, color=TEXT)
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    save(fig, "overview_calibration", 130)

    pdf.close()
    for f in (tsv, qtsv, ctsv, katsv, ltsv, itsv):
        f.close()
    for s in summary:
        print("%s\t%d\t%s\t%-15s\tmeanQ %.2f\trate %.3e" % s)


if __name__ == "__main__":
    main()
