#!/usr/bin/env python3
"""Figure fig:res-bp: breakpoints of the V0.5 truth (clonal and subclonal regions, full germline set) by SV class and
by the furthest stage they reach, with the candidate SVs split by calling path. Stages are those of tab:res-cascade
(SFS, candidate clusters, candidate SVs), each breakpoint counted at the furthest one it reaches:
  placed / clip  a candidate SV of that path lies within 50 bp (full_cand_placed / full_cand_clip of bp_points.tsv);
  both           candidate SVs of both paths do (drawn only when a breakpoint has it);
  cluster        a candidate cluster (one that passes the call's weight gate, placed or clip) lies within 50 bp, but
                 no candidate SV;
  sfs            a placed SFS lies within 50 bp, but no candidate cluster;
  none           no SFS.
Classes: a breakend takes the class of the event the benchmark assigns it (EVENTTYPE): DEL and DUP/DUP:TANDEM
breakends are deletions and duplications, with the distance between the two breakends as length; INV and INV:DUP
breakends are inversions; TRA:* translocations; CHROMOPLEXY and unclassified (BND) junctions are other breakends.
Tandem-repeat length changes (CNV:TR) are taken out of deletions and insertions.

Input: OUT/bp_points.tsv (bp_points.py). Output: OUT/bp_cov_by_path.tsv, OUT/fig_bp_cov_by_path.{png,pdf}
Usage: fig_bp_paths.py OUT
"""
import csv, sys
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

O = sys.argv[1]


def cls(r):
    t, e = r["svtype"], r["eventtype"]; L = int(r["svlen"]) if r["svlen"] else 0
    if t == "BND" and e in ("DEL", "DUP", "DUP:TANDEM"):
        mch, mp = r["mate"].rsplit(":", 1)
        assert mch == r["chrom"], r["id"]
        t, L = e.split(":")[0], abs(int(mp) - int(r["pos"]))
    if e == "CNV:TR": return "tandem-repeat\nlength change"
    if t == "DEL": return "deletion\n$\\leq$10 kb" if L <= 10000 else "deletion\n>10 kb"
    if t == "DUP": return "duplication\n$\\leq$10 kb" if L <= 10000 else "duplication\n>10 kb"
    if t == "INS": return "insertion"
    if e in ("INV", "INV:DUP"): return "inversion\nbreakend"
    if e.startswith("TRA"): return "translocation\nbreakend"
    assert e in ("CHROMOPLEXY", "BND"), (r["id"], e)
    return "other\nbreakend"


ORDER = ["deletion\n$\\leq$10 kb", "insertion", "tandem-repeat\nlength change", "deletion\n>10 kb",
         "duplication\n$\\leq$10 kb", "duplication\n>10 kb", "inversion\nbreakend", "translocation\nbreakend",
         "other\nbreakend"]
# Okabe-Ito blue and bluish green for the two paths; a light-to-dark red ramp (ColorBrewer RdBu) for the stages without
# a candidate SV, darker = lost earlier; lightness separates every pair of adjacent classes (color-blind safe).
STK = [("placed", "candidate SV, placed SFS", "#0072B2"),
       ("clip", "candidate SV, clip clusters", "#009E73"),
       ("both", "candidate SV, both paths", "#56B4E9"),
       ("cluster", "candidate cluster", "#FBCDB4"),
       ("sfs", "SFS", "#F4A582"),
       ("none", "no SFS", "#B2182B")]
C = Counter()
for r in csv.DictReader(open(f"{O}/bp_points.tsv"), delimiter="\t"):
    if r["in_cs"] != "1": continue
    k = cls(r); C[(k, "n")] += 1
    p, c = r["full_cand_placed"] == "1", r["full_cand_clip"] == "1"
    s = ("both" if p and c else "placed" if p else "clip" if c else "cluster" if r["full_clus"] == "1"
         else "sfs" if int(r["full_sfs"]) > 0 else "none")
    C[(k, s)] += 1
keys = [s for s, _, _ in STK]
with open(f"{O}/bp_cov_by_path.tsv", "w") as fo:
    fo.write("class\tpoints\t" + "\t".join(keys) + "\n")
    for k in ORDER:
        fo.write(k.replace("\n", " ").replace("$\\leq$", "<=") + "\t" + "\t".join(str(C[(k, s)]) for s in ["n"] + keys) + "\n")
    fo.write("total\t" + "\t".join(str(sum(C[(k, s)] for k in ORDER)) for s in ["n"] + keys) + "\n")
show = [t for t in STK if t[0] != "both" or sum(C[(k, "both")] for k in ORDER) > 0]

# print size: the text width of the article (6.5 in); classes reached mostly through clip clusters first, so the short
# bars are on the right under the legend (the table keeps ORDER)
CLIP_FIRST = [ORDER[i] for i in (3, 5, 6, 7, 8, 0, 4, 1, 2)]
fig, ax = plt.subplots(figsize=(6.5, 2.0))
x = np.arange(len(CLIP_FIRST)); bot = np.zeros(len(CLIP_FIRST))
for s, lab, col in show:
    v = np.array([C[(k, s)] for k in CLIP_FIRST])
    ax.bar(x, v, bottom=bot, color=col, label=lab, width=0.7, edgecolor="white", linewidth=0.6); bot += v
for i, k in enumerate(CLIP_FIRST): ax.text(i, bot[i] + 1.5, str(C[(k, "n")]), ha="center", fontsize=7.5)
ax.set_xticks(x); ax.set_xticklabels(CLIP_FIRST, fontsize=7); ax.set_xlim(-0.55, len(CLIP_FIRST) - 0.45)
ax.set_ylabel("breakpoints", fontsize=8.5); ax.tick_params(axis="y", labelsize=8)
ax.spines[["top", "right"]].set_visible(False); ax.set_ylim(0, bot.max() * 1.1)
leg = ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=1, borderaxespad=0.0, handlelength=1.4,
                title="furthest stage reached", title_fontsize=8)
leg._legend_box.align = "left"
fig.tight_layout(pad=0.3)
for ext in ("png", "pdf"): fig.savefig(f"{O}/fig_bp_cov_by_path.{ext}", dpi=200)
print(open(f"{O}/bp_cov_by_path.tsv").read())
