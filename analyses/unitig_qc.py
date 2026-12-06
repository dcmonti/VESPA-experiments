#!/usr/bin/env python3
"""Accuracy and completeness of the unitigs of one normal against the curated assembly HG008-N v6.3 (both haplotypes):
the QV and "HG008-N v6.3 covered" rows of Supplementary Table tab:lowcov-germline-set (qv, cov_diploid).

Inputs: the unitigs (FASTA, gz), OUT/utg_vs_v63.paf.gz (minimap2 -x asm5 -c --eqx --secondary=no, primary records
tp:A:P), OUT/kmer.tsv (k-mer counts of vespa_variants.sh: unitig k-mers and those absent from v6.3, meryl k = 21),
the v6.3 sequence lengths (two columns: name, length) and gaps (BED).

Metrics (long format, one per line):
  unitigs           n, Mb, N50 kb, longest kb (as the table)
  alignment         aligned_mb: unitig bases in primary alignments (union per unitig); aligned_share of the unitig Mb;
                    unaligned_n / unaligned_mb: unitigs with no primary alignment; off_chrom_mb: aligned unitig bases
                    whose target is a chromosome scaffold other than the unitig's (prefix chrN_), unassigned contigs
                    not counted as off; na50_kb: N50 of the query spans of the primary alignments
  errors            over the columns of the primary alignments (cg with =/X/I/D), per kb of aligned unitig sequence
                    (= + X + I): mismatch_kb, indel_events_kb, indel_bases_kb, err_events_kb (X + I and D events),
                    nm_kb (X + I and D bases); the same restricted to indels <= 50 bp (_le50) and the count of indels
                    > 50 bp (indel_gt50_n, indel_gt50_kb_bases)
  k-mer             kmer_total, kmer_missing, qv, kmer_err_kb (merqury: E = 1 - (1 - missing / total)^(1/k),
                    QV = -10 log10 E, errors per kb = 1000 E)
  coverage          share of the v6.3 bases outside the gaps covered by at least one primary alignment (union of the
                    target intervals): cov_diploid (all 64 sequences), cov_chrom (46 chrN_hapX), cov_hap1, cov_hap2
                    (chromosome scaffolds of one haplotype), cov_chrX (both chrX haplotypes); cov2_diploid: covered by
                    at least two primary alignments (unitigs that overlap on the assembly)
Per-sequence coverage in OUT/per_seq.tsv; the metrics in OUT/metrics.tsv.

Usage: unitig_qc.py LABEL UNITIGS.fa.gz V63_LENGTHS.tsv V63_GAPS.bed OUT [K=21]
"""
import gzip, math, os, re, sys
from collections import defaultdict

n, UTG, LENS, GAPS, D = sys.argv[1:6]
K = int(sys.argv[6]) if len(sys.argv) > 6 else 21
CG = re.compile(r"(\d+)([=XIDM])")


def n50(lengths, total=None):
    ls = sorted(lengths, reverse=True); h = (total if total is not None else sum(ls)) / 2; c = 0
    for x in ls:
        c += x
        if c >= h: return x
    return 0


def union(iv):
    """Merge sorted-able intervals; return list of disjoint (s, e)."""
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]: out[-1][1] = max(out[-1][1], e)
        else: out.append([s, e])
    return out


def depth2(iv):
    """Bases covered by at least two intervals."""
    ev = sorted([(s, 1) for s, e in iv] + [(e, -1) for s, e in iv])
    d = 0; last = None; tot = 0
    for p, x in ev:
        if d >= 2 and last is not None: tot += p - last
        d += x; last = p
    return tot


def overlap(a, b):
    """Total overlap between two lists of disjoint sorted intervals."""
    i = j = t = 0
    while i < len(a) and j < len(b):
        s, e = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if s < e: t += e - s
        if a[i][1] < b[j][1]: i += 1
        else: j += 1
    return t


# unitig lengths
ulen = {}
with gzip.open(UTG, "rt") as fh:
    name = None
    for l in fh:
        if l[0] == ">": name = l[1:].split()[0]; ulen[name] = 0
        else: ulen[name] += len(l.rstrip("\n"))

tlen = {l.split()[0]: int(l.split()[1]) for l in open(LENS)}
gaps = defaultdict(list)
for l in open(GAPS):
    f = l.split(); gaps[f[0]].append((int(f[1]), int(f[2])))
gaps = {k: union(v) for k, v in gaps.items()}

qiv = defaultdict(list); tiv = defaultdict(list); spans = []
cnt = defaultdict(int); off = 0
with gzip.open(f"{D}/utg_vs_v63.paf.gz", "rt") as fh:
    for l in fh:
        f = l.rstrip("\n").split("\t")
        if "tp:A:P" not in f[12:]: continue
        q, qs, qe, t, ts, te = f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])
        qiv[q].append((qs, qe)); tiv[t].append((ts, te)); spans.append(qe - qs)
        qc = q.split("_")[0]; tc = t.split("_")[0]
        if t.startswith("chr") and tc != qc: off += qe - qs
        cg = next(x[5:] for x in f[12:] if x.startswith("cg:Z:"))
        for num, op in CG.findall(cg):
            num = int(num)
            if op == "=": cnt["eq"] += num
            elif op == "X": cnt["x"] += num
            elif op in "ID":
                cnt[op + "_ev"] += 1; cnt[op + "_b"] += num
                if num <= 50: cnt[op + "_ev50"] += 1; cnt[op + "_b50"] += num
                else: cnt["gt50_n"] += 1; cnt["gt50_b"] += num
            else: sys.exit("cg with M: rerun minimap2 with --eqx")

m = []
tot = sum(ulen.values())
m += [("unitigs", len(ulen)), ("unitig_mb", round(tot / 1e6, 1)), ("unitig_n50_kb", round(n50(ulen.values()) / 1e3, 1)),
      ("unitig_max_kb", round(max(ulen.values()) / 1e3, 1))]
aligned = sum(e - s for v in qiv.values() for s, e in union(v))
unal = [u for u in ulen if u not in qiv]
m += [("aligned_mb", round(aligned / 1e6, 2)), ("aligned_share", round(aligned / tot, 4)),
      ("unaligned_n", len(unal)), ("unaligned_mb", round(sum(ulen[u] for u in unal) / 1e6, 2)),
      ("off_chrom_mb", round(off / 1e6, 2)), ("na50_kb", round(n50(spans, tot) / 1e3, 1))]
kb = (cnt["eq"] + cnt["x"] + cnt["I_b"]) / 1e3
r = lambda x: round(x / kb, 4)
m += [("aligned_columns_kb", round(kb, 1)), ("mismatch_kb", r(cnt["x"])),
      ("indel_events_kb", r(cnt["I_ev"] + cnt["D_ev"])), ("indel_bases_kb", r(cnt["I_b"] + cnt["D_b"])),
      ("err_events_kb", r(cnt["x"] + cnt["I_ev"] + cnt["D_ev"])), ("nm_kb", r(cnt["x"] + cnt["I_b"] + cnt["D_b"])),
      ("indel_events_le50_kb", r(cnt["I_ev50"] + cnt["D_ev50"])),
      ("err_events_le50_kb", r(cnt["x"] + cnt["I_ev50"] + cnt["D_ev50"])),
      ("nm_le50_kb", r(cnt["x"] + cnt["I_b50"] + cnt["D_b50"])),
      ("indel_gt50_n", cnt["gt50_n"]), ("indel_gt50_kb_bases", r(cnt["gt50_b"]))]

kt = os.path.join(D, "kmer.tsv")
if os.path.exists(kt):
    h, v = [l.rstrip("\n").split("\t") for l in open(kt)][:2]; kv = dict(zip(h, v))
    total, miss = int(kv["total"]), int(kv["missing_total"])
    E = 1 - (1 - miss / total) ** (1 / K)
    m += [("kmer_total", total), ("kmer_missing", miss), ("qv", round(-10 * math.log10(E), 2) if E > 0 else "inf"),
          ("kmer_err_kb", round(1000 * E, 4))]

# coverage of v6.3
per = []; grp = defaultdict(lambda: [0, 0]); cov2 = 0
for t, L in tlen.items():
    g = gaps.get(t, []); ng = L - sum(e - s for s, e in g)
    u = union(tiv.get(t, [])); c = sum(e - s for s, e in u) - overlap(u, g)
    cov2 += depth2(tiv.get(t, []))
    per.append((t, L, ng, c))
    chrom = re.match(r"chr[0-9XY]+_hap[12]$", t) is not None
    keys = ["diploid"] + (["chrom", "hap" + t[-1]] if chrom else []) + (["chrX"] if t.startswith("chrX_") else [])
    for k in keys: grp[k][0] += c; grp[k][1] += ng
for k in ("diploid", "chrom", "hap1", "hap2", "chrX"):
    m.append((f"cov_{k}", round(grp[k][0] / grp[k][1], 4) if grp[k][1] else "."))
m.append(("cov2_diploid", round(cov2 / grp["diploid"][1], 4)))

with open(f"{D}/per_seq.tsv", "w") as fo:
    fo.write("seq\tlength\tnon_gap\tcovered\tshare\n")
    for t, L, ng, c in per: fo.write(f"{t}\t{L}\t{ng}\t{c}\t{c / ng:.4f}\n")
with open(f"{D}/metrics.tsv", "w") as fo:
    fo.write("normal\tmetric\tvalue\n")
    for k, v in m: fo.write(f"{n}\t{k}\t{v}\n")
print(open(f"{D}/metrics.tsv").read())
