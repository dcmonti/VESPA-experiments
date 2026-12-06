#!/usr/bin/env python3
"""Regions where the NORMAL has lost heterozygosity, from its own small-variant calls (DeepVariant, phased VCF).

Why: when the normal of a cell-line pair has lost one haplotype over a region, the germline SVs of that haplotype are
absent from the normal and present in the tumor, so every tumor/normal caller reports them as somatic and they enter
any caller consensus. This script derives these regions for any pair, so that truth sets and calls get the same scope.

Rule:
- PASS biallelic SNVs with GQ >= 20 on chr1-22X; het = 0/1 (phased or not), hom = 1/1;
- windows of 5 Mb; ratio het / (het + hom); a window is LOW when it has >= 50 SNVs and ratio < 0.15;
- a window that overlaps a centromere (--centromeres) is not evaluated (pericentromeric windows are often LOW by
  mapping alone);
- a region = >= 2 consecutive LOW windows (a run may cross non-evaluated windows); a run that touches a centromere
  window is extended to the centromere edge on its side.
On the HCC1395 normal it returns chr6p, chr16q and chrX, the regions removed from the SEQC2 truth set. In a male
normal chrX is hemizygous: its windows are LOW and the whole of chrX enters the scope.

Output: BED (chrom, start, end, n_windows, mean_ratio) on stdout; per-window table with --windows.
Usage: loh_scope.py PHASED.vcf.gz FAI CENTROMERES.bed [--windows W.tsv] > loh.bed
"""
import argparse
import gzip
import sys
from collections import defaultdict

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
W, MIN_N, LOW, MIN_RUN = 5_000_000, 50, 0.15, 2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("vcf"); ap.add_argument("fai"); ap.add_argument("centromeres")
    ap.add_argument("--windows")
    a = ap.parse_args()
    length = {l.split()[0]: int(l.split()[1]) for l in open(a.fai)}
    cen = defaultdict(list)
    for l in open(a.centromeres):
        c, s, e = l.split()[:3]
        cen[c].append((int(s), int(e)))
    het, hom = defaultdict(int), defaultdict(int)
    with gzip.open(a.vcf, "rt") as f:
        for l in f:
            if l[0] == "#":
                continue
            c = l.split("\t", 10)
            if c[0] not in length or c[0] not in CHROMS or c[6] != "PASS" or len(c[3]) != 1 or len(c[4]) != 1:
                continue
            keys, vals = c[8].split(":"), c[9].rstrip("\n").split(":")
            d = dict(zip(keys, vals))
            if int(d.get("GQ", 0) or 0) < 20:
                continue
            gt = d["GT"].replace("|", "/")
            k = (c[0], (int(c[1]) - 1) // W)
            if gt in ("0/1", "1/0"):
                het[k] += 1
            elif gt == "1/1":
                hom[k] += 1
    wout = open(a.windows, "w") if a.windows else None
    if wout:
        wout.write("chrom\tstart\tend\thet\thom\tratio\tstate\n")
    for chrom in CHROMS:
        n = (length[chrom] + W - 1) // W
        states = []
        for i in range(n):
            s, e = i * W, min((i + 1) * W, length[chrom])
            h, o = het[(chrom, i)], hom[(chrom, i)]
            r = h / (h + o) if h + o else float("nan")
            if any(cs < e and ce > s for cs, ce in cen[chrom]):
                st = "CEN"
            elif h + o < MIN_N:
                st = "NA"
            else:
                st = "LOW" if r < LOW else "OK"
            states.append((s, e, r, st))
            if wout:
                wout.write(f"{chrom}\t{s}\t{e}\t{h}\t{o}\t{r:.3f}\t{st}\n")
        i = 0
        while i < n:
            if states[i][3] != "LOW":
                i += 1
                continue
            j, lows = i, []
            while j < n and states[j][3] in ("LOW", "CEN", "NA"):
                if states[j][3] == "LOW":
                    lows.append(j)
                j += 1
            # trim trailing non-LOW windows; remember whether a centromere was touched on either side
            last = lows[-1]
            if len(lows) >= MIN_RUN:
                start, end = states[i][0], states[last][1]
                if i > 0 and states[i - 1][3] == "CEN":
                    start = max(ce for cs, ce in cen[chrom] if cs < states[i - 1][1])
                if last + 1 < n and states[last + 1][3] == "CEN":
                    end = min(cs for cs, ce in cen[chrom] if ce > states[last + 1][0])
                if i == 0:
                    start = 0
                if last == n - 1:
                    end = length[chrom]
                mean = sum(states[k][2] for k in lows) / len(lows)
                print(f"{chrom}\t{start}\t{end}\t{len(lows)}\t{mean:.3f}")
            i = last + 1


if __name__ == "__main__":
    main()
