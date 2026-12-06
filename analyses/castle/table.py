#!/usr/bin/env python3
"""Supplementary Table "Default run of each caller on the HiFi reads, against its leave-one-out truth" (CASTLE pairs).

Reads the per-pair summaries of eval.sh (pair, caller, TP, FP, FN, ...) and writes
  OUT.tsv       one row per pair and caller, then per caller the mean (unweighted mean over the pairs of F1, precision
                and recall) and the pooled row (TP, FP and FN summed over the pairs, precision, recall and F1 from the sums)
  OUT.wide.tsv  the layout of the paper: one row per pair, then mean and pooled; F1, precision, recall of each caller
Usage: table.py OUT PAIR_SUMMARY.tsv...
"""
import csv
import sys

CALLERS = ("VESPA", "SEVERUS", "SAVANA", "NANOMONSV", "SNIFFLES")


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    return p, r, 2 * p * r / (p + r) if p + r else 0.0


def main(out, files):
    rows, pairs = {}, []
    for f in files:
        for r in csv.DictReader(open(f), delimiter="\t"):
            if r["pair"] not in pairs:
                pairs.append(r["pair"])
            rows[r["pair"], r["caller"]] = tuple(int(r[k]) for k in ("TP", "FP", "FN"))
    metric = {}   # (row, caller) -> (precision, recall, F1)
    with open(out + ".tsv", "w") as g:
        g.write("pair\tcaller\tTP\tFP\tFN\tprecision\trecall\tF1\n")
        for p in pairs:
            for c in CALLERS:
                t = rows[p, c]
                metric[p, c] = prf(*t)
                g.write(f"{p}\t{c}\t{t[0]}\t{t[1]}\t{t[2]}\t" + "\t".join(f"{x:.4f}" for x in metric[p, c]) + "\n")
        for c in CALLERS:
            m = [sum(metric[p, c][i] for p in pairs) / len(pairs) for i in range(3)]
            metric["mean", c] = tuple(m)
            g.write(f"mean\t{c}\t\t\t\t" + "\t".join(f"{x:.4f}" for x in m) + "\n")
        for c in CALLERS:
            t = [sum(rows[p, c][i] for p in pairs) for i in range(3)]
            metric["pooled", c] = prf(*t)
            g.write(f"pooled\t{c}\t{t[0]}\t{t[1]}\t{t[2]}\t" + "\t".join(f"{x:.4f}" for x in metric["pooled", c]) + "\n")
    with open(out + ".wide.tsv", "w") as g:
        g.write("pair\t" + "\t".join(f"{m}_{c}" for m in ("F1", "precision", "recall") for c in CALLERS) + "\n")
        for p in pairs + ["mean", "pooled"]:
            g.write(p + "\t" + "\t".join(f"{metric[p, c][i]:.3f}" for i in (2, 0, 1) for c in CALLERS) + "\n")


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
