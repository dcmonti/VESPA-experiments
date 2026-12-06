#!/usr/bin/env python3
"""Excluded-truth rule (Minda with --bed): a call that matches a truth event outside the regions is neither a
TP nor an FP. The BED run (out/) gives TP, FN and the FP calls; the run against the whole truth without BED (out_alltruth/)
gives which calls match some truth event. An FP call of the BED run that is a TP of the whole-truth run matched a truth
event the BED removed: it is taken out of the FP count. Calls are identified by the ID of their first record (ID_x), the
same in both runs (same VCF).
Writes out/results/overall_rule.tsv with the columns of overall.tsv.
Usage: rule_b.py RUN_DIR"""
import csv, os, sys

d = sys.argv[1]
rows = list(csv.DictReader(open(f"{d}/out/results/overall.tsv"), delimiter="\t"))


def call_ids(p):
    return {r["ID_x"] for r in csv.DictReader(open(p), delimiter="\t")} if os.path.isfile(p) else set()


with open(f"{d}/out/results/overall_rule.tsv", "w") as o:
    w = csv.writer(o, delimiter="\t", lineterminator="\n")
    w.writerow(["Caller", "True Positives", "False Negatives", "False Positives", "Precision", "Recall", "F1 Score",
                "FP matched to excluded truth"])
    for r in rows:
        c = r["Caller"]
        tp, fn, fp = int(r["True Positives"]), int(r["False Negatives"]), int(r["False Positives"])
        excl = sorted(call_ids(f"{d}/out/HG008_{c}_fp.tsv") & call_ids(f"{d}/out_alltruth/HG008_{c}_tp.tsv")) if c != "base" else []
        fp -= len(excl)
        p = tp / (tp + fp) if tp + fp else 0
        rc = tp / (tp + fn) if tp + fn else 0
        f1 = 2 * p * rc / (p + rc) if p + rc else 0
        w.writerow([c, tp, fn, fp, p, rc, f1, ",".join(excl) or "."])
