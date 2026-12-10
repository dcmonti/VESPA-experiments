#!/usr/bin/env python3
"""Supplementary Table tab:lowcov-germline-set: germline set and somatic signal on HG008 at each normal coverage.

Per normal (one column each):
  contigs, N50 (kb)              the unitigs of the normal (hifiasm r_utg, one run per chromosome)
  QV, HG008-N v6.3 covered       unitig_qc.py metrics.tsv: qv, cov_diploid
  tumor SFS, genome-wide         SFS written, from the vespa search log of the pair's tumor search (full germline set)
  tumor SFS, regions; Mb; R      "placed SFS" row of bp_point_prov_tol50.tsv of the full germline set, clonal and
                                 subclonal regions: n_bed, area_bed_mb, recall (points_cov)
  % of reference only            placed SFS inside the regions of the reference + contigs index and of the full germline
                                 set, as a percentage of those of the reference-only index (the same for every normal)

Usage: germline_set_table.py REF_BP_TABLE LABEL:UNITIGS:QC_DIR:DEDUP_LOG:UTG_BP_TABLE:FULL_BP_TABLE ... > table.tsv
"""
import csv, gzip, re, sys

BED = "clonal_and_subclonal"


def placed(p):
    for r in csv.DictReader((l for l in open(p) if not l.startswith("#")), delimiter="\t"):
        if r["bed"] == BED and r["stage"] == "placed SFS": return r
    sys.exit(f"no placed SFS row for {BED} in {p}")


def fasta_lengths(p):
    L, n = [], None
    with gzip.open(p, "rt") as f:
        for line in f:
            if line[0] == ">":
                if n is not None: L.append(n)
                n = 0
            else: n += len(line.rstrip("\n"))
    if n is not None: L.append(n)
    return L


def n50(L):
    L = sorted(L, reverse=True); h, s = sum(L) / 2, 0
    for x in L:
        s += x
        if s >= h: return x


ref_n = int(placed(sys.argv[1])["n_bed"])
cols, rows = [], {}
for spec in sys.argv[2:]:
    lab, utg, qc, dlog, utg_bp, full_bp = spec.split(":")
    cols.append(lab)
    L = fasta_lengths(utg)
    m = {l.split("\t")[1]: l.rstrip("\n").split("\t")[2] for l in list(open(f"{qc}/metrics.tsv"))[1:]}
    f, u = placed(full_bp), placed(utg_bp)
    v = [("contigs", len(L)), ("contigs N50 (kb)", f"{n50(L) / 1e3:.1f}"), ("contigs QV", m["qv"]),
         ("contigs HG008-N v6.3 covered", m["cov_diploid"]),
         ("tumor SFS, genome-wide", re.search(r"SFS: \d+ computed.* (\d+) written", open(dlog).read()).group(1)),
         ("tumor SFS, regions", f["n_bed"]), ("tumor SFS, regions, Mb", f["area_bed_mb"]),
         ("tumor SFS, regions, R", f"{float(f['recall']):.3f} ({f['points_cov']})"),
         ("% of reference only, contigs", f"{100 * int(u['n_bed']) / ref_n:.2f}"),
         ("% of reference only, germline set", f"{100 * int(f['n_bed']) / ref_n:.2f}")]
    for k, x in v: rows.setdefault(k, []).append(str(x))
w = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
w.writerow(["measure"] + cols)
for k, x in rows.items(): w.writerow([k] + x)
print(f"# reference-only SFS inside the regions: {ref_n}")
