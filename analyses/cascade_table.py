#!/usr/bin/env python3
"""Supplementary Table tab:res-cascade: somatic signal and germline removal on HG008 for each content of the index, in
the clonal and subclonal regions of the V0.5 truth (and the clonal regions, as extra rows).

Per index (ref = GRCh38 only, utg = reference + contigs, full = full germline set, v63 = reference + HG008-N v6.3):
  SFS                 "placed SFS" row of bp_point_prov_tol50.tsv: n_bed (n), recall (R), area_bed_mb (Mb)
  candidate clusters  "clusters" row: the objects that pass the call's weight gate
  candidate SVs       n = n_sv_bed of the "candidate clusters" row (records, a pair of mate breakends once); R and Mb
                      those of the candidate clusters they come from ("candidate clusters" row)
  calls TP/FP         Minda (summary.tsv of the evaluation): no filters (call without the normal, every record), same
                      allele (call with the normal, every record), all filters (call with the normal, PASS records)
The reference-only index has the SFS stage only (no call).
Caption numbers: contigs (unitigs) and their N50, the normal reads added to the germline set and their share of the
corrected normal reads, the N50 of HG008-N v6.3.

Usage: cascade_table.py CASCADE_DIR UNITIGS.fa.gz NORMAL_EC.fa.gz EXTRACT_MISSING_LOG V63_LENGTHS.tsv > table.tsv
  CASCADE_DIR holds <ix>/bp_point_prov_tol50.tsv for ref utg full v63 and eval/<regions>/summary.tsv.
"""
import csv, gzip, re, sys

D, UTG, NEC, ADDED, V63LEN = sys.argv[1:6]
IDX = ["ref", "utg", "full", "v63"]
CALLS = {"utg": ("R2_refutg_nofilters", "R2b_refutg_incall", "R2b_refutg_pass"),
         "full": ("R3_full_nofilters", "R4_full_incall", "R5_full_pass"),
         "v63": ("R2w_refv63_nofilters", "R2wb_refv63_incall", "R2wb_refv63_pass")}


def n50(L):
    L = sorted(L, reverse=True); h, s = sum(L) / 2, 0
    for x in L:
        s += x
        if s >= h: return x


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


stage = {}
for ix in IDX:
    for r in csv.DictReader((l for l in open(f"{D}/{ix}/bp_point_prov_tol50.tsv") if not l.startswith("#")), delimiter="\t"):
        stage[(ix, r["bed"], r["stage"])] = r

out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
out.writerow(["regions", "row", "measure"] + IDX)
for bed in ("clonal_and_subclonal", "clonal"):
    minda = {r["callset"]: r for r in csv.DictReader(open(f"{D}/eval/{bed}/summary.tsv"), delimiter="\t")
             if r["method"] == "minda"}
    for name, st, nkey in (("SFS", "placed SFS", "n_bed"), ("candidate clusters", "clusters", "n_bed"),
                           ("candidate SVs", "candidate clusters", "n_sv_bed")):
        for meas, key in (("n", nkey), ("R", "recall"), ("Mb", "area_bed_mb")):
            row = []
            for ix in IDX:
                r = stage.get((ix, bed, st))
                ok = r is not None and (st == "placed SFS" or ix != "ref")
                row.append(r[key] if ok else "--")
            out.writerow([bed, name, meas] + row)
        r = stage[("full", bed, "placed SFS")]
        if name == "SFS": out.writerow([bed, "breakpoints", "points", r["points"], "", "", ""])
    for i, meas in enumerate(("no filters", "same allele", "all filters")):
        row = []
        for ix in IDX:
            m = minda.get(CALLS[ix][i]) if ix in CALLS else None
            row.append(f"{m['TP']}/{m['FP']}" if m else "--")
        out.writerow([bed, "calls TP/FP", meas] + row)

U = fasta_lengths(UTG)
nec = sum(1 for l in gzip.open(NEC, "rt") if l[0] == ">")
added = int(re.search(r"reads extracted: (\d+)", open(ADDED).read()).group(1))
v63 = [int(l.split()[1]) for l in open(V63LEN)]
print(f"# contigs {len(U)}, N50 {n50(U) / 1e6:.2f} Mb; normal reads added {added} of {nec} corrected "
      f"({100 * added / nec:.1f} %); HG008-N v6.3: {len(v63)} sequences, N50 {n50(v63) / 1e6:.1f} Mb")
