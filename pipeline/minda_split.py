#!/usr/bin/env python3
"""Minda truthset with one call set per invocation, in parallel, merged into the layout of a single invocation.

Minda scores every call set against the base independently (one-to-one within a call set), so N single-call-set runs give
the counts of one N-call-set run; Minda itself is single-threaded and walks the call sets one after the other.
Merged OUT_DIR: <sample>_<callset>_{tp,fp,fn}.tsv (moved), results/overall.tsv and results/SV_{type,length}_{TP,FP,FN}.tsv
(rows concatenated, header once, base row once), <sample>_support.tsv (truth columns from the first run, Minda_IDs joined,
one found/not-found column per call set, in the order of the TSV), <sample>_removed_records.txt (concatenated).
Each run's log is kept in OUT_DIR/split/<callset>.log. A call set without records (Minda cannot read it) is scored
TP 0, FP 0, FN = all base events, with an all-False support column.
Usage: minda_split.py MINDA_PYTHON MINDA_PY OUT_DIR JOBS --base BASE --tsv CALLERS.tsv [other minda truthset options]"""
import csv, os, shutil, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

py, minda, out, jobs = sys.argv[1:5]
args = sys.argv[5:]
tsv = args[args.index("--tsv") + 1]
sample = args[args.index("--sample_name") + 1] if "--sample_name" in args else None
rest = [a for i, a in enumerate(args) if a != "--tsv" and (i == 0 or args[i - 1] != "--tsv")]
calls = [l.rstrip("\n").split("\t") for l in open(tsv) if l.strip()]
# Minda fails on a VCF without records: an empty call set is scored TP 0, FP 0, FN = all base events, not found anywhere
empty = [n for pth, n in calls if not any(not l.startswith("#") for l in open(pth))]
calls = [c for c in calls if c[1] not in empty]
os.makedirs(f"{out}/split", exist_ok=True)
tmp = tempfile.mkdtemp(dir=out, prefix="split_tmp_")


def run(c):
    path, name = c
    d = f"{tmp}/{name}"; os.makedirs(d)
    with open(f"{d}/callers.tsv", "w") as f: f.write(f"{path}\t{name}\n")
    with open(f"{out}/split/{name}.log", "w") as log:
        subprocess.run([py, minda, "truthset", "--tsv", f"{d}/callers.tsv", "--out_dir", f"{d}/out"] + rest,
                       check=True, stdout=log, stderr=subprocess.STDOUT)
    return name


with ThreadPoolExecutor(int(jobs)) as ex:
    names = list(ex.map(run, calls))

os.makedirs(f"{out}/results", exist_ok=True)
pre = f"{sample}_" if sample else ""
sup_rows, sup_head, removed = None, None, []
tables = {}
for name in names:
    d = f"{tmp}/{name}/out"
    for f in os.listdir(d):
        if f.endswith(("_tp.tsv", "_fp.tsv", "_fn.tsv")) and not f.startswith(f"{pre}base_"):
            shutil.move(f"{d}/{f}", f"{out}/{f}")
        elif f.endswith(("_tp.tsv", "_fp.tsv", "_fn.tsv")) and name == names[0]:
            shutil.move(f"{d}/{f}", f"{out}/{f}")
    for f in os.listdir(f"{d}/results"):
        rows = list(csv.reader(open(f"{d}/results/{f}"), delimiter="\t"))
        if f not in tables: tables[f] = [rows[0]]
        tables[f] += [r for r in rows[1:] if not (r and r[0] == "base" and name != names[0])]
    sp = list(csv.reader(open(f"{d}/{pre}support.tsv"), delimiter="\t"))
    h = sp[0]; k = h.index("base")
    if sup_rows is None:
        sup_head, sup_rows = h[:k + 1], [r[:k + 1] for r in sp[1:]]
        ids = [r[h.index("ID_x")] for r in sp[1:]]
    else:
        assert [r[h.index("ID_x")] for r in sp[1:]] == ids, f"truth rows differ for {name}"
        mi = h.index("Minda_IDs")
        for r, s in zip(sup_rows, sp[1:]):
            r[mi] = ",".join(x for x in (r[mi], s[mi]) if x and x != ".")
    sup_head += h[k + 1:]
    for r, s in zip(sup_rows, sp[1:]): r += s[k + 1:]
    rr = f"{d}/{pre}removed_records.txt"
    if os.path.isfile(rr): removed.append(open(rr).read())
nbase = next(int(r[1]) for r in tables["overall.tsv"][1:] if r[0] == "base")
for name in empty:
    tables["overall.tsv"].append([name, 0, nbase, 0, 0, 0, 0, 0, nbase])
    sup_head.append(name)
    for r in sup_rows: r.append("False")
for f, rows in tables.items():
    with open(f"{out}/results/{f}", "w") as fh: csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
with open(f"{out}/{pre}support.tsv", "w") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n"); w.writerow(sup_head); w.writerows(sup_rows)
with open(f"{out}/{pre}removed_records.txt", "w") as fh: fh.write("".join(removed))
shutil.rmtree(tmp)
