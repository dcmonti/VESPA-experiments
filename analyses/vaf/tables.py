#!/usr/bin/env python3
"""Tables of the VAF analysis (vaf.sh), from the svviz2 reports of every sample.

VAF of a variant: walt / (walt + wref), walt and wref the svviz2 'weighted_count' rows of the alternate and reference
allele truncated to integers (the computation of the GIAB SVVIZBYDATASET field of the HG008 truth); alt and ref are the
'count' rows. An event of the truth has a VAF when svviz2 counts at least one ALT read (walt > 0).
A report is named after the svviz2 variant: the record ID, or for a BND pair the ID of one mate (HG008) or the EVENT
(COLO829); FP variants are fpNNNNN, BND mates fpNNNNNa/b.
Status of an FP: ok (VAF measured; walt = 0 gives VAF 0), or unmeasured: not convertible (fp_groups.py), timeout,
no report (svviz2 skipped or failed on the variant), no reads (walt + wref = 0). An FP enters the class "VAF < x" if
measured with VAF < x or unmeasured.

Outputs (in OUT = $RESULTS/vaf):
  vaf_events.<dataset>.tsv   per truth event of the evaluation: svtype, alt, ref, vaf, walt, wref, wvaf, giab_alt,
                             giab_total (HG008), subclonal, and found (True/False) for every call set of the evaluation
  vaf_mix.tsv                HG008 per truth event: wvaf of the tumor sample and walt, wref, wvaf in each mixture
  fp_vaf.tsv                 per FP of every sample: callset, caller, s, Minda ID, variant, status, walt, wref, wvaf
  fp_class_summary.tsv       per sample and call set: FP, measured, walt0, unmeasured by reason, FP_class_lt0.10/0.20
  low_vaf_callers.tsv        Figure 3b: per dataset, s and caller, the events with VAF < 0.20 (n), found (TP), the FP of
                             the class, FN = n - TP, F1 = 2 TP / (2 TP + FP + FN)
  low_vaf_purity.tsv         Figure purity c: per tumor read fraction rho and caller at s = 3, the events whose VAF in
                             the sample (rho = 1 the tumor, rho < 1 the mixture) is < 0.10, TP, FP of the class, F1
  vaf_classes.tsv            Supplementary VAF heatmaps: per dataset and call set, events found in the cumulative
                             classes VAF < 0.10, < 0.20, any VAF, and without VAF
Usage: tables.py OUT"""
import csv, glob, os, re, sys, collections

OUT = sys.argv[1]
R = os.environ["RESULTS"]
CALLERS = ["VESPA", "SEVERUS", "SAVANA", "NANOMONSV", "SNIFFLES2"]
# dataset -> (pair, Minda support table of the evaluation, runs of Figure 3b)
DATASETS = {"hg008": ("hg008", "eval/clonal_and_subclonal/out/HG008_support.tsv", (3, 5, 8, 10)),
            "colo829": ("colo829_s50", "eval/all/out/COLO829_support.tsv", (3, 5, 8, 10))}
MIX = [("hg008_rho50", 0.5), ("hg008_rho25", 0.25), ("hg008_rho12", 0.125)]
THR = (0.10, 0.20)
CALLERS_LOW, PURITY_LOW, PURITY_S = 0.20, 0.10, 3
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))


def write(path, rows, head=None):
    head = head or list(rows[0])
    with open(path + ".part", "w") as f:
        w = csv.DictWriter(f, fieldnames=head, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    os.replace(path + ".part", path)


def counts(path):
    c = {}
    for r in csv.DictReader(open(path), delimiter="\t"):
        if r["key"] in ("count", "weighted_count") and r["allele"] in ("alt", "ref"):
            c[r["key"], r["allele"]] = int(float(r["value"]))
    return tuple(c.get((k, a)) for k in ("count", "weighted_count") for a in ("alt", "ref"))


def reports(sample):
    """report name (first field of the file name, mate suffix a/b of FP variants dropped) -> (alt, ref, walt, wref)"""
    out = {}
    for p in glob.glob(f"{OUT}/{sample}/reports/*.report.tsv"):
        i = os.path.basename(p).split(".")[0]
        out[re.sub(r"^(fp\d{5})[ab]$", r"\1", i)] = counts(p)
    return out


def event_keys(r):
    k = [r["ID_x"], r["ID_y"]]
    for t in ("MATEID", "EVENT"):
        m = re.search(rf"(?:^|;){t}=([^;]*)", r["INFO_x"])
        if m: k.append(m.group(1))
    return k


def wvaf(c):
    return c[2] / (c[2] + c[3]) if c and c[2] is not None and c[3] is not None and c[2] + c[3] > 0 else None


def is_run(k):
    return k.split("_")[0] in CALLERS and re.fullmatch(r"[A-Z0-9]+_(t\d+|default)", k) is not None


# ---- truth events
EV = {}
for ds, (pair, sup, _) in DATASETS.items():
    rep = reports(pair)
    rows = [r for r in rd(f"{R}/{pair}/{sup}") if r["base"] == "True"]
    runs = [k for k in rows[0] if is_run(k)]
    out = []
    for r in rows:
        c = next((rep[k] for k in event_keys(r) if k in rep), None)
        alt, ref, walt, wref = c or (None,) * 4
        vaf = alt / (alt + ref) if alt is not None and ref is not None and alt + ref > 0 else None
        wv = wvaf(c)
        g = re.search(r"HG8T-PB-Hifi-116x:(\d+)/(\d+)", r["INFO_x"])
        out.append({"event": r["ID_x"], "svtype": r["SVTYPE"], "alt": "" if alt is None else alt,
                    "ref": "" if ref is None else ref, "vaf": "" if vaf is None else f"{vaf:.4f}",
                    "walt": "" if walt is None else walt, "wref": "" if wref is None else wref,
                    "wvaf": "" if wv is None else f"{wv:.4f}",
                    "giab_alt": g.group(1) if g else "", "giab_total": g.group(2) if g else "",
                    "subclonal": (re.search(r"SUBCLONAL=([^;]*)", r["INFO_x"]) or [None, ""])[1],
                    **{k: r[k] for k in runs}})
    write(f"{OUT}/vaf_events.{ds}.tsv", out)
    EV[ds] = (out, runs)
    print(f"{ds}: {len(out)} events, {sum(o['walt'] not in ('', 0) for o in out)} with VAF")

# ---- truth events in the mixtures
hg_pair, hg_sup, _ = DATASETS["hg008"]
rows = [r for r in rd(f"{R}/{hg_pair}/{hg_sup}") if r["base"] == "True"]
mixes = [(p, rho) for p, rho in MIX if os.path.isdir(f"{OUT}/{p}/reports")]
rep_t = reports(hg_pair)
rep_m = {p: reports(p) for p, _ in mixes}
VMIX = collections.defaultdict(dict)
mix_rows = []
for r in rows:
    t = wvaf(next((rep_t[k] for k in event_keys(r) if k in rep_t), None))
    o = {"event": r["ID_x"], "svtype": r["SVTYPE"],
         "subclonal": (re.search(r"SUBCLONAL=([^;]*)", r["INFO_x"]) or [None, ""])[1],
         "wvaf_tumor": "" if t is None else f"{t:.4f}"}
    for p, _ in mixes:
        c = next((rep_m[p][k] for k in event_keys(r) if k in rep_m[p]), None); m = wvaf(c)
        o[f"{p}_walt"] = "" if not c else c[2]; o[f"{p}_wref"] = "" if not c else c[3]
        o[f"{p}_wvaf"] = "" if m is None else f"{m:.4f}"
        if m is not None: VMIX[p][r["ID_x"]] = m
    mix_rows.append(o)
if mixes: write(f"{OUT}/vaf_mix.tsv", mix_rows)

# ---- FP of every sample
fp_rows = []
for fm in sorted(glob.glob(f"{OUT}/*/fp_map.tsv")):
    sample = os.path.basename(os.path.dirname(fm))
    rep = reports(sample)
    for r in rd(fm):
        o = dict(sample=sample, **r, walt="", wref="", wvaf="")
        if r["vid"]:
            c = rep.get(r["vid"])
            log = f"{OUT}/{sample}/logs/{r['vid']}.log"
            rc = None
            if os.path.isfile(log):
                ex = [m.group(1) for l in open(log, errors="replace") for m in [re.search(r"exit (\d+)$", l.rstrip("\n"))] if m]
                rc = int(ex[-1]) if ex else None
            if c is None:
                o["status"] = "timeout" if rc == 124 else ("not run" if rc is None else "no report")
            elif c[2] is None or c[3] is None or c[2] + c[3] == 0:
                o["status"] = "no reads"
            else:
                o.update(walt=c[2], wref=c[3], wvaf=f"{c[2] / (c[2] + c[3]):.4f}")
        fp_rows.append(o)
write(f"{OUT}/fp_vaf.tsv", fp_rows)
cls = collections.defaultdict(collections.Counter)
for o in fp_rows:
    c = cls[o["sample"], o["callset"]]; c["FP"] += 1
    if o["status"] == "ok":
        c["measured"] += 1; v = float(o["wvaf"])
        for t in THR: c[f"lt{t:.2f}"] += v < t
        c["walt0"] += int(o["walt"]) == 0
    else:
        c["unmeasured"] += 1; c["u: " + o["status"].split(":")[0]] += 1
        for t in THR: c[f"lt{t:.2f}"] += 1
reasons = sorted({x for c in cls.values() for x in c if x.startswith("u: ")})
cols = ["FP", "measured", "walt0", "unmeasured"] + reasons + [f"lt{t:.2f}" for t in THR]
write(f"{OUT}/fp_class_summary.tsv",
      [dict(sample=k[0], callset=k[1], **{("FP_class_" + c if c.startswith("lt") else c): cls[k][c] for c in cols})
       for k in sorted(cls)])

f1 = lambda tp, fp, n: 2 * tp / (2 * tp + fp + n - tp) if 2 * tp + fp + n - tp else 0.0

# ---- Figure 3b: events with VAF < 0.20, s = 3, 5, 8, 10
out = []
for ds, (pair, _, grid) in DATASETS.items():
    ev, _ = EV[ds]
    low = [e for e in ev if e["walt"] not in ("", 0) and float(e["wvaf"]) < CALLERS_LOW]
    for s in grid:
        for c in CALLERS:
            cs = f"{c}_t{s:02d}"
            tp = sum(e[cs] == "True" for e in low); fp = cls[pair, cs][f"lt{CALLERS_LOW:.2f}"]
            out.append(dict(dataset=ds, s=s, caller=c, n=len(low), TP=tp, FP=fp, FN=len(low) - tp,
                            F1=f"{f1(tp, fp, len(low)):.4f}", FP_all=cls[pair, cs]["FP"]))
write(f"{OUT}/low_vaf_callers.tsv", out)

# ---- Figure purity c: events with VAF in the sample < 0.10, s = 3
ev, _ = EV["hg008"]
full = {e["event"]: float(e["wvaf"]) for e in ev if e["walt"] not in ("", 0)}
found = {e["event"]: e for e in ev}
out = []
for p, rho in [(hg_pair, 1.0)] + mixes:
    if p == hg_pair:
        vs, sup = full, found
    else:
        missing = sorted(set(full) - set(VMIX[p]))
        if missing: print(f"WARNING {p}: {len(missing)} events with a VAF in the tumor and none in the mixture: {missing}")
        vs = {e: v for e, v in VMIX[p].items() if e in full}
        sup = {r["ID_x"]: r for r in rd(f"{R}/{p}/{hg_sup}") if r["base"] == "True"}
    low = [e for e in sup if e in vs and vs[e] < PURITY_LOW]
    for c in CALLERS:
        cs = f"{c}_t{PURITY_S:02d}"
        tp = sum(sup[e][cs] == "True" for e in low); fp = cls[p, cs][f"lt{PURITY_LOW:.2f}"]
        out.append(dict(rho=rho, pair=p, s=PURITY_S, caller=c, n=len(low), TP=tp, FP=fp, FN=len(low) - tp,
                        F1=f"{f1(tp, fp, len(low)):.4f}", FP_all=cls[p, cs]["FP"]))
write(f"{OUT}/low_vaf_purity.tsv", out)

# ---- Supplementary VAF heatmaps: cumulative classes for every call set of the evaluation
out = []
for ds, (ev, runs) in EV.items():
    est = [e for e in ev if e["walt"] not in ("", 0)]
    classes = [(f"lt{t:.2f}", [e for e in est if float(e["wvaf"]) < t]) for t in THR] + [("any", est)] + \
              [("no_vaf", [e for e in ev if e["walt"] in ("", 0)])]
    for k in runs:
        row = {"dataset": ds, "callset": k}
        for name, m in classes:
            row[f"n_{name}"] = len(m); row[f"TP_{name}"] = sum(e[k] == "True" for e in m)
        out.append(row)
write(f"{OUT}/vaf_classes.tsv", out)
print(f"tables written to {OUT}")
