#!/usr/bin/env python3
"""Running time and memory of the pipeline of each caller, from the GNU time reports (/usr/bin/time -v) of run_pair.sh
($RESULTS/<pair>/time) and of the timed default calls of runtime.sh ($RESULTS/runtime/<pair>/time).

For each caller, the steps its pipeline needs from the alignment of the reads to the calls; read extraction and the
preparation of the reference are common to all and not counted.
  VESPA       error correction, alignment of the corrected reads, DeepVariant, whatshap phase, haplotag (whatshap
              haplotag + transfer of HP/PS onto the corrected alignments), index, specific strings, call
  Severus     raw-read alignment, DeepVariant, whatshap phase, haplotag (whatshap haplotag + transfer onto the raw
              alignments), call
  SAVANA      raw-read alignment, call
  nanomonsv   raw-read alignment, parse of tumor and normal, call
  Sniffles2   raw-read alignment, normal, tumor and combine
Wall and CPU (user + system) time of a step are summed over its reports (tumor and normal, chromosomes), which ran one
after the other; peak memory is the largest maximum resident set size. The total of a caller is the sum of its steps.
A step needed by more than one caller ran once and is listed under each.

Usage: summary.py RUNTIME_DIR      (RUNTIME_DIR = $RESULTS/runtime)
Output: RUNTIME_DIR/time_summary.tsv, RUNTIME_DIR/time_table.tex"""
import glob, os, re, sys

D = sys.argv[1]
R = os.environ["RESULTS"]
# dataset -> (pair of the steps up to the specific strings, pair of the alignments and tags, timed calls)
DATASETS = [("HG008", f"{R}/hg008/time", f"{R}/hg008/time", f"{D}/hg008/time"),
            ("COLO829", f"{R}/colo829_s200/time", f"{R}/colo829_s50/time", f"{D}/colo829_s50/time")]


def report(path):
    t = open(path).read()
    get = lambda k: re.search(re.escape(k) + r":\s*(.+)", t).group(1).strip()
    if get("Exit status") != "0":
        sys.exit(f"{path}: exit status {get('Exit status')}")
    wall = 0.0
    for x in get("Elapsed (wall clock) time (h:mm:ss or m:ss)").split(":"):
        wall = wall * 60 + float(x)
    cpu = float(get("User time (seconds)")) + float(get("System time (seconds)"))
    return wall, cpu, int(get("Maximum resident set size (kbytes)")) * 1024


def step(d, pattern):
    """wall s, CPU s, peak bytes, summed over the reports of directory d whose name matches pattern"""
    hit = [p for p in sorted(glob.glob(f"{d}/*.txt")) if re.fullmatch(pattern, os.path.basename(p)[:-4])]
    if not hit:
        sys.exit(f"no time report in {d} matches {pattern}")
    r = [report(p) for p in hit]
    return sum(x[0] for x in r), sum(x[1] for x in r), max(x[2] for x in r)


def join(*parts):
    return sum(p[0] for p in parts), sum(p[1] for p in parts), max(p[2] for p in parts)


def pipelines(up, al, ca):
    ec = step(up, r"hifiasm\.(tumor|normal)\.chr\w+")
    raw = step(al, r"align\.(tumor|normal)\.raw")
    dv, ph = step(up, r"deepvariant"), step(up, r"whatshap_phase")
    wh = step(up, r"whatshap_haplotag\.(tumor|normal)")
    return [
        ("VESPA", [("error correction", ec),
                   ("alignment, corrected reads", step(al, r"align\.(tumor|normal)\.ec")),
                   ("DeepVariant, normal", dv), ("whatshap phase, normal", ph),
                   ("haplotag", join(wh, step(al, r"tag\.(tumor|normal)\.ec"))),
                   ("index", step(up, r"vespa_index_base|extract_missing_reads|vespa_index_full")),
                   ("specific strings", step(up, r"vespa_search_(normal|tumor)|dedup_sfs")),
                   ("call", step(ca, r"vespa\.default"))]),
        ("Severus", [("alignment, raw reads", raw), ("DeepVariant, normal", dv), ("whatshap phase, normal", ph),
                     ("haplotag", join(wh, step(al, r"tag\.(tumor|normal)\.raw"))),
                     ("call", step(ca, r"severus\.default"))]),
        ("SAVANA", [("alignment, raw reads", raw), ("call", step(ca, r"savana\.default"))]),
        ("nanomonsv", [("alignment, raw reads", raw), ("parse, tumor and normal", step(ca, r"nanomonsv_parse\.(tumor|normal)")),
                       ("call", step(ca, r"nanomonsv_get\.default"))]),
        ("Sniffles2", [("alignment, raw reads", raw), ("normal", step(ca, r"sniffles\.normal")),
                       ("tumor, combine", step(ca, r"sniffles\.tumor\.default|sniffles_combine\.default"))]),
    ]


hm = lambda s: f"{round(s / 60) // 60}:{round(s / 60) % 60:02d}"
num = lambda x: f"{x:.0f}" if round(x, 1) >= 10 else f"{x:.1f}"
tsv, res = ["dataset\tcaller\tstep\twall_h\tcpu_h\tpeak_gb"], {}
for ds, up, al, ca in DATASETS:
    for caller, steps in pipelines(up, al, ca):
        steps = steps + [("total", join(*(v for _, v in steps)))]
        for name, (w, c, m) in steps:
            tsv.append(f"{ds}\t{caller}\t{name}\t{w / 3600:.3f}\t{c / 3600:.2f}\t{m / 2**30:.1f}")
            res[ds, caller, name] = (w, c, m)
with open(f"{D}/time_summary.tsv.part", "w") as f: f.write("\n".join(tsv) + "\n")
os.replace(f"{D}/time_summary.tsv.part", f"{D}/time_summary.tsv")

# rows of tab:time: one block per caller, HG008 and COLO829 side by side
lines = []
for caller, steps in pipelines(DATASETS[0][1], DATASETS[0][2], DATASETS[0][3]):
    if lines: lines.append("\\midrule")
    lines.append(f"\\multicolumn{{7}}{{@{{}}l}}{{\\emph{{{caller}}}}} \\\\")
    for name in [s for s, _ in steps] + ["total"]:
        cells = []
        for ds, *_ in DATASETS:
            w, c, m = res[ds, caller, name]
            cells += [hm(w), num(c / 3600), num(m / 2**30)]
        if name == "total":
            lines.append("\\quad \\textbf{total} & " + " & ".join(f"\\textbf{{{x}}}" for x in cells) + " \\\\")
        else:
            lines.append(f"\\quad {name} & " + " & ".join(cells) + " \\\\")
with open(f"{D}/time_table.tex.part", "w") as f: f.write("\n".join(lines) + "\n")
os.replace(f"{D}/time_table.tex.part", f"{D}/time_table.tex")
print("\n".join(tsv))
