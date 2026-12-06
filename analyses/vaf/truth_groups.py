#!/usr/bin/env python3
"""Ground-truth events of a dataset -> svviz2 variant groups, one VCF per group (a BND pair or one record).

hg008    records of the V0.5 ALL VCF that are events of the clonal and subclonal benchmark (base == True in the Minda
         support table of the pair's evaluation), with their BND mates; normalised:
           - INFO EVENT removed (Number=A in this header: pysam returns a tuple and svviz2 uses EVENT as the file name)
           - <DUP> -> <DUP:TANDEM>, the only duplication svviz2 accepts
           - BND: the sequence inside ALT next to the bracket is set to REF (svviz2 stops on any other "complex
             event"); the inserted bases at a junction are thus dropped
           - BND without its mate in the set are dropped (svviz2 genotypes mate pairs)
           - sequence-resolved records: END = POS + len(REF) - 1 (svviz2 rejects e.g. an INS with END at the end of
             the duplicated copy)
colo829  the truth of the evaluation (eval/all/gt.vcf):
           - INS dropped: symbolic <INS> without sequence, for which svviz2 cannot build an alternate allele
           - <DUP> -> <DUP:TANDEM>
           - BND: the anchor base inside ALT is set to REF (some records keep the GRCh37 base after the liftover);
             svviz2 uses only position and orientation. A BND pair (same EVENT, which svviz2 uses as the variant
             name) is one group.

Usage: truth_groups.py hg008 TRUTH_ALL.vcf SUPPORT.tsv OUT_DIR
       truth_groups.py colo829 GT.vcf OUT_DIR
Output: OUT_DIR/t_<name>.vcf, printed summary."""
import csv, os, re, sys

ds = sys.argv[1]
mate = lambda info: (re.search(r"(?:^|;)MATEID=([^;\t]*)", info) or [None, None])[1]
key = lambda c: (c[0], int(c[1]), c[2])


def write(path, header, rows):
    with open(path + ".part", "w") as f:
        f.writelines(header); f.writelines("\t".join(c) + "\n" for c in sorted(rows, key=key))
    os.replace(path + ".part", path)


if ds == "hg008":
    G, SUP, O = sys.argv[2:5]
    header, recs = [], {}
    for l in open(G):
        if l.startswith("#"): header.append(l); continue
        c = l.rstrip("\n").split("\t"); recs[c[2]] = c
    ids = set()
    for r in csv.DictReader(open(SUP), delimiter="\t"):
        if r["base"] == "True": ids.update(x for x in (r["ID_x"], r["ID_y"]) if x in recs)
    for i in list(ids):
        m = mate(recs[i][7])
        if m and m in recs: ids.add(m)
    out, dropped = {}, []
    for i in sorted(ids, key=lambda x: key(recs[x])):
        c = list(recs[i]); info = c[7]
        c[7] = re.sub(r";?EVENT=[^;]*", "", info).lstrip(";")
        t = re.search(r"SVTYPE=([^;]*)", info).group(1)
        if t == "DUP" and c[4].startswith("<DUP"): c[4] = "<DUP:TANDEM>"
        if t == "BND":
            m = mate(info)
            if not m or m not in ids: dropped.append((i, "no mate")); continue
            a = c[4]
            if re.match(r"^[\[\]][^\[\]]*[\[\]]", a): c[4] = re.match(r"^[\[\]][^\[\]]*[\[\]]", a).group(0) + c[3][-1]
            else: c[4] = c[3][0] + re.search(r"[\[\]][^\[\]]*[\[\]]$", a).group(0)
            c[3] = c[3][0] if not a.startswith(("[", "]")) else c[3][-1]
        if re.fullmatch(r"[ACGTN]+", c[3]) and re.fullmatch(r"[ACGTN]+", c[4]):
            c[7] = re.sub(r"(^|;)END=\d+", rf"\g<1>END={int(c[1]) + len(c[3]) - 1}", c[7])
        out[i] = c
    os.makedirs(O, exist_ok=True)
    seen, n = set(), 0
    for i in out:
        if i in seen: continue
        m = mate(out[i][7]) if "SVTYPE=BND" in out[i][7] else None
        g = [i] + ([m] if m and m in out else [])
        seen.update(g); n += 1
        write(f"{O}/t_{i}.vcf", header, [out[x] for x in g])
    print(f"hg008 truth: records {len(out)}, svviz2 variants {n}, dropped {dropped}")
else:
    G, O = sys.argv[2:4]
    header, groups = [], {}
    for l in open(G):
        if l.startswith("#"): header.append(l); continue
        c = l.rstrip("\n").split("\t")
        if "SVTYPE=INS" in c[7]: continue
        if "SVTYPE=DUP" in c[7]: c[4] = "<DUP:TANDEM>"
        if "SVTYPE=BND" in c[7]:
            m = re.match(r"^[\[\]][^\[\]]*[\[\]]", c[4])
            if m: c[4] = m.group(0) + c[3]
            else:
                m = re.search(r"[\[\]][^\[\]]*[\[\]]$", c[4])
                if m: c[4] = c[3] + m.group(0)
            name = re.search(r"EVENT=([^;\t]*)", c[7]).group(1)
        else:
            name = c[2]
        groups.setdefault(name, []).append(c)
    os.makedirs(O, exist_ok=True)
    for name, rows in groups.items(): write(f"{O}/t_{name}.vcf", header, rows)
    print(f"colo829 truth: svviz2 variants {len(groups)}")
