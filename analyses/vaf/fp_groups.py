#!/usr/bin/env python3
"""False positives of the call sets of one pair -> svviz2 variant groups, one VCF per group.

The FP of a call set are the rows of Minda's <PRE>_<CALLSET>_fp.tsv of the pair's evaluation (one row per event; a BND
pair is one row with the mate as the _y record). On HG008 (regions clonal_and_subclonal) the calls that match a truth
event outside the regions are taken out (excluded-truth rule: ID_x also a TP of the run against the whole truth,
eval/out_alltruth), as rule_b.py does for the counts. Their number is asserted equal to the FP of eval/<regions>/summary.tsv.

Normalisation for svviz2 2.0a3, as for the truth events (truth_groups.py):
  - REF 'N' (Minda) -> the reference base; sequence-resolved records: END = POS + len(REF) - 1
  - sequence INS without anchor (len(ALT) == SVLEN) -> anchor base + ALT
  - <INS> with SVINSSEQ (nanomonsv) -> anchor + SVINSSEQ; <INS> without sequence -> not convertible
  - <DUP> -> <DUP:TANDEM> (the only duplication svviz2 accepts); <DEL>, <INV> kept with END
  - BND: ALT reduced to anchor + bracket (svviz2 stops on any other "complex event"), MATEID set; a mate missing from
    the row is built from the bracket (VCF 4.2 pairs t[p[ <-> ]p]t, t]p] <-> t]p], [p[t <-> [p[t)
  - intra-chromosomal BND pair -> the equivalent symbolic record (svviz2 skips breakends closer than 5 alignment
    distances, which for HiFi reads covers most intra-chromosomal pairs): A t[p[ + B ]p]t -> <DEL> A..B-1;
    A ]p]t + B t[p[ -> <DUP:TANDEM> A..B; t]p] or [p[t pairs -> <INV> A..B
  - INFO reduced to SVTYPE, END, SVLEN, MATEID (own header)
Identical normalised records of one pair are one variant (vid fpNNNNN; BND mates fpNNNNNa/b).

Usage: fp_groups.py PAIR_DIR OUT_DIR REF.fa CALLERS RUNS
  PAIR_DIR  $RESULTS/<pair> (eval/ of run_pair.sh); CALLERS e.g. "VESPA SEVERUS SAVANA NANOMONSV SNIFFLES2";
  RUNS e.g. "3 5 8 10"
Output: OUT_DIR/groups/<vid>.vcf, OUT_DIR/fp_map.tsv (callset caller s minda_id vid status), printed summary."""
import csv, os, re, sys, collections
import pysam

PD, O, REF = sys.argv[1], sys.argv[2], sys.argv[3]
CALLERS, RUNS = sys.argv[4].split(), [int(x) for x in sys.argv[5].split()]
if os.path.isdir(f"{PD}/eval/clonal_and_subclonal"):
    EV, PRE, ALLTRUTH = f"{PD}/eval/clonal_and_subclonal", "HG008", f"{PD}/eval/out_alltruth"
else:
    EV, PRE, ALLTRUTH = f"{PD}/eval/all", "COLO829", None
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))

fa = pysam.FastaFile(REF)
size = dict(zip(fa.references, fa.lengths))
base = lambda ch, p: fa.fetch(ch, p - 1, p).upper()
info_get = lambda info, k: (re.search(rf"(?:^|;){k}=([^;]*)", info) or [None, None])[1]
NUC = re.compile(r"[ACGT]+")
BND = re.compile(r"^([A-Za-z]*)([\[\]])([^:\[\]]+):(\d+)([\[\]])([A-Za-z]*)$")


class Skip(Exception):
    pass


def bnd_parse(alt):
    m = BND.match(alt)
    if not m or m.group(2) != m.group(5) or (m.group(1) and m.group(6)): raise Skip(f"BND ALT not parsed: {alt[:30]}")
    return bool(m.group(1)), m.group(2), m.group(3), int(m.group(4))


def bnd_alt(lead, b, c2, p2, t):
    return f"{t}{b}{c2}:{p2}{b}" if lead else f"{b}{c2}:{p2}{b}{t}"


def mate_form(lead, b):
    """form of the mate of a breakend (lead, bracket): t[p[ <-> ]p]t, t]p] <-> t]p], [p[t <-> [p[t"""
    return {(True, "["): (False, "]"), (False, "]"): (True, "["), (True, "]"): (True, "]"), (False, "["): (False, "[")}[(lead, b)]


def check_pos(ch, p):
    if ch not in size: raise Skip(f"contig {ch} not in the reference")
    if not 1 <= p <= size[ch]: raise Skip(f"position {ch}:{p} outside the contig")


def normalise(r):
    """FP row -> list of records (chrom, pos, ref, alt, info) forming one svviz2 variant; raises Skip(reason)"""
    t = r["SVTYPE_x"].upper()
    ch, p, ref, alt, info = r["#CHROM_x"], int(r["POS_x"]), r["REF_x"].upper(), r["ALT_x"], r["INFO_x"]
    check_pos(ch, p)
    if t == "BND" or ("[" in alt or "]" in alt):
        lead, b, c2, p2 = bnd_parse(alt)
        check_pos(c2, p2)
        y = None
        if r["ID_y"] != r["ID_x"] and ("[" in r["ALT_y"] or "]" in r["ALT_y"]):
            ly, by, cy, py = bnd_parse(r["ALT_y"])
            if (r["#CHROM_y"], int(r["POS_y"])) == (c2, p2) and (cy, py) == (ch, p) and (ly, by) == mate_form(lead, b):
                y = (ly, by)
        ly, by = y or mate_form(lead, b)     # mate as in the row when consistent, else built from the bracket
        if ch == c2:
            if p == p2: raise Skip("BND pair with both ends at one position")
            (a, la, ba), (bb, lb, bb_) = sorted([(p, lead, b), (p2, ly, by)])
            if (la, ba) == (True, "[") and (lb, bb_) == (False, "]"):
                if bb - a < 2: raise Skip("BND pair deleting nothing")
                return [(ch, a, base(ch, a), "<DEL>", f"SVTYPE=DEL;END={bb - 1};SVLEN={-(bb - 1 - a)}")]
            if (la, ba) == (False, "]") and (lb, bb_) == (True, "["):
                return [(ch, a, base(ch, a), "<DUP:TANDEM>", f"SVTYPE=DUP;END={bb};SVLEN={bb - a}")]
            if (la, ba) == (lb, bb_) and (la, ba) in ((True, "]"), (False, "[")):
                return [(ch, a, base(ch, a), "<INV>", f"SVTYPE=INV;END={bb};SVLEN={bb - a}")]
            raise Skip(f"intra-chromosomal BND pair of unexpected orientation {alt[:25]}")
        t1, t2 = base(ch, p), base(c2, p2)
        return [(ch, p, t1, bnd_alt(lead, b, c2, p2, t1), "SVTYPE=BND;MATEID=@2"),
                (c2, p2, t2, bnd_alt(ly, by, ch, p, t2), "SVTYPE=BND;MATEID=@1")]
    end = info_get(info, "END")
    if alt.startswith("<"):
        a = alt.upper()
        if a == "<INS>":
            seq = (info_get(info, "SVINSSEQ") or "").upper()
            n = info_get(info, "SVINSLEN")
            if not seq or not NUC.fullmatch(seq) or (n and int(n) != len(seq)):
                raise Skip("symbolic INS without a full ACGT sequence")
            t0 = base(ch, p)
            return [(ch, p, t0, t0 + seq, f"SVTYPE=INS;END={p};SVLEN={len(seq)}")]
        if end is None: raise Skip(f"{a} without END")
        e = int(end); check_pos(ch, e)
        if e <= p: raise Skip(f"{a} with END <= POS")
        if a == "<DEL>": return [(ch, p, base(ch, p), "<DEL>", f"SVTYPE=DEL;END={e};SVLEN={-(e - p)}")]
        if a.startswith("<DUP"): return [(ch, p, base(ch, p), "<DUP:TANDEM>", f"SVTYPE=DUP;END={e};SVLEN={e - p}")]
        if a == "<INV>": return [(ch, p, base(ch, p), "<INV>", f"SVTYPE=INV;END={e};SVLEN={e - p}")]
        raise Skip(f"unsupported symbolic ALT {a}")
    alt = alt.upper()
    if not NUC.fullmatch(alt): raise Skip("sequence ALT with characters other than ACGT")
    if ref == "N":
        t0 = base(ch, p)
        svlen = abs(int(info_get(info, "SVLEN") or 0))
        if t == "INS":
            alt = t0 + (alt[1:] if len(alt) == svlen + 1 else alt)
            ref = t0
        else:
            raise Skip(f"sequence {t} with REF N")
    elif fa.fetch(ch, p - 1, p - 1 + len(ref)).upper() != ref:
        raise Skip("REF differs from the reference")
    if not NUC.fullmatch(ref): raise Skip("REF with characters other than ACGT")
    if len(ref) == len(alt) == 1: raise Skip("single-base record")
    e = p + len(ref) - 1
    return [(ch, p, ref, alt, f"SVTYPE={t};END={e};SVLEN={len(alt) - len(ref)}")]


HEADER = ["##fileformat=VCFv4.2\n"] + [f"##contig=<ID={c},length={n}>\n" for c, n in size.items()] + [
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n',
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">\n',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length difference">\n',
    '##INFO=<ID=MATEID,Number=1,Type=String,Description="ID of the mate breakend">\n',
    '##ALT=<ID=DEL,Description="Deletion">\n', '##ALT=<ID=DUP:TANDEM,Description="Tandem duplication">\n',
    '##ALT=<ID=INV,Description="Inversion">\n', "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"]

summary_fp = {r["callset"]: int(r["FP"]) for r in rd(f"{EV}/summary.tsv") if r["method"] == "minda"}
gdir = f"{O}/groups"; os.makedirs(gdir, exist_ok=True)
fmap, seen_v, n = [], {}, 0
summary = collections.Counter()
for s in RUNS:
    for c in CALLERS:
        cs = f"{c}_t{s:02d}"
        rows = rd(f"{EV}/out/{PRE}_{cs}_fp.tsv")
        if ALLTRUTH:   # excluded-truth rule
            tp = f"{ALLTRUTH}/{PRE}_{cs}_tp.tsv"
            drop = {r["ID_x"] for r in rd(tp)} if os.path.isfile(tp) else set()
            rows = [r for r in rows if r["ID_x"] not in drop]
        assert len(rows) == summary_fp[cs], (PD, cs, len(rows), summary_fp[cs])
        for r in rows:
            try:
                recs = normalise(r)
                key = tuple(x[:4] + (re.sub(r"MATEID=@\d", "", x[4]),) for x in recs)
                if key not in seen_v:
                    n += 1; vid = f"fp{n:05d}"
                    ids = [vid] if len(recs) == 1 else [vid + "a", vid + "b"]
                    with open(f"{gdir}/{vid}.vcf.part", "w") as f:
                        f.writelines(HEADER)
                        for j, (ch, p, ref, alt, info) in enumerate(recs):
                            info = info.replace("@1", ids[0]).replace("@2", ids[-1])
                            f.write(f"{ch}\t{p}\t{ids[j]}\t{ref}\t{alt}\t.\tPASS\t{info}\n")
                    os.replace(f"{gdir}/{vid}.vcf.part", f"{gdir}/{vid}.vcf")
                    seen_v[key] = vid
                fmap.append((cs, c, s, r["Minda_ID"], seen_v[key], "ok"))
                summary[c, "ok"] += 1
            except Skip as e:
                fmap.append((cs, c, s, r["Minda_ID"], "", f"not convertible: {e}"))
                summary[c, "skip"] += 1
                summary["reason", str(e).split(":")[0]] += 1

with open(f"{O}/fp_map.tsv.part", "w") as f:
    f.write("callset\tcaller\ts\tminda_id\tvid\tstatus\n")
    for r in fmap: f.write("\t".join(map(str, r)) + "\n")
os.replace(f"{O}/fp_map.tsv.part", f"{O}/fp_map.tsv")
print(f"{os.path.basename(PD)}: {len(fmap)} FP, {n} svviz2 variants")
for k in sorted(summary, key=str): print("\t".join(map(str, k)), summary[k])
