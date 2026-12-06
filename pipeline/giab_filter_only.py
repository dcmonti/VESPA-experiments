#!/usr/bin/env python3
"""The GIAB HG008 preprocessing (decomposeINV_and_filterlt50bp.py) without the inversion
decomposition: the same size filter (its get_sv_size, imported, so the rule is identical), every other record written
unchanged, <INV> included. Used on COLO829, whose truth writes each inversion as one junction.
The MATEID header line is added as the GIAB script does, and records are sorted the same way.
Usage: giab_filter_only.py -i IN.vcf -o OUT.vcf [--min-size 50]"""
import argparse, os, sys
import pysam

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from decomposeINV_and_filterlt50bp import get_sv_size  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("-i", "--input", required=True)
ap.add_argument("-o", "--output", required=True)
ap.add_argument("--min-size", type=int, default=50)
a = ap.parse_args()

vin = pysam.VariantFile(a.input)
if "MATEID" not in vin.header.info:
    vin.header.info.add("MATEID", ".", "String", "ID of mate breakend")
order = {c: i for i, c in enumerate(vin.header.contigs)}
kept, filtered, inv = [], 0, 0
for r in vin:
    if get_sv_size(r, a.min_size) < a.min_size:
        filtered += 1
        continue
    if "INV" in r.alts[0] or r.info.get("SVTYPE") == "INV":
        inv += 1
    kept.append(r)
kept.sort(key=lambda r: (order.get(r.contig, 999999), r.pos))
vout = pysam.VariantFile(a.output, "wz" if a.output.endswith(".gz") else "w", header=vin.header)
for r in kept:
    vout.write(r)
vout.close()
print("--- Processing Summary ---")
print(f"SVs filtered (< {a.min_size}bp): {filtered}")
print(f"INVs decomposed:         0")
print(f"INVs kept:               {inv}")
print(f"Other SVs passed:        {len(kept) - inv}")
