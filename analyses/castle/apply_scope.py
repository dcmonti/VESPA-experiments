#!/usr/bin/env python3
"""Apply a scope (BED of regions where the normal has lost heterozygosity) to a VCF already normalized by prep_vcf.py.

The rule with which the SEQC2 HCC1395 truth set was restricted (its Table S4), with the regions taken from the BED:
- an intra-chromosomal record (non-BND, or BND whose mate is on the same chromosome) is dropped when its leftmost
  anchor (POS, or min(POS, mate POS) for a BND, so that both mates get the same verdict) lies in a scope region;
- inter-chromosomal BNDs are kept.
Usage: apply_scope.py SCOPE.bed IN.vcf OUT.vcf   (counts on stderr)
"""
import re
import sys
from collections import defaultdict

BND_ALT = re.compile(r"[\[\]]([^\[\]:]+):(\d+)[\[\]]")


def main(bed, inp, out):
    reg = defaultdict(list)
    for l in open(bed):
        if l.strip() and not l.startswith("#"):
            c, s, e = l.split()[:3]
            reg[c].append((int(s), int(e)))
    inside = lambda c, p: any(s < p <= e for s, e in reg.get(c, ()))
    kept = dropped = 0
    with open(inp) as f, open(out, "w") as g:
        for line in f:
            if line.startswith("#"):
                g.write(line)
                continue
            c = line.split("\t", 8)
            chrom, pos = c[0], int(c[1])
            m = BND_ALT.search(c[4])
            if m and m.group(1) != chrom:
                g.write(line); kept += 1
                continue
            left = min(pos, int(m.group(2))) if m else pos
            if inside(chrom, left):
                dropped += 1
            else:
                g.write(line); kept += 1
    print(f"{inp}: kept {kept}, dropped {dropped} (normal-LOH scope {bed})", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
