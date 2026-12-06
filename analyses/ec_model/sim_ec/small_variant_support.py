#!/usr/bin/env python3
"""Functions for the short variants of the simulation, imported by 06_eval.py.
Types: SNV; INDEL_HP (the indel adds or removes copies of a single base that also flanks it:
a homopolymer length change, invisible after homopolymer compression); INDEL_other.
Alternative reads: primary alignments, MAPQ >= 60. SNV: base at POS equals ALT. Indel: the read has an indel of the
same type and length starting within +-WIN bp of POS (tolerates left/right placement in repeats).
Interval helpers: tree (merged intervals per chromosome), hit (overlap), inside (containment).
Arguments as seen by the importer: [THREADS] [PAD] [WIN] [MIN_ALT]."""
import bisect
import sys

THREADS = int(sys.argv[1]) if len(sys.argv) > 1 else 24
PAD = int(sys.argv[2]) if len(sys.argv) > 2 else 10
WIN = int(sys.argv[3]) if len(sys.argv) > 3 else 5
MIN_ALT = int(sys.argv[4]) if len(sys.argv) > 4 else 3


def tree(d):
    out = {}
    for c, L in d.items():
        L.sort()
        m = []
        for s, e in L:
            if m and s <= m[-1][1]:
                m[-1][1] = max(m[-1][1], e)
            else:
                m.append([s, e])
        out[c] = ([a for a, _ in m], [b for _, b in m])
    return out


def hit(t, c, s, e):
    if c not in t:
        return False
    st, en = t[c]
    i = bisect.bisect_right(st, e) - 1
    return i >= 0 and en[i] >= s


def inside(t, c, s, e):
    if c not in t:
        return False
    st, en = t[c]
    i = bisect.bisect_right(st, s) - 1
    return i >= 0 and en[i] >= e


def vtype(ref, alt, fa, c, p):
    if len(ref) == len(alt) == 1:
        return "SNV"
    if len(ref) == len(alt):
        return "MNV"
    # anchored indel: the changed bases follow the first (anchor) base
    d = alt[1:] if len(alt) > len(ref) else ref[1:]
    if len(set(d)) == 1:
        b = d[0]
        after = fa.fetch(c, p + len(ref), p + len(ref) + 1).upper()  # base after the REF allele
        if ref[0].upper() == b or after == b:
            return "INDEL_HP"
    return "INDEL_other"


def count_alt(bam, c, p, ref, alt, t):
    """Primary MAPQ-60 reads covering POS, and those carrying the ALT."""
    dp = na = 0
    if t == "SNV":
        for col in bam.pileup(c, p, p + 1, truncate=True, min_mapping_quality=60,
                              stepper="nofilter", ignore_orphans=False, min_base_quality=0):
            for pr in col.pileups:
                a = pr.alignment
                if a.is_secondary or a.is_supplementary:
                    continue
                dp += 1
                if not pr.is_del and not pr.is_refskip and a.query_sequence[pr.query_position].upper() == alt.upper():
                    na += 1
        return dp, na
    ins = len(alt) > len(ref)
    L = abs(len(alt) - len(ref))
    for a in bam.fetch(c, p, p + 1):
        if a.is_secondary or a.is_supplementary or a.mapping_quality < 60:
            continue
        if a.reference_start > p - WIN or a.reference_end < p + len(ref) + WIN:
            continue
        dp += 1
        rp = a.reference_start
        for op, n in a.cigartuples:
            if op in (0, 7, 8):
                rp += n
            elif op == 1:
                if ins and n == L and abs(rp - (p + 1)) <= WIN:
                    na += 1
                    break
            elif op == 2:
                if not ins and n == L and abs(rp - (p + 1)) <= WIN:
                    na += 1
                    break
                rp += n
            elif op == 3:
                rp += n
            if rp > p + WIN + len(ref):
                break
    return dp, na
