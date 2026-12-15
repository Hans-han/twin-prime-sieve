"""Minimum number of short-pair rows with prescribed integer column totals.

Input: JSON with keys shifts, distance, and strata. Each stratum supplies
'rows' and 'counts' in the order of shifts. Output atoms are a run-length
encoding of an attaining hit table, using the shift values as column names.
No independence or arithmetic realizability is imposed on the rows.
"""
import argparse
from fractions import Fraction
import json
from pathlib import Path


def extremal(shifts, distance, rows, counts):
    if (type(rows) is not int or rows <= 0 or type(distance) is not int or distance < 0
            or len(shifts) != len(counts) or any(type(h) is not int for h in shifts)
            or len(set(shifts)) != len(shifts)
            or any(type(x) is not int or not 0 <= x <= rows for x in counts)):
        raise ValueError("Require distinct integer shifts, nonnegative integer distance,"
                         " positive row count and one integer total per shift in [0,rows].")
    data = sorted(zip(shifts, counts))
    bound = Fraction(0)
    witness = []
    # Every clique is contained in one window. For each size only the
    # columns with largest counts can maximize the numerator.
    for i, (left, _) in enumerate(data):
        window = sorted(((c, h) for h, c in data[i:] if h <= left+distance),
                        reverse=True)
        total = 0
        for k, (c, _) in enumerate(window, 1):
            total += c
            if k >= 2 and (total-rows) > (k-1)*bound:
                bound = Fraction(total-rows, k-1)
                witness = sorted(h for _, h in window[:k])
    bad = -(-bound.numerator//bound.denominator)
    good = rows-bad
    # Successive arcs on a circle are disjoint within every distance window.
    # Prefixes in the last block make up the remaining marginals.
    changes = {0:set(), good:set(), rows:set()}

    def add(a,b,h):
        if a < b:
            for u in (a,b):
                changes.setdefault(u,set()).symmetric_difference_update([h])

    pointer = 0
    for h,c in data:
        length = max(c-bad,0)
        if length:
            end = pointer+length
            add(pointer,min(end,good),h)
            add(0,end-good,h)
            pointer = end % good
        add(good,good+min(c,bad),h)

    cuts = sorted(changes)
    active = set()
    atoms = []
    for a,b in zip(cuts,cuts[1:]):
        active ^= changes[a]
        atoms.append({"rows":b-a, "hits":sorted(active)})
    return {"minimum_rows":bad, "fractional_probability":str(bound/rows),
            "maximizing_shifts":witness, "atoms":atoms}


def marked(shifts, distance, strata):
    if not strata:
        raise ValueError("Need at least one stratum")
    parts = [extremal(shifts,distance,s["rows"],s["counts"]) for s in strata]
    n = sum(s["rows"] for s in strata)
    b = sum(p["minimum_rows"] for p in parts)
    frac = sum(s["rows"]*Fraction(p["fractional_probability"])
               for s,p in zip(strata,parts))/n
    return {"rows":n,"minimum_rows":b,"minimum_probability":str(Fraction(b,n)),
            "fractional_probability":str(frac),"strata":parts}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    data = json.loads(parser.parse_args().input.read_text())
    print(json.dumps(marked(**data), indent=2))
