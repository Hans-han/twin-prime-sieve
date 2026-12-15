"""Sharp bounds from total overlap counts alone. Uses exact arithmetic."""
from csv import writer
from fractions import Fraction as Q
from math import ceil, comb, factorial, floor, prod
from pathlib import Path
import sys
import overlap as o

OLD = (1, 2, 3, 5, 6, 8, 9)
NEW = (1, 3, 4, 6, 7, 8, 9)
NINE = (1, 2, 3, 4, 5, 7, 8, 9, 10)


def pairs(lo, hi, n):
    if n == 0:
        yield ()
        return
    for j in range(lo, hi-2*n+2):
        for rest in pairs(j+2, hi, n-1):
            yield (j, j+1) + rest


def vertices(limit, order, lower):
    """Extreme polynomials with value one at zero on {0, ..., limit}."""
    if not 1 <= order <= limit:
        raise ValueError("invalid degree")
    first = (1,) if lower else ()
    last = (limit,) if (order-len(first))%2 else ()
    for mid in pairs(1+len(first), limit-len(last), (order-len(first))//2):
        yield first+mid+last


def total_hist(s, joint):
    cap = o.cap((6*2**s)**2-1)
    h = [0] * (cap+1)
    for (a, b), n in joint.items():
        h[a+b] += n
    return h


def moments(h, order):
    return [sum(n*comb(d, i) for d, n in enumerate(h)) for i in range(order+1)]


def expect(values, data):
    """Newton transform. Only the supplied binomial moments are used."""
    result = 0
    for m in data:
        result += values[0]*m
        values = [y-x for x, y in zip(values, values[1:])]
    if any(values):
        raise ValueError("polynomial requires more moments")
    return result


def evaluate(roots, limit, data, lower):
    values = [prod(a-d for a in roots) for d in range(limit+1)]
    if any(v>0 if lower else v<0 for v in values[1:]):
        raise ValueError("invalid sign")
    return Q(expect(values, data), prod(roots))


def extremum(limit, data, lower):
    """Sharp real endpoint. Negative lower results are clipped at zero."""
    order = len(data)-1
    vals = [(evaluate(r, limit, data, lower), r)
            for r in vertices(limit, order, lower)]
    if lower:
        return max([(Q(0), ())]+vals)
    return min(vals)


def charlier(d, m, lam, shift=1):
    """Coefficient [t^m] exp(lam*t) (1-t)^(d-shift)."""
    x = d-shift
    def choose(j):
        return comb(x, j) if x >= 0 else (-1)**j * comb(j-x-1, j)
    return sum((-1)**j * choose(j) * Q(lam)**(m-j)/factorial(m-j)
               for j in range(m+1))


def table(source, dest):
    out = writer(dest, lineterminator="\n")
    out.writerow(["s", "order", "true_count", "lower", "upper", "lower_roots",
                  "upper_roots", "old7_signed", "revised7_signed", "fixed9_signed"])
    for s, joint in o.read_blocks(source).items():
        if s < 28:
            continue
        h = total_hist(s, joint)
        for r in (7, 9, 11):
            data = moments(h, r)
            lo, a = extremum(len(h)-1, data, True)
            hi, b = extremum(len(h)-1, data, False)
            if not lo <= h[0] <= hi:
                raise ValueError("origin outside certified interval")
            fixed = [evaluate(x,len(h)-1,data,True) if r == len(x) else ""
                     for x in (OLD, NEW, NINE)]
            out.writerow([s, r, h[0], ceil(lo), floor(hi),
                          " ".join(map(str,a)), " ".join(map(str,b)), *fixed])


if __name__ == "__main__":
    table(Path(__file__).with_name("expansion_counts.csv"), sys.stdout)
