"""Sharp bounds for compressed two-sided coverage data. Python 3.9+, stdlib."""
import csv
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path

ORIGIN = (0, 0)


def read_blocks(path=Path(__file__).with_name("twin_coverage.csv")):
    blocks = {}
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            s, a, b, n = map(int, (row[k] for k in ("s", "left", "right", "count")))
            h = blocks.setdefault(s, {})
            if min(a, b) < 0 or n <= 0 or (a, b) in h:
                raise ValueError("invalid or repeated cell")
            h[a, b] = n
    for s, h in blocks.items():
        if sum(h.values()) != 2**(s-1):
            raise ValueError("missing observations")
    return blocks


def cap(bound):
    # Largest number of distinct prime divisors >= 5 allowed by size.
    m = 1
    for i, p in enumerate((5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
                           53, 59, 61, 67, 71, 73, 79, 83, 89, 97)):
        if m*p > bound:
            return i
        m *= p
    raise ValueError("extend prime list")


def domain(s, h):
    n = 6 * 2**s
    m = cap(n*n-1)
    a, b = (max(k[i] for k in h) for i in (0, 1))
    if a > cap(n-1) or b > cap(n+1) or max(map(sum, h)) > m:
        raise ValueError("size bound exceeded")
    return [(i, j) for i in range(a+1) for j in range(b+1) if i+j <= m]


def moment(h, a, b):
    return sum(n*comb(i, a)*comb(j, b) for (i, j), n in h.items())


def diff(u, v):
    """Coefficient of x^i y^j in (1-x)^a (1-y)^b."""
    i, j = u
    a, b = v
    return (-1)**(i+j)*comb(a, i)*comb(b, j)


def pivot(table, i, j, den):
    # Each dictionary entry has common denominator den. Exchange nonbasic
    # variable j with basic variable i by fraction-free elimination.
    row = table[i]
    p = row[j]
    for k, line in enumerate(table):
        if k == i:
            continue
        q = line[j]
        if q or p != den:
            line[:] = [(p*x - q*y)//den for x, y in zip(line, row)]
            line[j] = -q
    row[j] = den
    return p


def solve(grid, h, r):
    """Minimize the origin, initially allowing a negative value there.

    A perturbation is a signed sum of the free differences. Represent each
    signed coefficient as the difference of two nonnegative variables.
    Non-origin cells are slacks. The objective maximizes the drop at (0,0).
    """
    free = [v for v in grid if min(v) and sum(v) > r]
    cells = grid[1:]
    f = len(free)
    nonbasic = list(range(2*f))
    basic = list(range(2*f, 2*f+len(cells)))
    table = []
    for u in cells:
        d = [diff(u, v) for v in free]
        table.append(d + [-x for x in d] + [h.get(u, 0)])
    table.append([-1]*f + [1]*f + [0])
    den = 1
    seen = set()
    bland = False
    while True:
        obj = table[-1]
        choices = [j for j in range(2*f) if obj[j] < 0]
        if not choices:
            break
        state = tuple(sorted(basic))
        if state in seen:
            bland = True
        seen.add(state)
        j = min(choices, key=lambda j: (0 if bland else obj[j], nonbasic[j]))
        _, _, i = min((Q(line[-1], line[j]), basic[i], i)
                      for i, line in enumerate(table[:-1]) if line[j] > 0)
        den = pivot(table, i, j, den)
        nonbasic[j], basic[i] = basic[i], nonbasic[j]

    values = {v: Q(table[i][-1], den) for i, v in enumerate(basic)}
    prices = {v: Q(obj[j], den) for j, v in enumerate(nonbasic)}
    alt = {u: values.get(2*f+i, 0) for i, u in enumerate(cells)}
    alt[ORIGIN] = h.get(ORIGIN, 0) - Q(obj[-1], den)
    poly = {u: -prices.get(2*f+i, 0) for i, u in enumerate(cells)}
    poly[ORIGIN] = 1
    return alt, poly


def check(grid, h, r, alt, poly):
    # Independent of the pivot path. Check a primal witness and the
    # pointwise minorant using a binomial transform, including the axes.
    if set(alt) != set(grid) or set(poly) != set(grid) or not set(h) <= set(grid):
        raise ValueError("wrong grid")
    if poly[ORIGIN] != 1 or any(alt[u] < 0 or poly[u] > 0 for u in grid[1:]):
        raise ValueError("invalid signs")
    for v in grid:
        if not min(v) or sum(v) <= r:
            if moment(h, *v) != moment(alt, *v):
                raise ValueError("moment mismatch")
        elif sum(diff(u, v)*poly[u] for u in grid) != 0:
            raise ValueError("minorant uses an unavailable moment")
    if sum(h[u]*poly[u] for u in h) != alt[ORIGIN]:
        raise ValueError("duality gap")


def integral_zero(grid, h, r, alt):
    """Try to round a rational zero witness in integer nullspace coordinates.

    Rounding is heuristic. Only an exactly checked nonnegative table counts.
    """
    H = h.get(ORIGIN, 0)
    if alt[ORIGIN] > 0:
        return None
    if not H:
        return dict(h)
    free = sorted((v for v in grid if min(v) and sum(v) > r),
                  key=lambda v: -sum(v))
    scale = Q(H, H-alt[ORIGIN])
    out = {u: h.get(u, 0) for u in grid}
    for v in free:
        target = (1-scale)*h.get(v, 0) + scale*alt[v]
        delta = round(target-out[v]) * (-1)**sum(v)
        if delta:
            for u in grid:
                out[u] += delta*diff(u, v)
    for v in reversed(free):
        trial = {u: out[u]-out[ORIGIN]*diff(u, v) for u in grid}
        if min(trial.values()) >= 0:
            return trial
    return None


def verify_zero(grid, h, r, witness):
    if (set(witness) != set(grid) or witness[ORIGIN] or
            any(not isinstance(x, int) or x < 0 for x in witness.values())):
        raise ValueError("bad integer witness")
    for v in grid:
        if (not min(v) or sum(v) <= r) and moment(h, *v) != moment(witness, *v):
            raise ValueError("changed marginal or mixed moment")


def restricted_zero(grid, h, r):
    """Search dense subgrids, leaving sparse outer cells unchanged.

    A successful subgrid change preserves the full data by additivity.
    A failure on a subgrid implies nothing about feasibility on the grid.
    """
    for side in range(r+1, max(map(max, grid))):
        inner = [u for u in grid if max(u) <= side]
        part = {u: h[u] for u in inner if u in h}
        alt, poly = solve(inner, part, r)
        check(inner, part, r, alt, poly)
        patch = integral_zero(inner, part, r, alt)
        if patch is not None:
            zero = {u: patch.get(u, h.get(u, 0)) for u in grid}
            verify_zero(grid, h, r, zero)
            return zero
    return None


def first_order(s, h, start=5):
    grid = domain(s, h)
    r = min(start, max(map(sum, grid)))
    results = {}

    def get(degree):
        if degree not in results:
            a, p = solve(grid, h, degree)
            check(grid, h, degree, a, p)
            results[degree] = (a, p)
        return results[degree]

    if not h.get(ORIGIN):
        raise ValueError("no true survivors")
    while get(r)[0][ORIGIN] <= 0:
        r += 1
    while r > 1 and get(r-1)[0][ORIGIN] > 0:
        r -= 1
    alt, poly = get(r)
    zero = None
    if r > 1:
        zero = integral_zero(grid, h, r-1, get(r-1)[0])
        if zero is None:
            zero = restricted_zero(grid, h, r-1)
        if zero is None:
            raise RuntimeError("rational witness found but integer rounding failed")
        verify_zero(grid, h, r-1, zero)
    return r, alt, poly, zero


def scalar_bound(h, roots=(1, 2, 3, 5, 6, 8, 9)):
    """Minorant from a leading 1 and disjoint adjacent pairs of roots."""
    if (not roots or roots[0] != 1 or len(roots)%2 != 1 or
            any(b <= a for a, b in zip(roots, roots[1:])) or
            any(b != a+1 for a, b in zip(roots[1::2], roots[2::2]))):
        raise ValueError("invalid root pattern")
    return Q(sum(n*prod(t-i-j for t in roots) for (i, j), n in h.items()), prod(roots))


def main():
    import sys
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("s", "order", "left", "right", "integer_previous", "optimum", "minorant"))
    start = 3
    for s, h in read_blocks().items():
        r, alt, poly, zero = first_order(s, h, start)
        print(f"s={s:2}  first={r}  minimum={alt[ORIGIN]}  observed={h[ORIGIN]}",
              file=sys.stderr)
        for u in domain(s, h):
            out.writerow((s, r, *u, zero[u] if zero is not None else "", alt[u], poly[u]))
        start = r


if __name__ == "__main__":
    main()
