"""Certify the fewest individual mixed binomial moments on the saved 2^38 block.

No optimizer is trusted.  Check the pointwise polynomial bounds, the integral
counterexamples and an exact finite hitting-set decision for each target.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from math import ceil, comb, floor
from pathlib import Path
from strips import block

GRID = tuple((i, j) for i, j in product(range(11), repeat=2) if i+j <= 15)
MIXED = frozenset(v for v in GRID if min(v) > 0)
ORIGIN = (0, 0)


def require(ok, what):
    if not ok:
        raise ValueError(what)


def read_vector(records, integer):
    entries = {}
    for i, j, amount in records:
        p = i, j
        require(type(i) is int and type(j) is int and p not in entries, "index")
        require(p in (MIXED if integer else GRID), "off grid")
        value = (int if integer else Q)(amount)
        require(type(amount) is str and value != 0, "encoding")
        entries[p] = value
    return entries


def point_bound(h, selected, records, side):
    """Expand from values on the lattice by two-dimensional binomial inversion."""
    values = read_vector(records, False)
    require(values.get(ORIGIN, 0) == 1, "normalization")
    require(all(side*v >= 0 for u, v in values.items() if u != ORIGIN), "wrong sign")
    for a, b in MIXED - selected:
        coeff = sum((-1)**(a+b-i-j)*comb(a, i)*comb(b, j)*v
                    for (i, j), v in values.items() if i <= a and j <= b)
        require(coeff == 0, "uses unobserved moment")
    value = sum(h.get(u, 0)*v for u, v in values.items())
    return ceil(value) if side < 0 else floor(value)


def table_change(h, records):
    """Change only the mixed orders listed in records."""
    weights = read_vector(records, True)
    delta = Counter()
    for (a, b), q in weights.items():
        for i in range(a+1):
            for j in range(b+1):
                delta[i, j] += q*(-1)**(i+j)*comb(a, i)*comb(b, j)
    require(all(h.get(u, 0)+v >= 0 for u, v in delta.items()), "negative count")
    return dict(delta), frozenset(weights)


def clause(h, records, width):
    """Every successful design must hit this set of orders."""
    require(len(records) == (1 if width is None else 2), "wrong witness count")
    entries = [table_change(h, row) for row in records]
    origins = [h[ORIGIN]+d.get(ORIGIN, 0) for d, _ in entries]
    if width is None:
        require(origins[0] == 0, "not a zero table")
    else:
        require(origins[1]-origins[0] > width, "width not exceeded")
    return frozenset().union(*(s for _, s in entries))


def can_hit(clauses, k):
    """Whether at most k coordinates can intersect every clause."""
    if k < 0 or any(not c for c in clauses):
        return False
    if not clauses:
        return True
    forced = {next(iter(c)) for c in clauses if len(c) == 1}
    if forced:
        return can_hit({c for c in clauses if c.isdisjoint(forced)}, k-len(forced))
    freq = Counter(x for c in clauses for x in c)
    # Any subfamily of disjoint clauses has to be paid for separately.
    taken = set()
    remaining = k
    for c in sorted(clauses, key=lambda t: (len(t), sum(freq[x] for x in t))):
        if c.isdisjoint(taken):
            taken.update(c)
            remaining -= 1
            if remaining < 0:
                return False
    x = max(freq, key=lambda u: (freq[u], -sum(u), u))
    if can_hit({c for c in clauses if x not in c}, k-1):
        return True
    return can_hit({c-{x} for c in clauses}, k)


def verify(h, data):
    require(set(h) <= set(GRID), "input grid")
    selected = frozenset(map(tuple, data['selected']))
    require(selected <= MIXED and len(selected) == len(data['selected']), "invalid design")
    width = data['width']
    low = point_bound(h, selected, data['lower'], -1)
    high = None
    if width is None:
        require(low > 0, "zero not excluded")
    else:
        high = point_bound(h, selected, data['upper'], 1)
        require(low <= h[ORIGIN] <= high and high-low <= width, "target missed")
    clauses = {clause(h, rows, width) for rows in data['witnesses']}
    require(all(c & selected for c in clauses), "design misses a clause")
    require(not can_hit(clauses, len(selected)-1), "insufficient lower certificate")
    return len(selected), low, high, len(clauses)


def load():
    return json.loads(Path(__file__).with_name('budget.json').read_text())


if __name__ == '__main__':
    for item in load():
        print("width", item['width'], "minimum, lower, upper, clauses", verify(block(), item))
