"""Regression tests independent of the two C++ counters and LP pivots."""
import csv
import io
import unittest
from collections import defaultdict
from fractions import Fraction as Q
from math import ceil, factorial, floor, isqrt, prod
from pathlib import Path
import envelope as e
import overlap as o
import poisson_edge as p
from test_overlap import summarized

ROOT = Path(__file__).parent


def integers(name):
    with (ROOT/name).open() as f:
        data = list(csv.reader(f))
    return [tuple(map(int, row)) for row in data[1:]]


def curves(name):
    c = defaultdict(dict)
    for s, prime, *v in integers(name):
        if prime in c[s]:
            raise ValueError("repeated prime")
        c[s][prime] = tuple(v)
    return c


class Growth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h = o.read_blocks(ROOT/"expansion_counts.csv")
        cls.sweep = curves("expansion_sweep.csv")
        cls.ledger = integers("wheel.csv")

    def test_independent_counts(self):
        # Decimal reference values from OEIS A007508, 10^2 through 10^12.
        reference = (8, 35, 205, 1224, 8169, 58980, 440312, 3424506,
                     27412679, 224376048, 1870585220)
        rows = {x: (k, a, b, t, all_t) for x, k, a, b, t, all_t in self.ledger}
        self.assertEqual(len(rows), len(self.ledger))
        for x, (k, a, b, t, all_t) in rows.items():
            self.assertEqual(k, (x-1)//6)
            self.assertEqual(t+1, all_t)
        for i, n in enumerate(reference, 2):
            self.assertEqual(rows[10**i][-1], n)
        self.assertEqual(rows[6*2**38+1][-1], 2971746681)
        self.assertEqual(set(self.h), set(range(8, 39)))
        self.assertEqual(set(self.h), set(self.sweep))
        for s, h in self.h.items():
            last = rows[6*2**s+1]
            prev = rows[6*2**(s-1)+1]
            l, r, t = [a-b for a,b in zip(last[1:4], prev[1:4])]
            self.assertEqual(l, sum(n for (a,b), n in h.items() if not a))
            self.assertEqual(r, sum(n for (a,b), n in h.items() if not b))
            self.assertEqual(t, h[0,0])
            self.assertEqual(self.sweep[s][0], (2**(s-1), l, r, l+r-2**(s-1), t))

    def test_historical_and_thresholds(self):
        for s, h in o.read_blocks().items():
            self.assertEqual(self.h[s], h)
        for old in ("cutoff.csv", "holdout.csv", "thresholds.csv"):
            for s, curve in curves(old).items():
                for k, vals in curve.items():
                    self.assertEqual(self.sweep[s][k][:len(vals)], vals)
        for s, curve in self.sweep.items():
            x = 6*2**s+1
            self.assertGreater(max(curve)**7, x*x)
            self.assertEqual(list(curve), [0]+[n for n in range(5, max(curve)+1)
                             if all(n%j for j in range(2, isqrt(n)+1))])
            before = None
            for count, a, b, score, twins in curve.values():
                self.assertEqual(a+b-count, score)
                self.assertEqual(twins, self.h[s][0, 0])
                self.assertTrue(twins <= min(a,b) <= max(a,b) <= count)
                self.assertLessEqual(score, twins)
                if before:
                    self.assertTrue(all(u<=v for u,v in zip((count,a,b),before)))
                    self.assertGreaterEqual(score, before[3])
                before = (count,a,b,score)
            self.assertGreater(score, 0)
            if s >= 34:
                low = max(p for p in curve if p**40 <= x**11)
                high = max(p for p in curve if p**500 <= x**141)
                self.assertLess(curve[low][3], 0)
                self.assertGreater(curve[high][3], 0)

    def test_growth_witnesses(self):
        groups = defaultdict(list)
        with (ROOT/"growth.csv").open() as f:
            for row in csv.DictReader(f):
                groups[int(row["s"])].append(row)
        self.assertEqual(set(groups), {s for s in self.h if s >= 34})
        for s, part in groups.items():
            r = int(part[0]["order"])
            h = self.h[s]
            grid = o.domain(s,h)
            alt, poly, zero = {}, {}, {}
            for row in part:
                self.assertEqual(r, int(row["order"]))
                u = int(row["left"]), int(row["right"])
                self.assertNotIn(u, zero)
                zero[u] = int(row["integer_previous"])
                alt[u] = Q(row["optimum"])
                poly[u] = Q(row["minorant"])
            if s == 38:
                self.assertEqual(o.restricted_zero(grid, h, r-1), zero)
            o.verify_zero(grid, h, r-1, zero)
            o.check(grid, h, r, alt, poly)
            self.assertGreater(alt[0,0], 0)
            self.assertEqual(summarized(zero, r-1), summarized(h, r-1))
            self.assertEqual(summarized(alt, r), summarized(h, r))

    def test_scalar_endpoints(self):
        buf = io.StringIO()
        e.table(ROOT/"expansion_counts.csv", buf)
        self.assertEqual(buf.getvalue(), (ROOT/"envelope.csv").read_text())
        for row in csv.DictReader(io.StringIO(buf.getvalue())):
            s, r = int(row["s"]), int(row["order"])
            h = e.total_hist(s, self.h[s])
            for lower, key in ((True,"lower"), (False,"upper")):
                roots = tuple(map(int, row[key+"_roots"].split()))
                if not roots:
                    self.assertTrue(lower and int(row[key]) == 0)
                    continue
                # Reconstruct a primal distribution from the interpolation
                # weights at 0 and the roots. Check every raw power moment.
                nodes = (0,) + roots
                weights = {}
                for u in nodes:
                    rest = [v for v in nodes if u!=v]
                    weights[u] = Q(sum(n*prod(v-d for v in rest)
                                       for d, n in enumerate(h)), prod(v-u for v in rest))
                self.assertGreaterEqual(min(weights.values()), 0)
                for j in range(r+1):
                    self.assertEqual(sum(n*d**j for d,n in enumerate(h)),
                                     sum(n*d**j for d,n in weights.items()))
                self.assertEqual(int(row[key]), (ceil if lower else floor)(weights[0]))
            if r == 7 and s >= 34:
                self.assertLess(Q(row["old7_signed"]), 0)

    def test_poisson_edges_and_shift(self):
        for roots, left in p.BRACKETS:
            lo, hi, weight = p.certify(roots, left)
            self.assertEqual(hi-lo, Q(1,10**11))
            self.assertGreater(weight, 0)
        for lam in (Q(7,3), Q(5)):
            for i in range(6):
                for j in range(6):
                    vals = [d*e.charlier(d, i, lam)*e.charlier(d, j, lam)
                            for d in range(i+j+2)]
                    coef = p.poisson_coefficients(vals)
                    self.assertEqual(sum(c*lam**k for k,c in enumerate(coef)),
                                     lam**(i+1)/factorial(i) if i==j else 0)
                vals = [(1-d)*e.charlier(d, i, lam, shift=2)**2 for d in range(2*i+2)]
                coef = p.poisson_coefficients(vals)
                self.assertEqual(sum(c*lam**k for k,c in enumerate(coef)),
                                 (i+1-lam)*e.charlier(0, i, lam, shift=2))


if __name__ == "__main__":
    unittest.main()
