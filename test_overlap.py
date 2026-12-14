"""Recheck the published witnesses independently of the optimization."""
import csv
import unittest
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path

import overlap as o
from twin_cert import B, D, F, f, value


def rows(name):
    with Path(__file__).with_name(name).open(newline="") as src:
        return list(csv.DictReader(src))


def direct(n):
    return sum(n % p == 0 and all(p % d for d in range(2, isqrt(p)+1))
               for p in range(5, isqrt(n)+1))


def summarized(h, order):
    # Use ordinary powers here, independent of the optimizer's coordinates.
    left, right = Counter(), Counter()
    for (i, j), n in h.items():
        left[i] += n
        right[j] += n
    mixed = [sum(n*i**a*j**b for (i, j), n in h.items())
             for a in range(1, order) for b in range(1, order+1-a)]
    return left, right, mixed


class Overlap(unittest.TestCase):
    def test_trial_division(self):
        blocks = o.read_blocks()
        for s in (8, 10, 12, 14):
            direct_table = Counter((direct(6*k-1), direct(6*k+1))
                                   for k in range(2**(s-1)+1, 2**s+1))
            self.assertEqual(blocks[s], direct_table)

    def test_certificates(self):
        blocks = o.read_blocks()
        self.assertEqual(sorted(blocks), list(range(8, 29, 2))+[29, 30, 31, 32, 33])
        groups = defaultdict(list)
        for row in rows("certificates.csv"):
            groups[int(row["s"])].append(row)
        self.assertEqual(set(groups), set(blocks))
        for s, h in blocks.items():
            part = groups[s]
            r = int(part[0]["order"])
            witness, optimum, polynomial = {}, {}, {}
            for row in part:
                self.assertEqual(int(row["order"]), r)
                u = int(row["left"]), int(row["right"])
                self.assertNotIn(u, witness)
                witness[u] = int(row["integer_previous"])
                optimum[u] = Q(row["optimum"])
                polynomial[u] = Q(row["minorant"])
            self.assertEqual(set(witness), set(o.domain(s, h)))
            self.assertEqual(witness[0, 0], 0)
            self.assertGreaterEqual(min(witness.values()), 0)
            self.assertGreaterEqual(min(optimum.values()), 0)
            self.assertGreater(optimum[0, 0], 0)
            self.assertEqual(summarized(witness, r-1), summarized(h, r-1))
            self.assertEqual(summarized(optimum, r), summarized(h, r))
            # Reconstruct the minorant on the entire grid from low-order
            # coefficients by triangular interpolation, with no LP call.
            basis = {}
            for i, j in sorted(polynomial, key=sum):
                c = polynomial[i, j] - sum(v*comb(i, a)*comb(j, b)
                                            for (a, b), v in basis.items())
                if c:
                    self.assertTrue(i*j == 0 or i+j <= r)
                    basis[i, j] = c
                self.assertLessEqual(polynomial[i, j], int(i+j == 0))
            bound = sum(c*o.moment(h, i, j) for (i, j), c in basis.items())
            self.assertEqual(bound, optimum[0, 0])
            if s >= 28:
                self.assertEqual(r, 7)
                self.assertGreater(o.scalar_bound(h), 0)
            if s == 32:
                self.assertEqual(bound, Q(57058074671, 4320))
            if s == 33:
                self.assertEqual(bound, Q(1042369092179, 52164))

    def test_solver(self):
        blocks = o.read_blocks()
        for s, r in ((8, 3), (16, 5), (28, 7)):
            result = o.first_order(s, blocks[s], r)
            self.assertEqual(result[0], r)
        self.assertEqual(o.scalar_bound(blocks[32]), Q(524806555, 54))
        self.assertEqual(blocks[32][0, 0], 30383336)

    def test_cutoffs(self):
        blocks = o.read_blocks()
        tables = {}
        for name in ("thresholds.csv", "cutoff.csv", "holdout.csv"):
            data = defaultdict(dict)
            for row in rows(name):
                s, p, n, a, b, score = map(int, list(row.values())[:6])
                self.assertNotIn(p, data[s])
                self.assertEqual(a+b-n, score)
                self.assertLessEqual(score, blocks[s][0, 0])
                self.assertGreaterEqual(min(a, b), blocks[s][0, 0])
                if "twins" in row:
                    self.assertEqual(int(row["twins"]), blocks[s][0, 0])
                data[s][p] = (n, a, b, score)
            for s, curve in data.items():
                primes = [p for p in range(5, max(curve)+1)
                          if all(p%d for d in range(2, isqrt(p)+1))]
                self.assertEqual(list(curve), [0]+primes)
                self.assertEqual(curve[0][0], 2**(s-1))
                self.assertEqual(curve[0][1], sum(n for (i, j), n in blocks[s].items() if not i))
                self.assertEqual(curve[0][2], sum(n for (i, j), n in blocks[s].items() if not j))
                scores = [v[3] for v in curve.values()]
                self.assertEqual(scores, sorted(scores))
                self.assertGreater(scores[-1], 0)
                if name == "thresholds.csv":
                    self.assertLessEqual(scores[-2], 0)
            tables[name] = data
        self.assertEqual(set(tables["thresholds.csv"]), set(blocks))
        self.assertEqual(set(tables["cutoff.csv"]), set(range(28, 33)))
        self.assertEqual(set(tables["holdout.csv"]), {33})
        tables["cutoff.csv"].update(tables["holdout.csv"])
        fixed, next_cut = [], []
        for s, curve in tables["cutoff.csv"].items():
            x = 6*2**s+1
            self.assertGreater(max(curve)**7, x**2)
            for p, vals in tables["thresholds.csv"][s].items():
                self.assertEqual(curve[p], vals)
            last = max(p for p in curve if p**40 <= x**11)
            fixed.append(curve[last][-1])
            p2 = max(p for p in curve if p**500 <= x**141)
            next_cut.append(curve[p2][-1])
        self.assertEqual(fixed, [17116, 26573, 26671, -52450, -214809, -466258])
        self.assertEqual(next_cut, [247767, 498772, 767548, 1574042, 2760140, 5069372])

    def test_constants(self):
        a = Q(11, 40)
        low = 2/D * (value(f, D/a)[0] - value(F, 1/a)[1] + 1)
        self.assertGreater(low, Q("0.01598477"))
        self.assertGreater(value(B, 1/Q("0.28043"))[0], 2)
        self.assertLess(value(B, 1/Q("0.28044"))[1], 2)


if __name__ == "__main__":
    unittest.main()
