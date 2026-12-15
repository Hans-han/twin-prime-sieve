"""Replay the finite cover, independently check all witness transforms."""
import unittest
from fractions import Fraction as Q
from itertools import combinations
from math import comb

import budget as b


class BudgetTests(unittest.TestCase):
    def test_five_goals(self):
        h = b.block()
        self.assertEqual(len(b.MIXED), 85)
        goals = b.load()
        self.assertEqual([g["width"] for g in goals],
                         [None, 52046007, 17633015, 43635, 0])
        self.assertEqual([b.verify(h, obj)[:3] for obj in goals], [
            (18, 86264921, None), (42, 1385405763, 1427903932),
            (44, 1400931095, 1416979231), (63, 1406473994, 1406516999),
            (79, 1406495030, 1406495030)])

    def test_width_target(self):
        from projection import log_bounds
        n = 2**38
        a, z = log_bounds(6*n+1)
        lower = n/(2*z*z*log_bounds(z)[1])
        upper = n/(2*a*a*log_bounds(a)[0])
        self.assertLess(Q(52046007), lower)
        self.assertLess(upper, Q(52046008))

    def test_differences(self):
        h = b.block()
        for goal in b.load():
            for witnesses in goal["witnesses"]:
                for row in witnesses:
                    delta, support = b.table_change(h, row)
                    self.assertTrue(set(delta) <= set(b.GRID))
                    actual = {}
                    for i, j in b.GRID:
                        value = sum(v * comb(a, i)*comb(c, j)
                                    for (a, c), v in delta.items() if a>=i and c>=j)
                        if value:
                            actual[i, j] = (-1)**(i+j)*value
                    self.assertEqual(actual, b.read_vector(row, True))
                    self.assertEqual(set(actual), support)

    def test_cover_vs_enumeration(self):
        sets = [frozenset(s) for k in range(1, 4)
                for s in combinations(sorted(b.MIXED)[:3], k)]
        for size in range(len(sets)+1):
            for clauses in combinations(sets, size):
                for k in range(4):
                    self.assertEqual(
                        b.can_hit(set(clauses), k),
                        any(all(set(t) & s for s in clauses)
                            for t in combinations(sorted(b.MIXED)[:3], k)))

    def test_tamper(self):
        h = b.block()
        data = b.load()[0]
        data['selected'].pop()
        with self.assertRaises(ValueError):
            b.verify(h, data)
        with self.assertRaises(ValueError):
            b.table_change(h, [[1, 1, str(-h[0, 0]-1)]])
        with self.assertRaises(ValueError):
            b.table_change(h, [[10, 6, '1']])
        with self.assertRaises(ValueError):
            b.point_bound(h, set(), [[0, 0, '1']], -1)

    def test_row_interpolation(self):
        # An irregular set of omitted mixed orders.  Reproduce (0,0)
        # independently of whether they are arranged in a Cartesian product.
        x = (3, 6, 8)
        y = [(1, 4, 7), (2, 5, 6), (1, 2, 9)]

        def weight(a, nodes):
            value = Q(1)
            for n in nodes:
                if n != a:
                    value *= Q(n, n-a)
            return value

        for i in range(3):
            for j in range(3):
                v = sum(weight(a, x)*weight(c, row)*comb(a, i)*comb(c, j)
                        for a, row in zip(x, y) for c in row)
                self.assertEqual(v, int(i == j == 0))
