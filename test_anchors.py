"""Exact checks for the comparison density and signed repairs in anchors.md."""
from fractions import Fraction as Q
from itertools import product
from math import prod
import unittest

from projection import log_bounds


def log_bounds_signed(q):
    if q >= 1:
        return log_bounds(q)
    lo, hi = log_bounds(1/q)
    return -hi, -lo


def x_bounds(lo, hi):
    if lo == hi == 0:
        return Q(0), Q(0)
    if lo*hi <= 0:
        raise ValueError("interval must avoid zero")
    logs = (log_bounds_signed(min(abs(lo), abs(hi)))[0],
            log_bounds_signed(max(abs(lo), abs(hi)))[1])
    values = [v*l for v in (lo, hi) for l in logs]
    return min(values), max(values)


def potential(lo, hi):
    a, b = x_bounds(lo, hi)
    low = lo-b/2
    high = hi-a/2
    for q, c in ((Q(3), Q(".27")), (Q("3.8"), Q(".23"))):
        x, y = x_bounds(q, q)
        u, v = x_bounds(q-hi, q-lo)
        low -= c*(y-u)
        high -= c*(x-v)
    return low, high


class AnchorChecks(unittest.TestCase):
    def test_range(self):
        self.assertEqual(3*Q(".27")+Q("3.8")*Q(".23"), Q("1.684"))
        def check(lo, hi):
            a, b = potential(lo, hi)
            self.assertGreater(a, Q("-.79"))
            self.assertLess(b, Q(".16"))
        for v in map(Q, ("0", "3", "3.8")):
            check(v, v)
        def derivative_product(x):
            return x**50 * abs(3-x)**27 * abs(Q("3.8")-x)**23
        for start in (3322, 28498, 31757, 37143):
            lo, hi = Q(start, 10000), Q(start+1, 10000)
            self.assertLess((derivative_product(lo)-1)*(derivative_product(hi)-1), 0)
            check(lo, hi)

    def test_adaptive_sign(self):
        # Check every pair of choices of the designated donor in each block.
        for target in range(12):
            blocks = [(j, j+1) for j in range(1, 11, 2)
                      if target not in (j, j+1)]
            def coefficients(nodes):
                return [prod(Q(target-b, k-b) for b in nodes if b != k)
                        for k in nodes]
            signs = [v > 0 for v in coefficients([b[0] for b in blocks])]
            for nodes in product(*blocks):
                values = coefficients(nodes)
                self.assertEqual([v > 0 for v in values], signs)
                for degree in range(len(nodes)):
                    self.assertEqual(sum(v*k**degree for v, k in zip(values, nodes)),
                                     target**degree)
