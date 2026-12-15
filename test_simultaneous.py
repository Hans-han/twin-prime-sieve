"""Finite checks for the two-strip argument. Python standard library only."""
from fractions import Fraction as Q
from math import comb, cos, pi, sqrt
import unittest

from projection import log_bounds


def kraw(n, k, j):
    return sum((-1)**b*comb(j, b)*comb(n-j, k-b) for b in range(k+1))


class SimultaneousChecks(unittest.TestCase):
    def test_exponents(self):
        t = Q(".038")
        entropy = t*log_bounds(1/t)[1]+(1-t)*log_bounds(1/(1-t))[1]
        a = log_bounds(2)[0]
        self.assertLess(entropy-a, Q("-.5"))
        self.assertLess(entropy-t*a-(1-t)*log_bounds(Q(4, 3))[0]/2, Q("-.003"))
        self.assertGreater(1-Q("1.2")*log_bounds(2)[1], Q(".16"))
        r = Q(".045")
        self.assertLess(r*(1+log_bounds(Q("3.22")/(24*r))[1]), Q(".10"))
        self.assertLess(r, Q("1.2")*t)
        for e in (Q(".82"), Q(".83")):
            self.assertGreater(e-e**2-Q(1, 8), Q(".016"))

    def test_dual_vectors(self):
        # K_j(k)/2^m and K_k(j) are biorthogonal, including endpoint terms.
        for m in (5, 11, 23):
            rows = [[kraw(m, k, j) for j in range(m+1)] for k in range(m+1)]
            for k in range(m+1):
                for i in range(m+1):
                    self.assertEqual(comb(m, i)*rows[k][i], comb(m, k)*rows[i][k])
                    self.assertEqual(sum(rows[k][j]*rows[j][i] for j in range(m+1)),
                                     (1 << m)*int(k == i))

    def test_folded_multiplier(self):
        # Direct numerical transform as a diagnostic. The proof uses aliasing.
        for n in (36, 90, 180):
            phi = [1-cos(2*pi*min(j, n//3-j)/n) for j in range(n//3)]*3
            kernel = [sum(v*cos(2*pi*k*j/n) for j, v in enumerate(phi))/n
                      for k in range(n)]
            self.assertAlmostEqual(sum(abs(v) for v in kernel), .5)
            self.assertAlmostEqual(sum(kernel), 0)
            self.assertLess(abs(1-kernel[0] - 3*sqrt(3)/(2*pi)), .01)
            for k, v in enumerate(kernel):
                if k % 3:
                    self.assertAlmostEqual(v, 0)
                else:
                    self.assertGreater(v*(-1)**(k//3), 0)

    def test_consecutive_rounding_basis(self):
        for r in range(1, 8):
            nodes = list(range(12, 13+r))
            for u in (0, 2, 26):
                v = {u: 1}
                for j in nodes:
                    x = Q(-1)
                    for k in nodes:
                        if j != k:
                            x *= Q(u-k, j-k)
                    self.assertEqual(x.denominator, 1)
                    v[j] = x
                for k in range(r+1):
                    self.assertEqual(sum(x*comb(j, k) for j, x in v.items()), 0)
