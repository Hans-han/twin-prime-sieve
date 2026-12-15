"""Exact checks of the constants and polynomial identities in poisson_strips.md."""
from fractions import Fraction as Q
from math import comb, factorial
import unittest

from projection import log_bounds


class PoissonStripsTests(unittest.TestCase):
    def test_slack(self):
        self.assertGreater(Q(".54")*(1+log_bounds(Q(100, 54))[0]), Q(".872"))
        self.assertGreater(Q("1.54")*(1-log_bounds(Q("1.54"))[1]), Q(".872"))
        self.assertLess((1+log_bounds(Q("2.08"))[1])/2, Q(".867"))
        self.assertLess(-Q(".872")+4*(1-log_bounds(4)[0])
                        +(1+log_bounds(8)[1])/2, Q("-.8"))
        self.assertGreater(4*(1-log_bounds(4)[1]), -2)
        self.assertGreater(8*(1-log_bounds(8)[1]), Q("-8.64"))

    def test_falling_factorial(self):
        # One basis element at a time. Q(z)=(theta z)^k.
        t = Q(13, 5)
        for k in range(12):
            for j in range(24):
                b = t**j*comb(j, k)*factorial(k)/factorial(j)
                self.assertEqual(b, 0 if j < k else t**j/factorial(j-k))

    def test_oscillator(self):
        # Integer Hermite polynomials via the three-term recurrence.
        prev, row = [0], [1]
        for k in range(25):
            for j, c in enumerate(row):
                d2 = (row+[0, 0])[j+2]*(j+2)*(j+1)
                self.assertEqual(-d2+(2*j+1)*c, (2*k+1)*c)
            new = [2*c for c in [0]+row]
            for j, c in enumerate(prev):
                new[j] -= 2*k*c
            prev, row = row, new

    def test_even_odd_split(self):
        # Half-angle binomial expansion, with or without a remaining cosine.
        for r in range(31):
            for k in range(r+1):
                h = 2*k-r
                for j in range(abs(h)+1):
                    power = abs(h)-j
                    self.assertEqual((j+power % 2) % 2, r % 2)
                    self.assertLessEqual(j+2*(power//2), r)
                    self.assertEqual((power % 2 == 0), (j % 2 == r % 2))
