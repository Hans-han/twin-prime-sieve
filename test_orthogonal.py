"""Finite algebra and constants for orthogonal.md."""
from fractions import Fraction as Q
from math import comb
import unittest
from projection import log_bounds


def entropy_lower(t):
    return t*log_bounds(1/t)[0]+(1-t)*log_bounds(1/(1-t))[0]


class OrthogonalChecks(unittest.TestCase):
    def test_coefficients(self):
        d, a, b = Q(".133"), Q(".19"), Q("1.43")
        self.assertLess(a, b*d)
        self.assertLess(d*(2-d), Q(".2485"))
        self.assertLess(Q(".2485")+Q(".02")**2, Q(".249"))
        self.assertGreater(entropy_lower(Q(".4")), Q(".65"))
        self.assertLess(d*(1+log_bounds(Q("1.2")/d)[1]), Q(".44"))
        self.assertGreater(1-b*log_bounds(2)[1], Q(".008"))
        self.assertGreater(b*entropy_lower(Q(".21")), Q(".70"))
        self.assertGreater(Q(".5")-Q(".4")/b, Q(".21"))
        self.assertLess(a*(1+log_bounds(Q("2.82")/(3*a))[1]), Q(".51"))

    def test_symmetric_operator(self):
        # Even moments of (1+y^2)^(-m-1) dy, divided by its mass.
        # The recurrence follows by integrating a total derivative.
        for m in (9, 15, 30):
            moments = [Q(1)]
            for i in range(2, m+1, 2):
                moments.extend([0, moments[-1]*(i-1)/(2*m+1-i)])
            def inner(i, j):
                return (i*(2*m+1-i)*moments[i+j]
                        -(i*(i-1)*moments[i+j-2] if i >= 2 else 0))
            for k in range(m//2+1):
                for l in range(m//2+1):
                    self.assertEqual(inner(k, l), inner(l, k))

    def test_circle_change(self):
        for m in (7, 12):
            for k in range(1+m//2):
                # cos(t/2)=3/5, sin(t/2)=4/5 gives an exact Gaussian
                # integer equality after multiplying by 25^m.
                z = complex(-7, 24)
                left = (25-z)**k*(25+z)**(m-k)
                right = 2**m*(3+4j)**m*(-4j)**k*3**(m-k)
                self.assertLessEqual(abs(left-right), 1.e-12*abs(right))
