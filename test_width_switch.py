"""Rational numerical inequalities for width_switch.md, excluding analytic sieve inputs."""
from fractions import Fraction as Q
import unittest

from projection import log_bounds


def log(x):
    if x >= 1:
        return log_bounds(x)
    lo, hi = log_bounds(1/x)
    return -hi, -lo


A, B, C = Q("0.0001"), Q("1.36"), Q("3.14")


def potential_floor(l, r):
    # X(x) = x log|x|. Intervals here contain no interior zero.
    def bounds(a, b):
        if a == b == 0:
            return Q(0), Q(0)
        if a*b <= 0:
            raise ValueError("Need nonzero interval")
        u, v = log(min(abs(a), abs(b)))[0], log(max(abs(a), abs(b)))[1]
        corners = [x*y for x in (a, b) for y in (u, v)]
        return min(corners), max(corners)
    return (l - bounds(l, r)[1]/3
            - Q(4, 15)*(bounds(B, B)[1] - bounds(B-r, B-l)[0])
            - Q(2, 5)*(bounds(C, C)[1] - bounds(C-r, C-l)[0]))


class TestWidthSwitch(unittest.TestCase):
    def test_switch(self):
        q = Q(".499")
        main = log(Q(3))[0] - log(3/(3*q-1))[1]/2
        self.assertGreater(main, Q(".199"))
        self.assertLess(Q(".0002") / Q(".4998")**2, Q(".00081"))
        lower = q/4
        h = (Q(1, 3)-lower)/128
        integral = Q(0)
        for j in range(128):
            a = lower + j*h
            integral += h * log(2-3*a)[1]/(a*(1-a))
        self.assertLess(integral, Q(".37"))
        self.assertLess(Q(1, 3)/(Q(1, 3)-Q(".0002")), Q("1.001"))
        self.assertGreater(Q(".199") - Q(".00081") - Q("1.001")*Q(".37")/2, Q(".012"))

    def test_potential(self):
        self.assertGreater(Q(2, 3)*(B-A)+Q(2, 5)*(C-B), Q("1.618"))
        d = Q(".05")
        self.assertGreater((1-log(d)[1])/3-Q(2, 3)*log(2*C)[1], Q(".10"))
        self.assertLess(Q(2, 3)*A*(1+log(C/A)[1]), Q(".0008"))
        def product(v):
            return v**5*(B-v)**4*(C-v)**6
        self.assertLess(product(d), 1)
        for v in [d, B, C]:
            self.assertGreater(potential_floor(v, v), Q(".003"))
        for l, r in [(Q("1.0483"), Q("1.0484")), (Q("2.8100"), Q("2.8101"))]:
            self.assertGreater(product(l), 1)
            self.assertLess(product(r), 1)
            self.assertGreater(potential_floor(l, r), Q(".003"))


if __name__ == "__main__":
    unittest.main()
