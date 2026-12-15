"""Checks for the high-frequency separation and nodal margins."""
from fractions import Fraction as Q
import unittest
from projection import log_bounds


def phi(x):
    return x*(1-log_bounds(x)[1]) if x>=1 else x*(1+log_bounds(1/x)[0])


def entropy(x):
    return sum(u*log_bounds(1/u)[1] for u in (x, 1-x) if u)


class DualStripChecks(unittest.TestCase):
    def test_nodes(self):
        u = Q(".7")
        c = ((Q("1.5")*log_bounds(Q("1.5"))[1]+Q(".1")*log_bounds(10)[1])/2
             -u*log_bounds(Q("1.4"))[0])
        for j in range(100):
            a, b = Q(j,100), Q(j+1,100)
            hi = c+u*entropy(b if j<50 else a)
            lo = min(phi(Q(".1")+Q("1.4")*y) for y in (a,b))
            self.assertGreater(lo-hi, Q(".05"))
        self.assertGreater(min(phi(Q(".54")),phi(Q("1.94"))),Q(".65"))
        self.assertLess(-Q(".65")+4*(1-log_bounds(4)[0])
                        +u*(1+log_bounds(4/u)[1]), -Q(".25"))

    def test_quadratic_constants(self):
        # c=(sqrt(5)-1)/4 and d=-(sqrt(5)+1)/4.
        low, high = Q("2.236"), Q("2.237")
        self.assertLess(low**2,5)
        self.assertGreater(high**2,5)
        a, b = (low-1)/4, (high-1)/4
        self.assertLess((1-2*a)/(4*((low+1)/4)**2-b), Q(".17"))
        self.assertGreater(1-b,Q(".69"))
        self.assertLess(1-a,Q(".70"))
