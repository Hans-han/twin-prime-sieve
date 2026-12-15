"""Finite certificates for the chosen interpolation nodes."""
from fractions import Fraction
from math import factorial, prod
import unittest

from window_check import check, nodes


class TestWindowCheck(unittest.TestCase):
    def test_independent_weights(self):
        ts = (3, 4, 6, 9)
        bound, index = check(7, ts, 100)
        ratios = {
            j: abs(prod(Fraction(k, k-j) for k in ts if k != j))
               * Fraction(factorial(j), 7**j) for j in ts
        }
        self.assertEqual(ratios[index], max(ratios.values()))
        self.assertLess(bound-1, ratios[index]*100)
        self.assertGreaterEqual(bound, ratios[index]*100)

    def test_six_windows(self):
        for root in (10, 15, 20):
            theta = root*root
            for c in (4, 6):
                ts = nodes(theta, c)
                self.assertLessEqual(abs(len(ts) - 2*(theta-c*root)), 1)
                self.assertGreaterEqual(min(ts), c*c//4)
                self.assertLessEqual(max(ts), 4*theta)
                k, _ = check(theta, ts)
                self.assertLess(k, 10**12 if c == 4 else 10**7)

    def test_inputs(self):
        with self.assertRaises(ValueError):
            nodes(4, 2)
        for ts in ((), (0, 3), (2, 2), (1.0, 3)):
            with self.assertRaises(ValueError):
                check(3, ts)


if __name__ == "__main__":
    unittest.main()
