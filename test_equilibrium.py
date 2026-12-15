import unittest
from fractions import Fraction as F
from math import comb, prod
import equilibrium as eq


class EquilibriumTests(unittest.TestCase):
    def test_constants(self):
        brackets = {"m": ("1.6828687446865", "1.6828687446867"),
                    "a": (".88776", ".88778"), "b": ("3.68353", "3.68354")}
        for name, (left, right) in eq.constants().items():
            if name in brackets:
                lower, upper = map(F, brackets[name])
                self.assertTrue(lower < left <= right < upper, name)

    def test_both_directions_and_all_remainders(self):
        h = [127]+[0 if j % 3 == 0 else 10**40 for j in range(1, 30)]
        for target in [*range(250), 10**18+17]:
            starts = (3, 7, 12)
            order = 2*len(starts)-(2 if target > h[0] else 1)
            g = eq.transfer(h, starts, target)
            self.assertEqual(g[0], target)
            self.assertGreaterEqual(min(g), 0)
            self.assertEqual(len(g), len(h))
            for r in range(order+1):
                self.assertEqual(sum((b-a)*comb(j, r)
                                     for j, (a, b) in enumerate(zip(h, g))), 0)
        self.assertEqual(h[0], 127)

    def test_bad_inputs(self):
        with self.assertRaises(ValueError):
            eq.transfer([0]*40, [4, 8], 10**30)
        with self.assertRaises(ValueError):
            eq.transfer([1]*40, [4, 6], 0)

    def test_paired_root_polynomials(self):
        roots = (1, 2, 4, 5, 10, 11, 16, 17)
        for j in range(50):
            p = prod(F(r-j, r) for r in roots)
            self.assertTrue((1-j)*p <= int(j == 0) <= p)
