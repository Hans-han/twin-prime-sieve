"""Exact finite tests for the two-way interpolation construction."""

from fractions import Fraction
from itertools import combinations
from math import comb, prod
import unittest

from lift import (apply_move, bulk_move, residual_move, tensor_transfer,
                  transfer, verify_move, verify_tensor)


class TestLift(unittest.TestCase):
    def test_binomial_lift_by_fractions(self):
        # Independent rational calculation, including both anchor corrections.
        for nodes in [(1,), (2, 3), (2, 4, 7), (3, 5, 6, 9, 11)]:
            for anchor in (1, 2, 4):
                scale = 2**max(nodes)*prod(v-u for u, v in combinations(nodes, 2))
                move = bulk_move(nodes, anchor)
                self.assertTrue(verify_move(move, len(nodes)-1, min(nodes[0], anchor),
                                            scale, max(nodes)+anchor))
                frac = {(0, 0): Fraction(1)}
                for t in nodes:
                    value = prod(Fraction(u, u-t) for u in nodes if t != u)
                    for i in range(t+1):
                        frac[i, t-i] = -value*comb(t, i)/2**t
                for i in range(max(nodes)+anchor+1):
                    for j in range(max(nodes)+anchor+1):
                        v = frac.get((i, j), 0)
                        if j == anchor:
                            v -= sum(n for (a, _), n in frac.items() if a == i)
                        if i == anchor:
                            v -= sum(n for (_, b), n in frac.items() if b == j)
                        self.assertEqual(Fraction(move.get((i, j), 0), scale), v)

    def test_integral_remainder(self):
        for r in range(9):
            for a in range(1, 7):
                m = residual_move(r, a)
                self.assertTrue(verify_move(m, r, a, 1, r+2*a))
                self.assertIn((r+a, a), m)
                self.assertTrue(all(j in (0, a) for i, j in m))
                self.assertTrue(all(i == 0 or i >= a for i, j in m))

    def test_synthetic_donors_both_directions(self):
        nodes, b, a = (3, 5, 6, 9, 11), 4, 3
        scale = bulk_move(nodes, b)[0, 0]
        origin = 2*scale+17
        table = {(i, t-i): 10**16 for t in range(1, 16) for i in range(t+1)}
        table[0, 0] = origin
        for target in [0, 5*scale+30, origin+1, origin-1, origin, origin+scale]:
            diff = target-origin
            delta = transfer(nodes, b, a, diff)
            self.assertTrue(verify_move(delta, 4, a, diff, cap=15))
            other = apply_move(table, delta)
            self.assertEqual(table[0, 0], origin)
            self.assertEqual(other.get((0, 0), 0), target)
            self.assertTrue(all(type(x) is int and x >= 0 for x in other.values()))
            for key in set(table) | set(other):
                if 0 < sum(key) < a:
                    self.assertEqual(table.get(key), other.get(key))
            for axis in (0, 1):
                for index in range(16):
                    def margin(h):
                        return sum(v for key, v in h.items() if key[axis] == index)
                    self.assertEqual(margin(table), margin(other))
            # Raw powers are independent of the binomial test in verify_move.
            for p in range(5):
                for q in range(5-p):
                    def moment(h):
                        return sum(i**p*j**q*v for (i, j), v in h.items())
                    self.assertEqual(moment(table), moment(other))
            self.assertEqual(apply_move(other, transfer(nodes, b, a, -diff)), table)

    def test_many_node_sets(self):
        for nodes in combinations(range(2, 10), 4):
            scale = bulk_move(nodes, 3)[0, 0]
            for delta in [scale+1, 1-scale, -2*scale-9]:
                move = transfer(nodes, 3, 2, delta)
                self.assertTrue(verify_move(move, 3, 2, delta, max(nodes)+3))

    def test_tensor_strips_in_both_directions(self):
        nodes, r, cutoff = (3, 5, 6, 9, 11), 4, 3
        unit = prod(y-x for x, y in combinations(nodes, 2))**2
        table = {(i, j): 10**20 for i in range(12) for j in range(12)}
        table[0, 0] = origin = 2*unit+17
        for target in (0, 5*unit+30, origin+1, origin-1, origin, origin+unit):
            diff = target-origin
            move = tensor_transfer(nodes, cutoff, diff)
            self.assertTrue(verify_tensor(move, r, cutoff, diff, cap=22))
            other = apply_move(table, move)
            self.assertEqual(other.get((0, 0), 0), target)
            self.assertTrue(all(type(v) is int and v >= 0 for v in other.values()))
            for i, j in set(table) | set(other):
                if 0 < i < cutoff or 0 < j < cutoff:
                    self.assertEqual(table.get((i, j)), other.get((i, j)))
            # Full finite support spans all one-sided tests. Check both
            # strips independently of verify_tensor using raw powers.
            for p in range(12):
                for q in range(12):
                    if min(p, q) <= r:
                        def moment(h):
                            return sum(i**p * j**q * v for (i, j), v in h.items())
                        self.assertEqual(moment(table), moment(other))
            self.assertEqual(apply_move(other, tensor_transfer(nodes, cutoff, -diff)),
                             table)

    def test_tensor_formula_and_unit(self):
        for nodes in [(1,), (2, 3), (2, 4, 7), (3, 5, 6, 9, 11)]:
            v = prod(y-x for x, y in combinations(nodes, 2))
            coeff = {0: Fraction(1)}
            for t in nodes:
                coeff[t] = -prod(Fraction(u, u-t) for u in nodes if u != t)
            delta = tensor_transfer(nodes, nodes[0], v*v)
            self.assertEqual(delta, {(i, j): v*v*a*b for i, a in coeff.items()
                                     for j, b in coeff.items()})
            for change in (1, v*v, -v*v-1):
                m = tensor_transfer(nodes, nodes[0], change)
                self.assertTrue(verify_tensor(m, len(nodes)-1, nodes[0], change,
                                              cap=2*nodes[-1]))
                self.assertEqual(m, {(j, i): n for (i, j), n in m.items()})

    def test_strip_detection(self):
        # This move has even total degree 2 null, but a row first
        # moment changes, which is forbidden in the strips of order 1.
        m = residual_move(1, 1)
        self.assertTrue(verify_move(m, 2, 1, 1))
        with self.assertRaises(ValueError):
            verify_tensor(m, 1, 1, 1)
        with self.assertRaises(ValueError):
            tensor_transfer((1, 4), 2, 1)
        with self.assertRaises(ValueError):
            tensor_transfer((1, 4), 1, 0.25)

    def test_reject_invalid_data(self):
        for nodes in [(), (1, 1), (2, 1), (0, 1)]:
            with self.assertRaises(ValueError):
                bulk_move(nodes, 1)
        with self.assertRaises(ValueError):
            transfer([2, 4], 1, 2, 7)
        with self.assertRaises(ValueError):
            apply_move({}, residual_move(2, 3))
        with self.assertRaises(ValueError):
            verify_move({(0, 0): 2}, 2, 1, 2)
        # A rectangular exchange preserves both margins but changes LR.
        exchange = {(0, 0): 1, (0, 1): -1, (1, 0): -1, (1, 1): 1}
        self.assertTrue(verify_move(exchange, 1, 1, 1))
        with self.assertRaises(ValueError):
            verify_move(exchange, 2, 1, 1)
        with self.assertRaises(ValueError):
            verify_move(exchange, 1, 2, 1)
        with self.assertRaises(ValueError):
            verify_move(exchange, 1, 1, 1, cap=1)
        with self.assertRaises(ValueError):
            verify_move({(0, 0): Fraction(1, 1)}, 1, 1, 1)


if __name__ == "__main__":
    unittest.main()
