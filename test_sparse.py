"""Small exact checks of the sparse factor-count reduction.

The band boundaries are illustrative. These tests verify the finite
identities, not any analytic estimate for primes.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import factorial, prod
import unittest


def prime_factors(n):
    """Distinct prime factors, for a small positive integer."""
    factors = []
    p = 2
    while p*p <= n:
        if n % p == 0:
            factors.append(p)
        while n % p == 0:
            n //= p
        p += 1
    if n > 1:
        factors.append(n)
    return factors


def phi(n):
    for p in prime_factors(n):
        n -= n//p
    return n


def subsets(values):
    for r in range(len(values) + 1):
        yield from combinations(values, r)


class SparseChecks(unittest.TestCase):
    def test_model_factor(self):
        # In particular e and s need not be coprime, so phi(se) may
        # involve squared primes. Values at 13 and 17 are above w.
        small = (3, 5, 7, 11)
        mass = 2*prod(Fraction(p, p-1) for p in small)
        c2 = prod(1-Fraction(1, (p-1)**2) for p in small)
        primes = small + (13, 17)
        for marks in product((0, 1, 2), repeat=len(primes)):
            sp = {p for p, a in zip(primes, marks) if a == 1}
            up = {p for p, a in zip(primes, marks) if a == 2}
            s = prod(sp)
            exact = mass*sum(
                Fraction((-1)**len(e), phi(s*prod(e))) for e in subsets(small)
                if up.isdisjoint(e))
            expected = 2*c2/s
            expected *= prod(Fraction(p-1, p-2) for p in sp|up if p in small)
            expected *= prod(Fraction(p, p-1) for p in sp if p not in small)
            self.assertEqual(exact, expected)

    def test_first_occupied_band_rule(self):
        bands = ((5, 7), (11, 13), (17, 19), (23, 29), (31, 37))
        pool = [p for group in bands for p in group] + [41, 43]
        # Enumerate product factorizations picked by the coefficient
        # on the cofactor. It must omit all bands up through max(T).
        for k in (1, 2, 3):
            ways = Counter()
            for chosen in combinations(range(len(bands)), k):
                forbidden = {p for group in bands[:chosen[-1]+1] for p in group}
                later = [p for p in pool if p not in forbidden]
                for factors in product(*(bands[b] for b in chosen)):
                    for extra in subsets(later):
                        ways[prod(factors)*prod(extra)] += 1
            valid = set()
            for factors in subsets(pool):
                positive = [len(set(factors).intersection(group)) for group in bands
                            if not set(factors).isdisjoint(group)]
                if len(positive) >= k and all(v == 1 for v in positive[:k]):
                    valid.add(prod(factors))
            self.assertEqual(Counter(valid), ways)

    def test_deletion_probability(self):
        # Zero is outside every band. Calculate exact probabilities
        # with respect to a nonuniform product law.
        weights = (6, 2, 1, 2, 1, 3)
        total = sum(weights)
        for d in range(1, 6):
            for k in (1, 2, 3):
                bad_weight = 0
                for labels in product(range(len(weights)), repeat=d):
                    selected = sorted(set(labels)-{0})[:k]
                    if not any(labels.count(v) >= 2 for v in selected):
                        continue
                    bad_weight += prod(weights[v] for v in labels)
                    self.assertTrue(any(
                        v in sorted(set(labels[:r]+labels[r+1:])-{0})[:k]
                        for r, v in enumerate(labels)))
                self.assertLessEqual(bad_weight, d*k*max(weights[1:])*total**(d-1))

    def test_ordinary_count_exponents(self):
        theta = 60
        for b in range(10):
            rho = Fraction(b+1, theta)
            for eps in (0, 1):
                for z in range(b+eps+1):
                    for missing in range(b+eps-z+1):
                        ell = b+eps-z-missing
                        ratio = Fraction(theta**ell*factorial(b), theta**b*factorial(ell))
                        self.assertLessEqual(ratio, rho**(z+missing-eps))
                        gain = eps*max(2-missing, 0)
                        power = z+(max(1, missing-1) if eps else missing)
                        self.assertEqual(z+missing-eps+gain, power)
                        self.assertEqual(power == 0, not (z or missing or eps))


if __name__ == "__main__":
    unittest.main()
