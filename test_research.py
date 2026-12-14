"""Independent finite checks and consistency tests. Run python3 -m unittest."""
import csv
import math
from fractions import Fraction as Q
from pathlib import Path
import unittest

from twin_cert import down, up, f, F, B, value, integral
from verify import evaluate, log_bounds

ROOT = Path(__file__).resolve().parent


def rows():
    with (ROOT / 'samples.csv').open(encoding='utf8') as handle:
        return list(csv.DictReader(handle))


def direct(s):
    # Sieve every integer by its smallest prime factor, independently of C++.
    x = 1 << s
    smallest = [0] * (x + 1)
    for p in range(2, math.isqrt(x)+1):
        if smallest[p] == 0:
            for n in range(p*p, x+1, p):
                if smallest[n] == 0:
                    smallest[n] = p
    return smallest


class TestSamples(unittest.TestCase):
    def test_all_thresholds_and_totals(self):
        data = rows()
        self.assertEqual(len(data), 35)
        for r in data:
            for key, coefficient in [('lo','a'), ('hi','b')]:
                n, E = int(r[key]), int(Q(r[coefficient])*1000)*int(r['s'])
                self.assertTrue((n-1)**1000 < 2**E <= n**1000)
            if r['layer'] != 'all':
                continue
            layers = [z for z in data if (z['a'],z['s'])==(r['a'],r['s']) and z['layer']!='all']
            self.assertEqual(len(layers), int(r['max_factors'])-1)
            for k in ['votes', 'shifted_prime_votes']:
                self.assertEqual(sum(int(z[k]) for z in layers), int(r[k]))

    def test_small_scales(self):
        for s in (16, 20):
            spf = direct(s)
            for r in rows():
                if int(r['s']) != s or r['layer'] != 'all':
                    continue
                lo, hi, k = (int(r[c]) for c in ('lo','hi','max_factors'))
                result = {i:[0,0] for i in range(2,k+1)}
                for n in range(4, len(spf)):
                    if spf[n] < lo:
                        continue
                    m, marked_count, factors = n, 0, 0
                    while m > 1:
                        p = spf[m] or m
                        factors += 1
                        marked_count += p < hi
                        m //= p
                    if 2 <= factors <= k and marked_count <= 1:
                        result[factors][0] += 2-marked_count
                        if spf[n-2] == 0:
                            result[factors][1] += 2-marked_count
                for z in rows():
                    if (z['s'], z['a']) == (r['s'], r['a']) and z['layer']!='all':
                        self.assertEqual(result[int(z['layer'])],
                                         [int(z['votes']), int(z['shifted_prime_votes'])])


class TestBounds(unittest.TestCase):
    def test_rational_rounding(self):
        self.assertEqual((down(Q(-5,3)), up(Q(-5,3))), (-2,-1))

    def test_known_functions(self):
        for u in (Q(9,4), Q(5,2), Q(15,4)):
            true = log_bounds(u-1)
            lo, hi = value(f, u)
            self.assertTrue(lo <= true[0] <= true[1] <= hi)
            if u <= 3:
                x, y = value(B, u)
                self.assertTrue(x <= 1+true[0] <= 1+true[1] <= y)

    def test_outer_integral(self):
        # F0 = 1 on [2,3]. Test the closed form integral of 1/(t*(1-t)).
        lo, hi = integral(F, Q(1), Q(1,4), Q(1,4), Q(1,2))
        l, u = log_bounds(Q(3))
        self.assertTrue(lo <= l <= u <= hi)

    def test_level_and_thresholds(self):
        for a,b in [('.118','.221'),('.120','.257')]:
            r = evaluate(a,b)
            self.assertLess(r['U_mark'][1],r['U'][0])
            self.assertGreater(r['V_mark'][0],r['V'][1])
            self.assertLess(r['threshold_mark'][1],r['K_even'][0])
            self.assertLess(r['K_even'][1],r['ceiling'][0])
        self.assertGreater(r['threshold23'][0],Q(27,20))
        self.assertLess(r['threshold23'][1],2*r['M2'][0]/r['M23'][1])

    def test_pointwise_pair_correction(self):
        for n in range(9):
            W = 1-Q(n,2)
            w = max(0,W)
            g = w-W
            for p in range(math.comb(n,2)+1):
                h = max(g-Q(p,6),0)
                e = (n>=3)*max(Q(p,6)-g,0)
                self.assertEqual(h, g-(n>=3)*Q(p,6)+e)
                self.assertLessEqual(w, W+Q(p,6)+h)
                if n <= 4:
                    self.assertEqual(e,0)
                else:
                    self.assertLessEqual(e,Q((n-3)*(n-4),12))


if __name__ == '__main__':
    unittest.main()
