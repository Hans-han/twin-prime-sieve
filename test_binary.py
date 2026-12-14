"""Independent checks for the composite-only probability experiment."""
import csv
import math
import unittest
from fractions import Fraction as Q
from pathlib import Path
from test_research import direct
from refine import gains, binary, table, MESH, K
from twin_cert import f, F, value


def observations():
    with Path(__file__).with_name("binary.csv").open() as fobj:
        return list(csv.DictReader(fobj))


class ProbabilityTests(unittest.TestCase):
    def test_exact_cuts(self):
        data = observations()
        self.assertEqual(len(data), 10)
        for r in data:
            s, x, lo, hi = [int(r[k]) for k in ('s','x','lo','hi')]
            self.assertEqual(x, 2**s)
            if r['mode'] == 'fixed':
                self.assertTrue((lo-1)**100 < x**7 <= lo**100)
                self.assertTrue((hi-1)**8 < x <= hi**8)
            else:
                self.assertEqual(r['mode'], 'moving')
                z = math.exp(math.log(x)/math.log(math.log(x))**2)
                self.assertTrue(lo-1+.01 < z < lo-.01)
                self.assertEqual(hi, lo**2)

    def test_direct_small_counts(self):
        for s in (16,20):
            spf = direct(s)
            for row in observations():
                if int(row['s']) != s:
                    continue
                lo, hi = int(row['lo']), int(row['hi'])
                for key, cut in [('total',lo),('high',hi)]:
                    control = hit = 0
                    for n in range(4, len(spf)):
                        if spf[n] < cut:
                            continue
                        control += 1
                        hit += int(spf[n-2] == 0)
                    self.assertEqual(control, int(row['control_'+key]))
                    self.assertEqual(hit, int(row['hit_'+key]))

    def test_all_counts_and_sign_identity(self):
        for row in observations():
            for kind in ('control', 'hit'):
                total, high = (int(row[kind+'_'+col]) for col in ('total','high'))
                self.assertTrue(0 < high < total)
                self.assertAlmostEqual(high/total, float(row[kind+'_probability']), places=11)
                self.assertEqual(total*(1-2*Q(high,total)),total-2*high)
            for k in ('total','high'):
                self.assertLess(int(row['hit_'+k]),int(row['control_'+k]))

    def test_table_against_polynomials(self):
        for i in range(2*MESH,12*MESH+1,971):
            for T, j in ((f,0),(F,2)):
                lo,hi = value(T,Q(i,MESH))
                a,b = table()[i][j:j+2]
                self.assertTrue(Q(a,K)<=hi and Q(b,K)>=lo)

    def test_two_mesh_sizes(self):
        for a in (118,120,125):
            coarse = gains(a,2000)
            fine = gains(a)
            self.assertTrue(all(0 < u < v for u,v in zip(coarse,fine)))
        self.assertEqual(gains(70),(0,0))

    def test_surrogate_and_threshold(self):
        out = binary()
        lo,hi = out['bounds']
        self.assertTrue(lo > Q('.55856') and hi < Q('.561425'))
        self.assertTrue(lo < out['even'][0] < out['even'][1] < hi)
        self.assertTrue(out['control'][1] < Q(1,2))
        self.assertTrue(out['margin'] > Q('.01017'))


if __name__ == '__main__':
    unittest.main()
