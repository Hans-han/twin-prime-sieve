"""Checks of the arithmetic, including a direct enumeration on a tiny grid."""
import itertools
import json
import os
from fractions import Fraction as Q
from pathlib import Path
import random
import unittest
from unittest.mock import patch

import endpoint37 as ep
import li_margin as lm
import profile37 as p
import projection as pr


class Profile(unittest.TestCase):
    def test_saved_intervals(self):
        ep.check_endpoints()
        self.assertEqual(lm.lower_charge(),4830954)
        self.assertEqual(lm.BASE_FULL-lm.DEN-253078316-220831-4830954,1115068407)
        self.assertEqual(lm.BASE40-lm.DEN-253078316-220831-4830954,785429546)

    def test_projection(self):
        for case in pr.CASES:
            pr.check(case)
        pr.radius_checks()

    def test_signed_packing(self):
        rng = random.Random(166)
        for n, m, bits in [(1,1,10),(18,7,100),(73,95,170)]:
            a = [rng.randrange(-2**bits,2**bits) for _ in range(n)]
            b = [rng.randrange(-2**bits,2**bits) for _ in range(m)]
            ref = [0]*max(7,m+n+2)
            for i,x in enumerate(a):
                for j,y in enumerate(b):
                    ref[i+j] += x*y
            for limit in (1,7,m+n-1,m+n+2):
                self.assertEqual(p.convolution(a,b,limit),ref[:limit])

    def test_offsets(self):
        # Uniform offsets are stochastically dominated by upward rounding.
        self.assertEqual(p.masses(2,2,True),([1,3,3,1],8))
        for d,grid in ((5,4),(36,20)):
            a,n = p.masses(d,grid,True)
            b,m = p.masses(d,grid,False)
            self.assertEqual(a,a[::-1])
            self.assertTrue(all(u*m>=v*n for u,v in
                                zip(itertools.accumulate(a),itertools.accumulate(b))))

    def test_log(self):
        for a,b in ((1,1),(5,4),(2,1),(2844,1499)):
            lo,hi = p.log_interval(a,b)
            u,v = pr.log_bounds(Q(a,b))
            self.assertTrue(Q(lo,p.S)<=v and u<=Q(hi,p.S))
            self.assertLess(hi-lo,4)

    def test_gram_and_erasures(self):
        # Four marked coordinates and length-three grid, evaluated literally.
        P = [[2,-1,1],[3,-2,4]]
        T = [[2,1,-3],[0,-4,5]]
        W = [Q(1),Q(4,5),Q(2,7)]
        def f(point):
            total = sum(point)
            if total>2:
                return 0
            ans = 0
            for l in range(len(P)):
                for a in range(len(point)):
                    term = T[l][total]
                    for b,j in enumerate(point):
                        term *= P[l if b==a else 0][j]
                    ans += term
            return ans
        with patch.object(p,"N",3):
            basis = [p.Box.of(u) for u in P]
            weights = p.Box.of([35,28,10],35)
            ts = {4:[p.Box.of(u) for u in T]}
            for d in (3,2):
                ts[d] = p.erase(basis,weights,ts[d+1],d)
            grams = p.grams(basis,weights,ts)
            for d in (2,3,4):
                sums = [Q(0)]*3
                for indices in itertools.product(range(3),repeat=d):
                    if sum(indices)>2:
                        continue
                    val = Q(0)
                    for x in itertools.product(range(3),repeat=4-d):
                        v = Q(f(indices+x))
                        for j in x:
                            v *= W[j]
                        val += v
                    part = val**2/d
                    for j in indices:
                        part *= W[j]
                    sums[sum(indices)] += part
                for direct,mid in zip(sums,grams[d].v):
                    self.assertLessEqual(abs(direct*p.S-mid),grams[d].e)

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"external data replay")
    def test_external_input(self):
        w = Path(os.environ["PRIME37_WITNESS"])
        expected = json.loads(Path(__file__).with_name("profile37.json").read_text())
        self.assertEqual(p.evaluate(w.read_bytes()),expected)
        self.assertEqual(lm.margin_ticks(w),785429546)
        self.assertEqual(lm.margin_ticks(w,lm.BASE_FULL),1115068407)
