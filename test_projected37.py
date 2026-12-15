"""Projection identities and conditional surplus checks."""
from fractions import Fraction as Q
import json
from math import gcd, prod
import os
from pathlib import Path
import unittest

from endpoint37 import check_endpoints
from li_margin import C, DEN, TICK
import projected37 as p
from tail37 import reprice


class Projection(unittest.TestCase):
    def test_fibre_constraints(self):
        # Direct harmonic functions, with a small-prime threshold of 5,
        # old divisor bound 27 and new bound 64.
        primes=[q for q in range(2,65) if all(q%a for a in range(2,q))]
        roots={d:[q for q in primes if d%q==0] for d in range(1,65)
               if not any(d%(q*q)==0 for q in primes)}
        mass={d:Q(1,prod(q-1 for q in qs)) for d,qs in roots.items()}
        group={d:prod(q for q in qs if q>5) for d,qs in roots.items()}
        old={d:int(d<=27) for d in roots}
        new={}
        for a in set(group.values()):
            cells=[d for d in roots if group[d]==a]
            num=sum(mass[d]*old[d] for d in cells)
            den=sum(mass[d] for d in cells)
            for d in cells:
                new[d]=num/den
        def arm(m,profile):
            return sum(profile[d]*mass[d]*prod(1-q*int(m%q==0) for q in roots[d])
                       for d in roots)
        def dot(f,g):
            return sum(f[d]*g[d]*mass[d] for d in roots)
        diff={d:old[d]-new[d] for d in roots}
        for m in range(1,1024):
            if gcd(m,30)==1:
                self.assertEqual(arm(m,diff),0)
        self.assertEqual(dot(new,diff),0)
        self.assertEqual(dot(old,old)-dot(new,new),dot(diff,diff))
        self.assertGreater(dot(diff,diff),0)

    def test_all_outer_costs(self):
        old=[2**39//(i+1) for i in range(1446)]
        q=p.new_lengths(old)
        self.assertEqual(len(q),2892)
        self.assertTrue(all(u>=v for u,v in zip(q,q[1:])))
        self.assertLess(q[0],old[0])
        for i,w in enumerate(q):
            j=p.EDGE+1+i
            R=Q(499999-10*j,10**6)
            fee=Q(p.cap(j),p.PRICE_SCALE)
            self.assertTrue(1/R<=fee<C)
            self.assertLessEqual(fee/w,C/old[i//2])

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"external data replay")
    def test_new_prices(self):
        file=Path(os.environ["PRIME37_WITNESS"])
        w=json.loads(file.read_bytes())
        old=p.pr.prices(reprice(w))
        changed=p.rates(w)
        self.assertEqual(changed[p.EDGE+1:],old[p.EDGE+1:])
        self.assertTrue(any(u>v for u,v in zip(changed,old)))
        intervals,net=p.margins(file)
        self.assertEqual(intervals,{"grid40":[1001695022107208710,1001695022107208711],
                                    "continuous":[1002029503365176314,1002029503365176315]})
        self.assertEqual(net,{"grid40":1441394358,"continuous":1775875616})
        gain=net["continuous"]
        self.assertGreater(Q(gain,926001041), Q("1.9177"))
        self.assertGreater(Q(gain,1488475299), Q("1.1930"))
        _,qmax,cost,_=check_endpoints()
        self.assertGreater(Q(gain,DEN),Q("2.352")*qmax)
        self.assertGreater(cost,Q("7.37")*Q(gain,TICK))
