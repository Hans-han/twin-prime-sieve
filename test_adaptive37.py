"""Exact checks of prefix supports, weighted allocation and signed integrals."""
from fractions import Fraction as Q
import json
import os
from pathlib import Path
import unittest

import adaptive37 as a


class PrefixChecks(unittest.TestCase):
    def test_rough_thresholds(self):
        # Li, Table 2. The value at index zero is the prime-only test.
        raw=[400000,404350,408350,412350,416380,419650,420450,421840,423260,
             424480,426650,428660,430570,432580,436620,440620,444600,448580]
        for k in range(1,18):
            self.assertEqual(a.ROUGH[k]*10+10,10**6-2*raw[k])
        for p in range(a.WIDTH):
            first=next((k for k,h in enumerate(a.HEIGHTS)
                        if 10*(2*a.EDGE+1+p)<=h),18)
            self.assertEqual(a.max_level(p),min(first,17))
            self.assertGreaterEqual(first,1)
        self.assertEqual(a.HEIGHTS[-1]//10-a.LAST+1,24561)

    def test_diagonals(self):
        for k in range(1,18):
            for j in (a.EDGE+1,27300,a.LAST):
                cost=Q(a.cap(j,k),a.PRICE_SCALE)
                self.assertLess(cost,a.C)
                self.assertGreater(cost,Q(10**6,499999-10*j))
        for i in (24561,25000,25800,a.EDGE):
            cost=Q(a.cap(i,17,True),a.PRICE_SCALE)
            self.assertLess(cost,Q(1000,237))
            self.assertGreater(cost,Q(10**6,499999-10*i))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness needed")
    def test_prices(self):
        f=Path(os.environ["PRIME37_WITNESS"])
        raw,margin=a.margins(f)
        self.assertEqual(raw,dict(grid40=[1001708670775604529,1001708670775604530],
                                  continuous=[1002043062820179754,1002043062820179755]))
        self.assertEqual(margin,dict(grid40=1480880675,continuous=1815272720))
        w=json.loads(f.read_bytes())
        old=a.reprice(w)
        rates=a.rates(w)
        self.assertEqual(rates[a.EDGE+1:],a.pr.prices(old)[a.EDGE+1:])
        self.assertTrue(all(0<r<=a.pr.S for r in rates[:a.EDGE+1]))
        # Direct, ungrouped sums of duration / cost on selected outer layers.
        lengths=a.schedule(tuple(old['price']))
        dt=[l-r for l,r in zip(lengths,lengths[1:]+(0,))]
        self.assertGreaterEqual(min(dt),0)
        for p in (0,103,104,484,1203,1204,2189,a.WIDTH-1):
            j=a.EDGE+1+p
            cap=lambda u: Q(a.cap(j,a.max_level(u)),a.PRICE_SCALE)
            indices=range(p,a.WIDTH)
            cover=sum(Q(dt[u],a.DEN)/cap(u) for u in indices)
            norm=sum(Q(dt[u],a.DEN)/(cap(u)*cover) for u in indices)
            cost=sum(Q(dt[u],a.DEN)*cap(u)/(cap(u)*cover)**2 for u in indices)
            self.assertEqual(norm,1)
            self.assertLessEqual(cost,a.C*2**28/old['price'][p//2])


if __name__=='__main__':
    unittest.main()
