"""Checks for the paired insertion estimate."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import os
import unittest

import tiltedpair37 as t


class PairedTilt(unittest.TestCase):
    def test_fractions(self):
        for (d,m,_),k in zip(t.ROWS,(5,7,13,28)):
            self.assertEqual(k,min((t.N-1)//d,2+(m+1)//d))
            touched = sum(int(i < k or j < k) for i in range(37) for j in range(i))
            self.assertEqual(Q(touched,comb(37,2)),1-Q((37-k)*(36-k),37*36))
        self.assertEqual(Q(sum(t.CAPS),t.TICK),t.lp.LOSS)

    def test_prices(self):
        for y in range(t.N):
            z=(y+35)*t.H
            p=t.baseline(t.lp.MIX,z,True)
            self.assertEqual(p,t.lp.prices(z,t.lp.MIX)[0])
            q=t.bv.MIX
            s=t.baseline(q,z,False)
            self.assertEqual(s,1/((Q(1,2)-z)**2*q/2+(1-q)*max(0,Q(1,4)-z)))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness required")
    def test_replay(self):
        raw=Path(os.environ["PRIME37_WITNESS"]).read_bytes()
        d=t.symmetric(raw)
        for key,val in [
            ("bv_charge",".012301558"), ("bv_probability",".012302109"),
            ("inner_charge",".010313479"), ("inner_probability",".010313941")
        ]:
            self.assertGreater(d[key],0)
            self.assertLess(d[key],Q(val))
        self.assertLess(d["inner_probability"],Q(".012496112")*Q(".8254"))


if __name__=="__main__":
    unittest.main()
