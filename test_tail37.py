"""Verify terminal repricing and its effects on the signed margin."""
import json
import os
from pathlib import Path
import unittest

from fractions import Fraction as Q
import endpoint37
import li_margin as lm
import lower37 as lo
import tail37 as ts


class TerminalPrices(unittest.TestCase):
    def test_revised_comparisons(self):
        gain=Q(1488475299,lm.TICK)
        qmin,qmax,cost,_=endpoint37.check_endpoints()
        self.assertGreater(gain,Q("1.971")*qmax)
        self.assertGreater(cost,Q("8.80")*gain)
        self.assertGreater(Q(1488475299,926001041),Q("1.6074"))
        self.assertGreater(Q(1152179235,596362134),Q("1.9320"))

    def test_unchanged_layers(self):
        old = {"price":[2**42]*1446,"op":2**28}
        trial = ts.reprice(old)["price"]
        self.assertEqual(old["price"],[2**42]*1446)
        self.assertEqual(trial[:1180],old["price"][:1180])
        self.assertEqual(trial[1180:1381:10],list(ts.KNOTS))
        for d,*_ in lm.GATES:
            last = 20*(1421-d+36)
            self.assertLess(last,26249+2*1180)
        self.assertTrue(all(a>=b>=1 for a,b in zip(trial,trial[1:])))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"external data replay")
    def test_terminal_replay(self):
        path = Path(os.environ["PRIME37_WITNESS"])
        payload = path.read_bytes()
        result = ts.evaluate(payload)
        self.assertEqual(result,ts.INTERVALS)
        cost = lm.DEN+lm.upper_charge(path)+lo.charge(lo.CAPS)
        for key,target in (("grid40",1152179235),("continuous",1488475299)):
            self.assertEqual(result[key][0]//10**6-cost,target)
        old = json.loads(payload)
        new = ts.reprice(old)
        self.assertEqual({k for k in old if old[k]!=new[k]},{"price"})
        rates = new["price"]
        self.assertEqual(min(rates),4)
        self.assertLess(lm.C*new["op"],2**31*min(rates))
