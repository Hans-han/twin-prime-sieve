"""Tiny direct-integral and original witness checks for lower37."""
import itertools
import os
from fractions import Fraction as Q
from pathlib import Path
import unittest
from unittest.mock import patch

import lower37 as lo
import profile37 as p


class LowerGates(unittest.TestCase):
    def test_envelope(self):
        lo.constants()
        self.assertEqual(sum(delta for z,delta in lo.JUMPS),lo.PLATEAU)
        for x in [Q(1,10), Q(1), Q(3,2), Q(2), Q(10)]:
            a,b = lo.primitive(x)
            self.assertTrue(0 < a <= b and b-a < Q(1,10**17))
        for i in range(5):
            u = lo.weights(i)
            self.assertTrue(all(0 < x <= p.S for x in u.v))

    def test_sections(self):
        profiles = [[2,-1,1],[3,-2,4]]
        theta = [[2,1,-3],[0,-4,5]]
        weights = [Q(1),Q(4,5),Q(2,7)]
        d = 3
        with patch.object(p,"N",3):
            z = lo.sections([p.Box.of(u) for u in profiles],p.Box.of([35,28,10],35),
                            [p.Box.of(v) for v in theta],d)
            for j in range(3):
                result = Q(0)
                for y in itertools.product(range(3),repeat=d):
                    point = (j,)+y
                    t = sum(point)
                    if t > 2:
                        continue
                    f = 0
                    for r in range(len(profiles)):
                        for a in range(d+1):
                            value = theta[r][t]
                            for b,h in enumerate(point):
                                value *= profiles[r if b==a else 0][h]
                            f += value
                    term = Q(f*f)
                    for k in y:
                        term *= weights[k]
                    result += term
                self.assertLessEqual(abs(result*p.S-z.v[j]),z.e)

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"external data replay")
    def test_external_lower(self):
        payload = Path(os.environ["PRIME37_WITNESS"]).read_bytes()
        self.assertEqual(lo.compute(payload),lo.CAPS)
        self.assertEqual(lo.charge(lo.CAPS),lo.COST)
