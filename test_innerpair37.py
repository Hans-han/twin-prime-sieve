"""Finite checks for innerpair37. No arithmetic theorem is tested here."""
import json
from fractions import Fraction as Q
from pathlib import Path
import os
import unittest

import innerpair37 as b


class InnerPairChecks(unittest.TestCase):
    def test_loss_bound(self):
        q = b.MIX
        for n in range(0, 29161, 209):
            t = Q(n, 10**5)
            full = min(b.CAP, max(0, b.ALPHA-t))
            k, l, m = b.prices(t, q)
            for f in range(11):
                lost = full*Q(f,10)
                new = 1/(q*(Q(1,2)-t)**2/2+(1-q)*(full-lost))
                self.assertLessEqual(new, k+l*lost)
                self.assertLessEqual(new**2, k*k+m*lost)

    def test_offsets(self):
        k,m = b.base_weights(b.MIX)
        for j in (0,71,563,780,1187,1277,1296,1311,1314,1421):
            low = b.prices(j*b.H,b.MIX)[0]
            high = b.prices((j+35)*b.H,b.MIX)[0]
            for v,r in ((k,1),(m,2)):
                self.assertGreaterEqual(Q(v.v[j],b.S),low**r)
                self.assertLess(Q(v.v[j],b.S),high**r+Q(1,10**20))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness required")
    def test_replay(self):
        raw = Path(os.environ["PRIME37_WITNESS"]).read_bytes()
        d = b.symmetric(raw)
        self.assertEqual(d["count"],21971)
        for name, upper in [
            ("cost",".010481321"), ("probability",".010481791"),
            ("first",".010275645"), ("second",".251591"),
            ("erasure",".000195299"), ("base",".010261953"),
            ("base_square",".249717"), ("upper_penalty",".000013692"),
            ("upper_square",".001874"), ("failure",".000000000000000033")
        ]:
            self.assertGreater(d[name],0)
            self.assertLess(d[name],Q(upper))
        self.assertGreater(d["denominator"],Q(".9999552075"))
        self.assertLess(d["probability"],Q(".012496112")*Q(".8389"))
        w = json.loads(raw)
        w["theta"][1300] = [0]*len(w["theta"][1300])
        with self.assertRaises(ArithmeticError):
            b.one_owner(w)


if __name__ == "__main__":
    unittest.main()
