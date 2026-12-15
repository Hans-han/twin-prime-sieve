from fractions import Fraction as Q
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

import bands37
import gatemass37 as g


class GateMassTests(unittest.TestCase):
    def test_direct_tilt(self):
        # Check the one-pass recurrences against the full sums for a prefix.
        for d,m,rate in g.ROWS:
            mu,marked,r=g.tilted(d,m,rate)
            z=Q(1000-rate,1000)
            self.assertTrue(all(q>=0 for q in marked.v))
            self.assertEqual(sum(marked.v[:d]),0)
            caps=[]
            for j in range(d+12):
                u=0 if j<d else (1+sum(caps[:j-d+1],Q()))/j
                caps.append(u)
                v=sum((cap*z**(j-i-1)*(1+z)/2
                       for i,cap in enumerate(caps[:-1])),Q())
                v+=u*(1+2*z)/(6*z)
                self.assertGreaterEqual(Q(marked.v[j],g.S),v)
                self.assertGreaterEqual(Q(mu.v[j],g.S),v+z**j*Q(d,max(j,d)))
            for j in (0,d,749,750,m-1,m,m+1,g.N-1):
                self.assertGreaterEqual(Q(r.v[j],g.S),z**(m-j))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness required")
    def test_margin(self):
        f=Path(os.environ["PRIME37_WITNESS"])
        last,parts,old,new=g.margins(f)
        self.assertEqual(last,(219676,31846,1429668))
        cost,probability=g.revised_probability(f.read_bytes(),last[0])
        self.assertLess(cost,Q(".012495552"))
        self.assertLess(probability,Q(".012496112"))
        self.assertEqual(parts,(227418627,42871))
        self.assertEqual(old,dict(grid40=1441394358,continuous=1775875616))
        self.assertEqual(new,dict(grid40=1467232007,continuous=1801713265))
        self.assertGreater(Q(new['continuous'],g.lm.DEN),Q(".00180171"))
        self.assertGreater(Q(new['continuous'],g.lm.DEN),Q("2.386")*Q(".000754882"))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"pinned witness required")
    def test_pair(self):
        f=Path(os.environ["PRIME37_WITNESS"])
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/"bands37"
            src=Path(bands37.__file__).with_suffix(".cpp")
            subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                            str(src),"-o",str(exe)],check=True)
            v,s,a,floor=g.pair_bounds(f.read_bytes(),exe)
        self.assertEqual(v,[167503689,59028807,7624031,219676])
        self.assertLess(s[0],Q(".01277846"))
        self.assertLess(s[1],Q(".01278146"))
        self.assertLess(a[0],Q(".00857156"))
        self.assertLess(a[1],Q(".00970464"))
        self.assertGreater(floor,Q(".01323549"))
        self.assertLess(s[0],Q(".9655")*floor)


if __name__=="__main__":
    unittest.main()
