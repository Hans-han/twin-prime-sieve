"""A fixed witness and a continuum of mixture weights."""
from fractions import Fraction as Q
from pathlib import Path
import os
import shutil
import subprocess
import tempfile
import unittest

import ratio37 as r
import bands37


class RatioChecks(unittest.TestCase):
    def test_affine_price(self):
        for top,cap,q0 in [(Q('.25'),Q('.25'),Q('.4765')),
                           (Q('.26247'),Q('.1499'),Q('.2'))]:
            first,last=[r.tangent(q0,q,top,cap).v for q in [0,1]]
            for y in (0,520,1001,1220,1279,1296,1329,1421):
                high=(y+35)*r.p.H
                for q in [Q('.01'),q0,Q('.5'),Q(1)]:
                    bound=1/(q*(Q('.5')-high)**2/2+(1-q)*min(cap,max(0,top-high)))
                    self.assertLessEqual((first[y]*(1-q)+last[y]*q)/r.p.S,bound)

    def test_relative_charge(self):
        self.assertEqual(r.A,Q('.000044792529'))
        self.assertTrue(Q('.000195298') < r.erasure_error() < Q('.000195299'))
        a=dict(surplus=Q(5),mass_upper=Q(8),mass_lower=Q(7))
        z=r.results(a,Q(10))
        self.assertEqual(z['ratio'],Q(16,7))
        self.assertEqual(z['probability'],Q(10,7))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS") and shutil.which("c++"),
                         "external witness and C++17 needed")
    def test_exact_replay(self):
        with tempfile.TemporaryDirectory() as td:
            exe=Path(td)/"bands37"
            source=Path(bands37.__file__).with_name("bands37.cpp")
            subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                            str(source),"-o",str(exe)],check=True)
            z=r.verify(exe,Path(os.environ["PRIME37_WITNESS"]).read_bytes())
        for name,fraction,cut,prob,ratio in [
                ('','.17336','.00154505','.00891255','5.76842'),
                ('inner_','.20508','.00155674','.00759102','4.87621')]:
            self.assertGreater(z[name+'fraction'],Q(fraction))
            self.assertGreater(z[name+'sufficient'],Q(cut))
            self.assertLess(z[name+'probability'],Q(prob))
            self.assertLess(z[name+'ratio'],Q(ratio))
            self.assertGreater(z[name+'dual_Q'],Q('.0000005'))
            self.assertGreater(z[name+'dual_L'],Q('.0000005'))
