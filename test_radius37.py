"""Regression checks for the variable triangle model."""
from fractions import Fraction as Q
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import radius37 as r


class RadiusChecks(unittest.TestCase):
    def test_rank_one(self):
        # A positive rank-one correction covers a single negative direction.
        r.dominate([[-20,0],[0,20]],[0,0],[6,0],Q(1))
        with self.assertRaises(ArithmeticError):
            r.dominate([[-20,0],[0,-20]],[0,0],[6,0],Q(1))

    def test_slice_bounds(self):
        for b in [Q(".5"),Q(".98560"),Q("1.100")]:
            lower,upper=r.price(b,True),r.price(b,False)
            for j in range(r.p.N):
                lo=Q(lower.v[j]+lower.e,r.p.S)
                hi=Q(upper.v[j]-upper.e,r.p.S)
                self.assertLess(lo,2/(b-r.p.H*(j+Q("17.5")))**2)
                self.assertLess(lo,hi)

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS") and shutil.which("c++"),
                         "external data and C++17 needed")
    def test_radius_replay(self):
        with tempfile.TemporaryDirectory() as td:
            exe=Path(td)/"bands37"
            subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                            str(Path(__file__).with_name("bands37.cpp")),"-o",str(exe)],check=True)
            out=r.verify(exe,Path(os.environ["PRIME37_WITNESS"]).read_bytes())
            self.assertEqual(len(out),6)
            self.assertGreater(min(out.values()),Q("0.000000001"))
