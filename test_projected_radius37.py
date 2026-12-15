"""End-to-end projected price and triangle test."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from fractions import Fraction as Q
import projected_radius37 as r


class ProjectedRadius(unittest.TestCase):
    @unittest.skipUnless(os.getenv("PRIME37_WITNESS") and shutil.which("c++"),
                         "external data and C++17 needed")
    def test_projected_radius_replay(self):
        with tempfile.TemporaryDirectory() as td:
            exe=Path(td)/"bands37"
            subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                            str(Path(__file__).with_name("bands37.cpp")),"-o",str(exe)],check=True)
            out=r.verify(exe,Path(os.environ["PRIME37_WITNESS"]).read_bytes())
            self.assertEqual(len(out),11)
            self.assertGreater(min(out.values()),Q("0.000000001"))
