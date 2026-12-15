import os
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import tempfile
import unittest

import bands37
import hybrid37 as m
import profile37 as p


class HybridTests(unittest.TestCase):
    def test_grid(self):
        m.erasure_check()
        q=m.MIX
        grid=m.price_grid(q)
        self.assertTrue(all(a<=b for a,b in zip(grid,grid[1:])))
        for n in (0,10,50000-1,50000,50000+1,len(grid)-1):
            t=Q(n,5000*m.SUBDIV)
            k=1/(q*(Q(1,2)-t)**2/2+(1-q)*max(0,Q(1,4)-t))
            self.assertLess(grid[n]-1,k*m.PREC)
            self.assertLessEqual(k*m.PREC,grid[n])
        with self.assertRaises(ArithmeticError):
            m.price_grid(Q(0))

    def test_convolution(self):
        a,b=m.weights(m.MIX)
        grid=m.price_grid(m.MIX)
        mass,den=p.masses(35,m.SUBDIV,True)
        for y in (0,1,1215,1230,1250,p.N-1):
            i=y*m.SUBDIV
            for power,box in ((1,a),(2,b)):
                val=sum(z*grid[i+j+1]**power for j,z in enumerate(mass))
                self.assertEqual(box.v[y],p.ceildiv(p.S*val,den*m.PREC**power))

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"requires pinned Li input")
    def test_replay(self):
        payload=Path(os.environ["PRIME37_WITNESS"]).read_bytes()
        x=m.symmetric(payload)
        self.assertLess(x["probability_upper"],Q(".01249945"))
        self.assertLess(x["hybrid_cost"],Q(".012498873"))
        self.assertGreater(x["triangle_floor"],Q(".013492"))
        self.assertLess(x["hybrid_cost"],Q(".9264")*x["triangle_floor"])
        with tempfile.TemporaryDirectory() as tmp:
            exe=Path(tmp)/"bands37"
            src=Path(bands37.__file__).with_suffix(".cpp")
            subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                            str(src),"-o",str(exe)],check=True)
            y=m.asymmetric(payload,exe)
        self.assertLess(y["probability_upper"],Q(".00943386"))
        self.assertLess(y["hybrid_cost"],Q(".008334168"))


if __name__=="__main__":
    unittest.main()
