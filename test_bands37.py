"""End-to-end interval and small-grid tests. No numerical packages needed."""
from fractions import Fraction as Q
from math import comb
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import auxiliary
import bands37 as m
import profile37 as p
import schur
import spectrum37 as s
from verify_bands37 import certify_all


class FormChecks(unittest.TestCase):
    def test_operator_examples(self):
        auxiliary.check_constants()
        self.assertEqual(schur.example(),Q(5681000271968591,3384502037761228800))

    def test_upper_test_rejection(self):
        def form(x,y,z):
            return [[[x,x],[y,y]],[[y,y],[z,z]]]
        a={"D":form(100,0,100),"H":form(80,25,80),"E":form(0,0,0),"Q":form(10,0,10)}
        with self.assertRaises(ArithmeticError):
            s.certify(a,Q(1),Q(0),"Q")
        self.assertTrue(s.certify(a,Q(1),Q(1),"Q"))
        a["Q"][0][1]=a["Q"][1][0]=[-10,10]
        with self.assertRaises(ArithmeticError):
            s.certify(a,Q(1),Q(1),"Q")


@unittest.skipUnless(shutil.which("c++"),"C++17 compiler needed for form replay")
class BandChecks(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp=tempfile.TemporaryDirectory()
        cls.exe=Path(cls.tmp.name)/"forms"
        subprocess.run(["c++","-std=c++17","-O3","-ffp-contract=off",
                        str(Path(__file__).with_name("bands37.cpp")),"-o",str(cls.exe)],check=True)

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_direct_contractions(self):
        # Retain all 37 slots. Only indices 0,1,2 fit, so enumerating the
        # interior composition and both endpoints independently is cheap.
        base=[1,2,1]
        mark=[-1,1,3]
        t0=[2,0,-1]
        t1=[1,-2,4]
        zero=[[0]*3]*7
        mu=[1,3,5]
        price=[1,0,-3]
        residual=[2,1,0]
        lo=[1,2,3]
        hi=[3,4,8]
        arrays=[base,mark]+zero+[t0,t1]+zero+[mu,price,residual,[1]*3,lo,hi]
        raw=m.build(self.exe,[p.Box.of(a) for a in arrays],[0,1,2,3])
        def interior(d):
            for b in range(2):
                for a in range(3-2*b):
                    mass=comb(d,b)*comb(d-b,a)*mu[1]**a*mu[2]**b
                    yield (1,)*a+(2,)*b+(0,)*(d-a-b),mass
        def f(x):
            y=sum(x)
            if y>2:
                return 0
            prod=2**x.count(1)
            return 37*prod*t0[y]+t1[y]*sum(mark[j]*(prod//base[j]) for j in x)
        for sign in (1,-1):
            x=[2,-1,4,0,3,1] if sign==1 else [1,-2,3]
            def weight(a,b):
                if sign==1:
                    return x[s.idx(a,b)]
                if a==b:
                    return 0
                return sign*weight(b,a) if a<b else x[a*(a-1)//2+b]
            ans={key:0 for key in "DHEQLUR"}
            for u,z in interior(35):
                y=sum(u)
                total=0
                for a in range(3-y):
                    e=0
                    for b in range(3-y-a):
                        v=f(u+(a,b))*weight(a,b)
                        ans["D"]+=z*mu[a]*mu[b]*v*v
                        e+=v*mu[b]
                    total+=e*mu[a]
                    ans["E"]+=2*z*mu[a]*price[y+a]*e**2
                    ans["R"]+=2*z*mu[a]*residual[y+a]*e**2
                ans["Q"]+=z*total**2
                ans["L"]+=z*total**2*lo[y]
                ans["U"]+=z*total**2*hi[y]
            for u,z in interior(34):
                for a in range(3-sum(u)):
                    for b in range(3-sum(u)-a):
                        e=sum(f(u+(a,b,j))*mu[j] for j in range(3))*weight(a,b)
                        ans["H"]+=z*mu[a]*mu[b]*35*e**2*price[sum(u)+a+b]
            values=s.score(s.matrices(raw,sign),x)
            for key in "DHEQLU":
                factor=1 if key=="D" else p.H if key in "HE" else p.H**2
                v=ans[key]*factor*raw["unit"]/37
                self.assertLessEqual(values[key][0],v)
                self.assertLessEqual(v,values[key][1])
            rlo=rhi=0
            for b in range(3):
                for i,j in m.triangle(3):
                    c=2*weight(b,i)*weight(b,j)*(1 if i==j else 2)
                    u,v=raw["R"][b][s.idx(i,j)]
                    rlo+=min(c*u,c*v)
                    rhi+=max(c*u,c*v)
            v=ans["R"]*p.H*raw["unit"]/37
            self.assertTrue(rlo<=v<=rhi)

    @unittest.skipUnless(os.getenv("PRIME37_WITNESS"),"external data replay")
    def test_361_cell_certificate(self):
        data=m.inputs(Path(os.environ["PRIME37_WITNESS"]).read_bytes())
        r=m.build(self.exe,data,m.CUT)
        r["sha256"]=p.DIGEST
        out=certify_all(r)
        self.assertGreater(out["ratio"],Q("2.317"))
        self.assertGreater(out["probability_cut"],Q(".001263"))
        self.assertGreater(out["gain"],Q(".0011162"))
        self.assertLess(out["trace_upper"],Q(".00048164"))
