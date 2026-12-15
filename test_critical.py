"""Independent checks of finite certificates, algebra and benchmark constants."""
import csv
import io
from fractions import Fraction as Q
from math import comb, prod
from pathlib import Path
import unittest

import beta_cert
import compare
import critical as c
import envelope
import fast_envelope
import overlap

ROOT = Path(__file__).parent


def binomial(n, q):
    return [comb(n, i)*q**i*(1-q)**(n-i) for i in range(n+1)]


def log_bounds(x):
    """Sum the atanh series after binary range reduction, with a geometric tail."""
    def series(y):
        z = (y-1)/(y+1)
        assert 0 <= z <= Q(1,3)
        lo = 2*sum(z**(2*i+1)/(2*i+1) for i in range(24))
        return lo, lo+2*z**49/(49*(1-z*z))
    e = 0
    while x < 1:
        x *= 2
        e -= 1
    while x > 2:
        x /= 2
        e += 1
    a, b = series(x)
    u, v = series(Q(2))
    return a+min(e*u,e*v), b+max(e*u,e*v)


class Critical(unittest.TestCase):
    def test_table(self):
        out = io.StringIO()
        c.table(out)
        self.assertEqual(out.getvalue(), (ROOT/"critical.csv").read_text())
        rows = list(csv.DictReader(out.getvalue().splitlines()))
        self.assertEqual(len(rows), 18)
        for row in rows:
            n, q = int(row["exact_nc"]), Q(row["q"])
            roots = tuple(map(int, row["support_at_nc"].split()))
            self.assertEqual(roots[-1], n)
            pos, weights = c.verify(n, q, roots[:-1])
            self.assertGreater(pos, 0)
            # Check all moments separately in the monomial basis via Stirling numbers.
            stirling = [1]
            for j in range(len(roots)):
                moment = sum(stirling[i]*prod(range(n-i+1,n+1))*q**i
                             for i in range(j+1))
                self.assertEqual(sum(w*x**j for x,w in weights.items()), moment)
                stirling = [0]+[i*stirling[i]+stirling[i-1] for i in range(1,j+1)]+[1]
            if row["k"] == "7" and q == Q(1,1024):
                self.assertEqual(n, 4244)
                with self.assertRaises(ValueError):
                    c.verify(n-1, q, roots[:-1])
                with self.assertRaises(ValueError):
                    c.verify(n+1, q, roots[:-1])

    def test_vertices(self):
        for q in (Q(1,2), Q(2,5), Q(1,3), Q(1,5)):
            for n in range(2, 14):
                probs = binomial(n,q)
                for k in range(1, min(n,7)+1):
                    def minimum(N,K):
                        data = [comb(N,j)*q**j for j in range(K+1)]
                        return envelope.extremum(N,data,True)[0]
                    lo = minimum(n,k)
                    if k%2 == 0:
                        self.assertEqual(lo,(1-q)*minimum(n-1,k-1))
                    else:
                        m = k//2
                        if n < c.lower(m,q):
                            self.assertGreater(lo,0)
                        if n >= min(c.upper(m,q),c.spectral_upper(m,q)):
                            self.assertEqual(lo,0)
                        for roots in envelope.vertices(n,k,True):
                            exact = sum(w*prod(r-i for r in roots)
                                        for i,w in enumerate(probs))
                            self.assertEqual(exact,c.expectation(n,q,c.polynomial(roots)))

    def test_quadratic_form(self):
        for n, m, q in [(8,3,Q(1,2)), (11,4,Q(2,5)), (22,5,Q(1,3)), (30,3,Q(1,4))]:
            p, mu, b = 1-q, n*q, 1-2*q
            a = q/p
            w = [comb(n,i)*a**i for i in range(m+1)]
            def B(i,d):
                # Coefficients of (1-t)^d (1+a t)^(n-d), including d=-1.
                return sum(((-1)**j*comb(d,j) if d>=0 else 1) *
                           comb(n-d,i-j)*a**(i-j) for j in range(i+1))
            values = {d:[B(i,d) for i in range(m+1)] for d in range(-1,n+1)}
            probs = binomial(n,q)
            def G(d,x):
                return sum(u*v for u,v in zip(values[d],x))
            def form(x):
                return sum(mass*(d-1)*G(d,x)*G(d-1,x) for d,mass in enumerate(probs))
            ones = [1]*(m+1)
            for i, row in enumerate(c.row_test(n,m,q)):
                e = [int(j==i) for j in range(m+1)]
                self.assertEqual(row,p*(form([1+v for v in e])-form(e)-form(ones))/w[i])
            x = list(range(m+1,0,-1))
            left = sum(mass*(1-d)*G(d,x)**2 for d,mass in enumerate(probs))
            self.assertEqual(left,(m+1-mu)*G(0,x))
            for x in [ones, x, [(-1)**i*(i+2) for i in range(m+1)]]:
                y = [sum(x[i:]) for i in range(m+1)]
                direct = 2*p*form(x)
                x = x+[0]
                rhs = sum(w[i]*(mu-i-b)*x[i]**2
                          -(w[i]-(w[i-1] if i else 0))*y[i]**2
                          +w[i]*q*b*(n-i)*(x[i]-x[i+1])**2 for i in range(m+1))
                self.assertEqual(direct, rhs)

    def test_spectral(self):
        self.assertLess(beta_cert.bracket(Q("0.62498"))[1],0)
        self.assertGreater(beta_cert.bracket(Q(5,8))[0],0)
        for m in (1,3,100,10000):
            for q in (Q(1,2),Q(1,1024),Q(1,10**6)):
                n = c.spectral_upper(m,q)
                self.assertTrue(c.spectral_sufficient(n,m,q))
                self.assertFalse(c.spectral_sufficient(n-1,m,q))
        self.assertEqual(c.spectral_upper(10000,Q(1,1024)),10305880)

    def test_width_constants(self):
        a,b,s = Q("0.0001"),Q("2.6126"),Q("2.5")
        self.assertEqual((b-a)/s,Q("1.045"))
        hi = lambda x: log_bounds(x)[1]
        self.assertGreater((s-1)*(1-hi(Q("0.8")))-hi(2*b),Q("0.18"))
        self.assertLess(a*(1+hi(b/a)),Q("0.00112"))
        for v in [Q("0.8"),Q("2.331")]:
            self.assertGreater(v**3*(b-v)**2,1)
        self.assertLess(Q("2.332")**3*(b-Q("2.332"))**2,1)
        v = Q("2.331")
        self.assertGreater(s*v-(s-1)*b*hi(v)-b*hi(b),Q("0.0019"))
        self.assertGreater(log_bounds(Q(2))[0]-hi(Q(3))*12/23,0)
        lo, high = Q("3.5911214766"), Q("3.5911214767")
        self.assertLess(lo*(hi(lo)-1),1)
        self.assertGreater(high*(log_bounds(high)[0]-1),1)

    def test_fast_and_reference(self):
        def check(cap, moments):
            for lower in (True,False):
                self.assertEqual(fast_envelope.extremum(cap,moments,lower),
                                 envelope.extremum(cap,moments,lower))
        for cap in range(1,10):
            for k in range(1,cap+1):
                for counts in ([1]+[0]*cap,[0]*cap+[1],list(range(cap+1))):
                    check(cap,envelope.moments(counts,k))
        for s,joint in overlap.read_blocks(ROOT/"expansion_counts.csv").items():
            if s>=28:
                h = envelope.total_hist(s,joint)
                for k in (7,9,11,12,13):
                    check(len(h)-1,envelope.moments(h,k))

    def test_comparison(self):
        out = io.StringIO()
        compare.benchmark(out)
        self.assertEqual(out.getvalue(),(ROOT/"comparison.csv").read_text())
        rows = list(csv.DictReader(out.getvalue().splitlines()))
        self.assertEqual(len(rows),55)
        for v in rows:
            width = Q(v['clipped_width'])
            best = Q(v['lp_width'])
            self.assertTrue(0 <= best <= width)
            if v['s']=="38" and v['r']=="11":
                self.assertEqual(width,266363287)
                self.assertEqual(best,Q(274879079714,8415))
                self.assertEqual(round(100*(1-best/width),2),Q("87.74"))


if __name__ == "__main__":
    unittest.main()
