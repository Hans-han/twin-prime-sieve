"""Check the optimization against all binary tables of several small sizes."""
from fractions import Fraction
import itertools
import random
import unittest

from marked_hits import extremal, marked


def short(h,d):
    h = sorted(h)
    return any(y-x <= d for x,y in zip(h,h[1:]))


class HitTables(unittest.TestCase):
    def verify(self, h, d, n, c):
        r = extremal(h,d,n,c)
        atoms = r["atoms"]
        self.assertLessEqual(len(atoms), 2*len(h)+2)
        self.assertEqual(sum(x["rows"] for x in atoms), n)
        for i,a in enumerate(h):
            self.assertEqual(sum(x["rows"] for x in atoms if a in x["hits"]), c[i])
        self.assertEqual(sum(x["rows"] for x in atoms if short(x["hits"],d)),
                         r["minimum_rows"])
        witness = r["maximizing_shifts"]
        if witness:
            self.assertLessEqual(max(witness)-min(witness),d)
            numerator = sum(c[h.index(a)] for a in witness)-n
            self.assertEqual(Fraction(numerator,n*(len(witness)-1)),
                             Fraction(r["fractional_probability"]))
        else:
            self.assertEqual(r["minimum_rows"],0)
        return r

    def test_enumerate_all_small_tables(self):
        for h,d,n in (([4,9,2,6],4,3), ([0,1,2],2,4), ([5,1,7,10,2],3,2)):
            ans = {}
            for table in itertools.product(range(2**len(h)),repeat=n):
                hits = [[a for i,a in enumerate(h) if b & (1<<i)] for b in table]
                c = tuple(sum(a in row for row in hits) for a in h)
                k = sum(short(row,d) for row in hits)
                ans[c] = min(k,ans.get(c,n))
            for c,m in ans.items():
                self.assertEqual(self.verify(h,d,n,c)["minimum_rows"],m)

    def test_large_counts(self):
        rng = random.Random(168)
        for _ in range(24):
            h = rng.sample(range(169),37)
            n = 10**20
            c = [rng.randrange(n+1) for a in h]
            self.verify(h,rng.randrange(169),n,c)
        r = self.verify([0,1,2],2,2,[1,1,1])
        self.assertEqual((r["minimum_rows"],r["fractional_probability"]),(1,"1/4"))

    def test_marked(self):
        r = marked([0,2],2,[{"rows":4,"counts":[3,3]}, {"rows":4,"counts":[0,0]}])
        self.assertEqual((r["minimum_rows"],r["minimum_probability"]),(2,"1/4"))
        self.assertEqual(extremal([0,2],2,8,[3,3])["minimum_rows"],0)
        with self.assertRaises(ValueError):
            extremal([0,0],2,8,[3,3])
