"""Independent certificates in the finite two-way moment problem."""
import unittest
from math import comb
import strips


class StripChecks(unittest.TestCase):
    def test_observed_block(self):
        self.assertEqual(list(strips.intervals()), [
            (4, 1314522420, 1531122642, 216600222),
            (5, 1398787007, 1416420022, 17633015),
            (6, 1406487119, 1406530754, 43635),
            (7, 1406495030, 1406495030, 0),
        ])

    def test_lower_inverse(self):
        h = strips.block()
        for r in [5, 6]:
            v = strips.lower(h, r)
            self.assertEqual(-v[0], sum(
                n*comb(i-1, r)*comb(j-1, r) for (i, j), n in h.items()
                if i > r and j > r))
            change = strips.difference(r, v)
            for i, j in strips.triangle(15):
                if i > r and j > r:
                    self.assertEqual(change.get((i, j), 0)+h.get((i, j), 0), 0)

    def test_active_inequalities(self):
        # Linear forms in the order a,b,c,d,e,f,g,j,i,k.
        forms = {
            (5, 9): [0,0,0,-6,0,0,0,0,0,0],
            (9, 5): [0,0,0,0,0,0,0,0,0,-6],
            (5, 8): [0,0,-6,36,0,0,15,0,0,0],
            (8, 5): [0,0,0,0,0,0,0,-6,15,36],
            (6, 8): [0,0,1,-6,0,0,-6,0,0,0],
            (8, 6): [0,0,0,0,0,0,0,1,-6,-6],
            (5, 7): [0,-6,36,-90,0,15,-90,0,-20,0],
            (7, 5): [0,0,0,0,-6,15,-20,36,-90,-90],
            (6, 7): [0,1,-6,15,0,-6,36,0,15,0],
            (3, 4): [-300,400,-300,120,225,-300,225,-90,120,15],
        }
        for k in range(10):
            vector = [int(k == j) for j in range(10)]
            delta = strips.difference(5, vector)
            for p, coefficients in forms.items():
                self.assertEqual(delta.get(p, 0), coefficients[k])
        self.assertEqual(strips.upper_five(strips.block()),
                         [9924992, 962627, 17170, 31, 962944, 208314, 3360, 17226, 3370, 34])
        self.assertEqual(strips.upper_six(strips.block()), [35724, 454, 456])

    def test_unit_steps(self):
        # For a numerator changing by n the floor of numerator/6
        # increases at least n//6, irrespective of the residue.
        for dc, df, dj, dg, di in [
            (1,0,0,0,0), (0,1,0,0,0), (0,0,1,0,0),
            (2,6,0,1,0), (3,6,0,1,0),
            *((0, f, j, 0, 1) for f in (3,4) for j in (2,3))
        ]:
            db = (36*dc+15*df-90*dg-20*di)//6
            de = (15*df-20*dg+36*dj-90*di)//6
            self.assertGreater(400*db-300*dc+225*de-300*df+225*dg-90*dj+120*di, 0)
