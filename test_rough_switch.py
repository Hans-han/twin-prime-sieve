"""Independent small-grid rational calculation and numerical regressions."""
import unittest
from fractions import Fraction as Q

import rough_switch as rs


def reference(grid, parts):
    base = Q(3, 5)
    total = pieces = 0
    dx = Q(1, grid)
    for i in range(grid):
        t = i*dx
        if not Q(".10") <= t < Q(".18"):
            continue
        for j in range(i):
            u = j*dx
            if not Q(".08") <= u < Q(".15"):
                continue
            v = t+u
            level = min((1+v)/2, 1-3*(v+2*dx)/2)
            if level <= base:
                continue
            assert Q(1, 5) < v and v+2*dx < Q(4, 15)
            step = (level-base)/parts
            for k in range(parts):
                left = base+k*step-v
                right = left+step
                s = right/u
                if s > 4:
                    break
                w = max(Q(0), s-3)
                factor = 1+w*w/12-s*w*(2+w)/(2*(1+w)*(s-1))
                gain = 2*factor*(1/left-1/right)*dx*dx/((t+dx)*(u+dx))
                total += (gain*rs.SCALE)//1
                pieces += 1
    return Q(total, rs.SCALE), pieces


class RoughSwitchTest(unittest.TestCase):
    def test_integer_kernel(self):
        for grid, parts in [(100, 1), (200, 7), (300, 8)]:
            self.assertEqual(rs.gain(grid, parts), reference(grid, parts))

    def test_certificates(self):
        g, pieces, rows = rs.certify()
        self.assertEqual((g, pieces), (Q(".011201450425071"), 194280))
        self.assertLess(Q(10, 3)-g, rs.KAPPA)
        self.assertEqual([lo*10**9//1 for _, lo, _ in rows],
                         [283185893, 1377956, 93791, 178344, 4599])
        for _, lo, goal in rows:
            self.assertGreater(lo, Q(goal))

    def test_endpoint(self):
        self.assertEqual(rs.loss(Q(".29"), Q(".29")), 0)
        self.assertEqual(rs.log_bounds(Q(1)), (0, 0))


if __name__ == "__main__":
    unittest.main()
