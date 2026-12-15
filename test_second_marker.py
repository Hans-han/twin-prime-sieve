import unittest
from fractions import Fraction as Q
from second_marker import certify, gain


class SecondMarkerTest(unittest.TestCase):
    def test_certificate(self):
        saving, pieces, bounds = certify()
        self.assertEqual(pieces, 449884)
        self.assertEqual(saving, Q(".056695348514588"))
        self.assertEqual([lo*10**9//1 for _, lo in bounds],
                         [339881241, 2081754, 487671])

    def test_coarse(self):
        g = 700
        total = count = 0
        for i in range(70, 140):
            for j in range(49, min(i, 105)):
                a = Q(i+j, g)
                b = a+Q(2, g)
                if b >= Q(2, 7):
                    continue
                V = max(Q(4, 7), (1+Q(i+1, g))/2, b+2*Q(j+1, g))
                W = min((1+a)/2, 1-3*b/2)
                if W <= V:
                    continue
                s = (W-a)/Q(j, g)
                if s > Q(9, 2):
                    continue
                z = (s-2)/s
                c = s/(s-1)-2*z-2*z**3/(3*(1-z*z))-max(Q(0), s-4)**3/36
                delta = 2*c*(1/(V-a)-1/(W-a))/((i+1)*(j+1))
                total += (delta*10**15)//1
                count += 1
        self.assertEqual(gain(g, 1), (Q(total, 10**15), count))


if __name__ == "__main__":
    unittest.main()
