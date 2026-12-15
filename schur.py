"""Rational witness for the abstract two-scale counterexample in schur.md."""
from fractions import Fraction as Q


def example():
    a, b = Q(1, 256), Q(1, 4)
    c = a/2
    steps = [(c/2**(j+1), c/2**j) for j in range(4)]
    # The profile is F=R(x+y)*(u(x)+u(y)-2*m), with integral zero.
    # R(t)=64*1(t<=a)+3*1(t<=b). Each u step has integral 1.
    assert 64*a + 3*b == 1
    area = (64*a*a + 3*b*b)/2
    first = 4 - 67*sum((l+r)/2 for l,r in steps)
    m = first/area

    def primitive(t):
        return sum(max(0,min(t,r)-l)/(r-l) for l,r in steps)

    # Integrate a linear polynomial on each interval with Simpson's rule.
    # The squared trace is quadratic and the same rule is exact there too.
    edges = {t for step in steps for t in step} | {Q(0)}
    knots = sorted(edges | {a-x for x in edges} | {b-x for x in edges})
    trace = mass = deficit = hit = Q(0)
    for left,right in zip(knots,knots[1:]):
        mid = (left+right)/2
        u = sum(1/(r-l) for l,r in steps if l < mid < r)
        v = u-2*m
        for x,w in ((left,1),(mid,4),(right,1)):
            dx = w*(right-left)/6

            def row(power):
                h,k = 67**power-3**power, 3**power
                s = h*max(a-x,0)+k*(b-x)
                z = h*primitive(a-x)+k*primitive(b-x)
                # For the square, integrate u(y)^2 by switching x and y.
                return s*v+z, s*(v*v+u*u)+2*v*z

            g,square = row(1)
            trace += dx*g
            hit += 2*dx*g*g
            deficit += dx*square
            mass += dx*row(2)[1]
    assert trace == 0 and mass > 0
    gain = (hit-deficit)/mass
    assert gain > Q(1,1000)
    return gain


if __name__ == "__main__":
    gain = example()
    print("Exact abstract two-endpoint score gain:", gain)
    print("Decimal display:", float(gain))
