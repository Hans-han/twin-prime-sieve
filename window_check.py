"""Finite checks of interpolation weights against Poisson weights.

The analytic density proposes nodes in floating point. All comparisons of
the resulting Lagrange coefficients with theta**j/j! are exact integers.
"""
from math import acos, ceil, factorial, pi, prod, sin, sqrt


def nodes(theta, c):
    s = 1-c/sqrt(theta)
    if not (0 < s < 1):
        raise ValueError("Need 0 < c < sqrt(theta)")
    a, b = (1-sqrt(s))**2, (1+sqrt(s))**2

    def phase(z):
        return acos(min(1., max(-1., z)))

    def integral(v):
        if v <= a:
            return 0.
        if v >= b:
            return 2*s
        alpha = phase((1+s-v)/(2*sqrt(s)))
        f = (2/pi)*phase((1+v-s)/(2*sqrt(v)))
        return v*f + (2*s*alpha-2*sqrt(s)*sin(alpha))/pi

    result = []
    old = 0
    # CDF rounding is only a candidate search. The certificate needs
    # distinct positive nodes and the integer ratio bound below.
    for j in range(1, ceil(b*theta)+2):
        count = ceil(theta*integral((j+.5)/theta))
        if count == old+1:
            result.append(j)
        elif count != old:
            raise ArithmeticError("Recheck CDF rounding")
        old = count
    return tuple(result)


def check(theta, ts, scale=10**15):
    """Least integer k with all |ell_j| <= k/scale * theta**j/j!."""
    if type(theta) is not int or theta < 1 or type(scale) is not int or scale < 1:
        raise ValueError("theta and scale must be positive integers")
    if not ts or any(type(j) is not int or j < 1 for j in ts) or len(set(ts)) != len(ts):
        raise ValueError("Need distinct positive integer nodes")
    product = prod(ts)
    worst, index = -1, 0
    for j in ts:
        num = product*factorial(j)*scale
        den = j*theta**j*prod(abs(k-j) for k in ts if k != j)
        ratio = (num+den-1)//den
        if ratio > worst:
            worst, index = ratio, j
    return worst, index


if __name__ == "__main__":
    for theta in (100, 225, 400):
        for c in (4, 6):
            ts = nodes(theta, c)
            k, j = check(theta, ts)
            print(f"theta={theta}, C={c}, {len(ts)} nodes in [{ts[0]}, {ts[-1]}], "
                  f"max ratio rounded up to {k}/10^15 at j={j}")
