"""Rational interval certificates for the ideal Poisson moment problem."""
from fractions import Fraction as Q
from math import factorial, prod

# Each bracket has width 10^-11. A polynomial's argument here is the mean.
BRACKETS = [
    ((1, 3, 4, 7, 8), "3.11713503528"),
    ((1, 3, 4, 6, 7, 11, 12), "4.14377088849"),
    ((1, 3, 4, 6, 7, 10, 11, 14, 15), "5.23807863117"),
]


def poisson_coefficients(values):
    """Coefficients of E[g(Y)] in lambda, from values at 0,...,deg(g)."""
    out = []
    while values:
        out.append(Q(values[0], factorial(len(out))))
        values = [b-a for a, b in zip(values, values[1:])]
    return out


def interval(coeff, a, b):
    if not 0 <= a <= b:
        raise ValueError("requires a nonnegative interval")
    lo = hi = Q(0)
    for i, c in enumerate(coeff):
        u, v = c*a**i, c*b**i
        lo += min(u, v)
        hi += max(u, v)
    return lo, hi


def certify(roots, lower):
    lo, hi = Q(lower), Q(lower)+Q(1, 10**11)
    degree = len(roots)
    if degree%2 == 0 or roots[0]!=1 or tuple(sorted(set(roots))) != roots:
        raise ValueError("expected odd degree, order and leading root 1")
    if any(b != a+1 for a, b in zip(roots[1::2], roots[2::2])):
        raise ValueError("unpaired roots")
    coeff = poisson_coefficients([prod(u-j for u in roots) for j in range(degree+1)])
    deriv = [i*coeff[i] for i in range(1, len(coeff))]
    if not (interval(coeff, lo, lo)[0] > 0 > interval(coeff, hi, hi)[1]
            and interval(deriv, lo, hi)[1] < 0):
        raise ValueError("root not certified")
    weights = []
    for u in roots:
        others = [v for v in roots if v != u]
        denom = prod(v-u for v in others)
        vals = [Q(prod(v-j for v in others), denom) for j in range(degree)]
        weights.append(poisson_coefficients(vals))
    # The Lagrange basis sums identically to 1.
    if [sum(col) for col in zip(*weights)] != [1]+[0]*(degree-1):
        raise ValueError("incorrect interpolation")
    smallest = min(interval(w, lo, hi)[0] for w in weights)
    if smallest <= 0:
        raise ValueError("positive weights not certified")
    return lo, hi, smallest


if __name__ == "__main__":
    for roots, lower in BRACKETS:
        lo, hi, smallest = certify(roots, lower)
        print(f"r={len(roots)}  [{float(lo):.11f}, {float(hi):.11f}]  "
              f"min weight > {int(smallest*10**7)/10**7:.7f}")
