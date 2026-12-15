"""Rational checks for projection.md, conditional on the papers' reported inputs."""
from fractions import Fraction as Q
from math import comb
from typing import NamedTuple


class Case(NamedTuple):
    label: str
    s: Q
    c: Q
    m: Q
    g: Q
    d: Q
    margin: Q
    L: Q
    z_floor: Q
    cost_floor: Q
    ratio_floor: Q
    distance_floor: Q


CASES = [
    Case("Song-Yue A", Q(".296"), Q(".1705"), Q(".25822"), Q("1.02563314160039855"),
         Q(1), Q(".00001798563341895"), Q("6.605"), Q(".06538"), Q(".00627098"),
         Q("348.66"), Q(".08844")),
    Case("Song-Yue B prime", Q(".296"), Q(".1705"), Q(".25822"), Q("1.02629533892624188"),
         Q(1), Q(".00043690624622275"), Q("6.605"), Q(".06543"), Q(".00628062"),
         Q("14.37"), Q(".06568")),
    Case("Li", Q(".2844"), Q(".1499"), Q(".23677"),
         Q("1.001043559689")-Q(".000390029886")-Q(15667425,10**18),
         Q("1.000000000042"), Q(".000596362134"), Q("6.519"), Q(".07229"),
         Q(".00635450"), Q("10.65"), Q(".06535")),
]


def log_bounds(x):
    """Enclose log x for rational x >= 1 via the series for twice atanh."""
    x = Q(x)
    if x < 1:
        raise ValueError("expected x >= 1")

    def small(y):
        z = (y-1)/(y+1)
        a = 2*sum(z**j/j for j in range(1, 40, 2))
        return a, a+2*z**41/(41*(1-z*z))

    power = 0
    while x > 2:
        x /= 2
        power += 1
    a, b = small(x)
    u, v = small(Q(2))
    return a+power*u, b+power*v


def check(case):
    """Return rational bounds used in the table, raising on any failed inequality."""
    k, eps = 37, Q(".00035")
    s, c, m, g, d, L = case.s, case.c, case.m, case.g, case.d, case.L
    if not c < s < 2*c or 2*s-c-s*log_bounds(s/c)[0] > m:
        raise ArithmeticError("one-coordinate mass cap")
    if log_bounds(1+m/eps)[1] > L:
        raise ArithmeticError("weighted Cauchy bound")
    u = g/(m*d)
    n = int(u)
    if not 3 <= n < k:
        raise ArithmeticError("interpolation range")
    b2 = comb(n, 2)+(u-n)*n
    b3 = comb(n, 3)+(u-n)*comb(n, 2)
    ratio = b3/b2
    v = comb(n, 2)-n*ratio
    for a in range(k+1):
        expr = comb(a, 3)-ratio*comb(a, 2)-v*(a-u)
        if expr < 0 or expr != (a-n)*(a-n-1)*(a+2*n-2-3*ratio)/6:
            raise ArithmeticError("cubic supporting inequality")
    B = n*m*g-comb(n+1, 2)*m*m*d
    z = max(Q(0), 3*m*ratio/L-(k-2)*eps)
    if B != b2*m*m*d or not case.z_floor < z < Q(1, 2):
        raise ArithmeticError("second moment or size bound")
    b = B/comb(k, 2)
    cost = 2*b/(Q(1, 2)-z)**2
    if cost <= case.cost_floor or cost/case.margin <= case.ratio_floor:
        raise ArithmeticError("cost or ratio")
    # sqrt(b) > distance_floor*m + sqrt(margin/8), without floating point.
    y = case.distance_floor*m
    u0 = b-y*y-case.margin/8
    if u0 <= 0 or u0*u0 <= 4*y*y*case.margin/8:
        raise ArithmeticError("distance floor")
    return n, z, cost, cost/case.margin


if __name__ == "__main__":
    for row in CASES:
        n, z, cost, multiple = check(row)
        print(f"{row.label}  n={n}  z={float(z):.10f}  "
              f"cost bound={float(cost):.10f}  ratio bound={float(multiple):.6f}")


def radius_checks():
    """Additional checks for the trace radius and fixed-support displacement."""
    for case, radius, move, total in [
        (CASES[1], Q("1.713"), Q(".09856"), Q(".296")),
        (CASES[2], Q("1.468"), Q(".09481"), Q(".2916")),
    ]:
        _, z, cost, _ = check(case)
        if cost*(Q(1,2)-z)**2 <= case.margin*(radius-z)**2:
            raise ArithmeticError("insufficient trace radius")
        y = 2*total*move
        lhs = case.cost_floor-y*y-case.margin
        if lhs <= 0 or lhs*lhs <= 4*y*y*case.margin:
            raise ArithmeticError("insufficient displacement")


if __name__ == "__main__":
    radius_checks()
