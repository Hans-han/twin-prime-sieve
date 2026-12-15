"""Exact verifier for rough_switch.md. No floating-point arithmetic."""
from fractions import Fraction as Q
from functools import lru_cache

from twin_cert import F, value


KAPPA = Q("3.32214")
SCALE = 10**15


@lru_cache(None)
def gain(grid=4000, parts=8):
    """Lower bound for the integrated two-marker saving by integer floors."""
    assert grid >= 100 and grid % 100 == 0 and parts >= 1
    total = pieces = 0
    base = 6*grid//5  # D=3/5 in units of 1/(2*grid).
    for i in range(grid//10, 18*grid//100):
        for j in range(8*grid//100, min(i, 15*grid//100)):
            p = i+j
            step = min(grid+p, 2*grid-3*(p+2)) - base
            if step <= 0:
                continue
            # New unit 1/(2*parts*grid). r is the upper residual
            # level in these units at the smallest marker sum v=p/grid.
            d = 2*parts*j
            for k in range(1, parts+1):
                r = parts*(base-2*p)+k*step
                if r > 4*d:
                    break
                num = 4*parts*grid*step
                den = (r-step)*r*(i+1)*(j+1)
                if r > 3*d:
                    z = r-3*d
                    num *= ((12*d*d+z*z)*(z+d)*(r-d)
                            - 6*d*r*z*(z+2*d))
                    den *= 12*d*d*(z+d)*(r-d)
                assert num > 0 and den > 0
                total += num*SCALE//den
                pieces += 1
    return Q(total, SCALE), pieces


def log_bounds(y, m=48):
    """Positive atanh series, geometric upper bound on the tail."""
    assert isinstance(y, Q) and y >= 1
    u = (y-1)/(y+1)
    terms = sum(2*u**j/j for j in range(1, 2*m, 2))
    tail = 2*u**(2*m+1)/((2*m+1)*(1-u*u))
    return terms, terms+tail


def loss(a, b):
    assert Q(".27") <= a <= b <= Q(".31")
    return KAPPA*log_bounds((1-a)*b/(a*(1-b)))[1]


def direct(a, b):
    """Dyadic coefficient in units Y. Does not use the ledger."""
    assert Q(".27") <= a < Q(2, 7)
    start = Q(7, 2)*log_bounds(Q(3))[0]
    cost1 = 4*log_bounds(Q(2))[1]
    cost2 = 2*log_bounds(3*a/(2-5*a))[1]
    triples = value(F, 1/a)[1]-1
    return start-cost1-cost2-KAPPA*triples-loss(a, b)


def conditional(b):
    """Global coefficient in units X, conditional on hypothesis R."""
    return Q(".0766")-loss(Q(".296"), b)


def certify():
    saving, pieces = gain()
    assert Q(10, 3)-saving < KAPPA
    rows = [
        ("dyadic .275", direct(Q(".275"), Q(".275")), ".28318"),
        ("dyadic .2925", direct(Q(".2805"), Q(".2925")), ".00137"),
        ("dyadic .29258", direct(Q(".2805"), Q(".29258")), ".00009"),
        ("assuming R .300816", conditional(Q(".300816")), ".000178"),
        ("assuming R .300827", conditional(Q(".300827")), ".000004"),
    ]
    for _, lower, target in rows:
        assert lower > Q(target)
    return saving, pieces, rows


if __name__ == "__main__":
    g, n, rows = certify()
    print("pieces", n, "gain >=", g, "kappa", KAPPA)
    for name, lo, _ in rows:
        print(name, "lower bound in billionths", (10**9*lo)//1)
