"""Exact constants and finite histogram operations for equilibrium.md."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, prod


def exp_bracket(x, degree=48):
    """Positive Taylor partial sum and geometric majorant of its tail."""
    x = F(x)
    if x < 0 or degree < 0 or x >= degree + 2:
        raise ValueError("Need 0 <= x < degree+2")
    term = total = F(1)
    for k in range(1, degree + 1):
        term *= x/k
        total += term
    return total, total + term*x/(degree+1)/(1-x/(degree+2))


def constants():
    """Enclose the unique solution and the parameters a,b,m for cap 2/3."""
    lo, hi = F("1.07456289995353"), F("1.07456289995354")

    def coth(t):
        return 1 + 2/(t-1)

    if not (coth(exp_bracket(2*lo)[0])-1/lo < F(1, 3)
            < coth(exp_bracket(2*hi)[1])-1/hi):
        raise ArithmeticError("L bracket failed")
    el, eh = exp_bracket(lo)[0], exp_bracket(hi)[1]
    dl, dh = 1/exp_bracket(hi/3)[1], 1/exp_bracket(lo/3)[0]
    ql, qh = (el-1)/(el+1), (eh-1)/(eh+1)
    bl, bh = 4*dl/(1-ql**2), 4*dh/(1-qh**2)
    return {"L": (lo, hi), "b": (bl, bh), "a": (bl*ql**2, bh*qh**2),
            "m": (dl*(el-1/el)/hi, dh*(eh-1/eh)/lo)}


def vandermonde(nodes):
    if not nodes or any(type(j) is not int or j < 1 for j in nodes):
        raise ValueError("Need positive integer nodes")
    if any(x >= y for x, y in zip(nodes, nodes[1:])):
        raise ValueError("Nodes must be strictly increasing")
    return prod(y-x for x, y in combinations(nodes, 2))


def interpolate(counts, nodes, target, change):
    """Add change at target, compensate on nodes. Reject fractional moves."""
    if target in nodes:
        raise ValueError("Target is a node")
    counts[target] += change
    for j in nodes:
        rest = [k for k in nodes if k != j]
        q, rem = divmod(change*prod(k-target for k in rest),
                        prod(k-j for k in rest))
        if rem:
            raise ArithmeticError("Fractional debit")
        counts[j] -= q


def transfer(counts, starts, target):
    """Implement Section 4 for given disjoint blocks and sufficient reserves."""
    if not starts or starts[0] < 2 or any(b-a < 3 for a, b in zip(starts, starts[1:])):
        raise ValueError("Blocks must start at least three apart")
    if any(type(v) is not int or v < 0 for v in [*counts, target]):
        raise ValueError("Need integer counts and target")
    h = list(counts)
    change = target-h[0]
    if not change:
        return h

    def heavy(t):
        return t + int(counts[t+1] > counts[t])

    donors = [heavy(t) for t in starts]
    if change > 0:
        nodes = [k for j in donors for k in (j, j+1)][:-1]
    else:
        nodes = [k for j in donors for k in (j-1, j)]
    degree = len(nodes)-1
    v = vandermonde(nodes)
    rem = (1 if change > 0 else -1)*(abs(change) % v)
    interpolate(h, nodes, 0, change-rem)
    if min(h) < 0:
        raise ValueError("Insufficient bulk donors")
    if rem:
        reserve = [heavy(2*i+1) for i in range(degree+1)]
        divisor = vandermonde(reserve)
        amount = ((2**(degree+1)*v + divisor-1)//divisor)*divisor
        for j in range(1, degree+2):
            if j not in reserve:
                interpolate(h, reserve, j, amount)
        for j in range(degree+2):
            h[j] += rem*(-1)**j*comb(degree+1, j)
    if min(h) < 0 or h[0] != target:
        raise ValueError("Insufficient integer reserves")
    return h


if __name__ == "__main__":
    for name, (a, b) in constants().items():
        print(name, "outward bounds at scale 10^14", int(a*10**14), int(b*10**14)+1)
