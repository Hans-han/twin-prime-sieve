"""Check a short-fragment bound directly from the 37-shift Li profile."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, factorial, isqrt
from pathlib import Path
import sys

import profile37 as p
from li_margin import C, TICK, check, root_up

CAPS = [5028212276,90232008,1532411,25485,2537042]
COST = 328560
EXP_SCALE = 10**60
EXP_252 = 87946982652
PLATEAU = Q(71,125)
GRID = 100
KNEE = Q(377,2000)
FLAT = Q(893,12500)


def exp_minus(x):
    """Outward rational enclosure for exp(-x) with fixed-point squaring."""
    if x < 0:
        raise ValueError("positive exponent")
    if x > 110:
        return Q(0), Q(1,10**45)
    n = 80
    v = x / Q(2**n)
    low = int((1-v)*EXP_SCALE)
    high = ceil(EXP_SCALE/(1+v))
    for _ in range(n):
        low = low*low//EXP_SCALE
        high = p.ceildiv(high*high,EXP_SCALE)
    return Q(low,EXP_SCALE),Q(high,EXP_SCALE)


def constants():
    check(exp_minus(Q(110))[1] < Q(1,10**45),"exponential cutoff")
    check(exp_minus(Q(126,5))[0]*EXP_252 >= 1,"failure multiplier")
    check(PLATEAU*sum(PLATEAU**i/factorial(i) for i in range(8)) > 1,
          "Buchstab envelope")
    l,u = exp_minus(14*KNEE)
    check(Q(1,14) <= l <= u <= FLAT, "grouped tail knee")


def changes():
    """Jump list of the decreasing envelope to the right of one."""
    yield Q(1),Q(1)
    old = Q(1)
    for k in range(GRID+1,2*GRID):
        new = max(PLATEAU,Q(GRID,k))
        yield Q(k,GRID),new-old
        if new == PLATEAU:
            return
        old = new


JUMPS = list(changes())


def psi(x):
    if x <= 0:
        return Q(0),Q(0)
    l,u = exp_minus(14*x)
    return (1-u)/14,(1-l)/14


def primitive(x,grouped=False):
    """Enclose the integral from 0 to x in units of the fragment threshold."""
    if grouped:
        a,b = psi(min(x,KNEE))
        tail = FLAT*max(0,x-KNEE)
        return a+tail,b+tail
    lower,upper = psi(x)
    for z,diff in JUMPS:
        if z >= x:
            break
        y = x-z
        # For x >= 10, every y exceeds 110/14 so the whole
        # envelope is bounded by the constant tail slope plus a tiny error.
        a,b = psi(y)
        r,s = diff*(y-b)/14,diff*(y-a)/14
        lower += min(r,s)
        upper += max(r,s)
    return lower,upper


def weights(index):
    """One upper mass per physical cell, normalized by h."""
    b = Q(45)*(Q(5,6)**(index+1))
    grouped = index == 4
    out = []
    prev = Q(0)
    for i in range(1,p.N+1):
        if grouped and i-1 >= KNEE*b:
            u = FLAT
        elif not grouped and (i-1)/b >= 10:
            # Bound the density directly at x >= 10 using g(v) <=
            # PLATEAU + 1_{0 < v < 2} and the unmarked term.
            u = PLATEAU/14+Q(2,10**45)
        else:
            l,r = primitive(i/b,grouped)
            u = b*(r-prev)
            prev = l
        check(u>0, "cell upper mass")
        out.append(ceil(min(1,u)*p.S))
    return p.Box(out)


def sections(basis,mu,theta,d=36):
    """Squared section masses, with d penalized axes and one fixed cell."""
    one = [v.prod(mu).prod(basis[0]) for v in basis]
    powers = {0:p.Box([p.S]+[0]*(p.N-1)),1:one[0]}

    def power(k):
        if k not in powers:
            powers[k] = power(k//2).conv(power(k-k//2))
        return powers[k]

    left = [v.conv(power(d-1)).ratio(d) for v in one]
    result = p.Box([0]*p.N)
    base = basis[0]
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            same = u.prod(v).prod(mu).conv(one[0])
            diff = one[i].conv(one[j])
            both = (same+diff.ratio(d-1)).conv(power(d-2)).ratio(d)
            co = theta[i].prod(theta[j]).flip()

            def con(a):
                return a.conv(co).flip()

            entry = (u.prod(v).prod(con(power(d)))+u.prod(base).prod(con(left[j]))+
                     v.prod(base).prod(con(left[i]))+base.prod(base).prod(con(both)))
            result = result+entry.ratio(1 if i==j else 2)
    return result


def compute(payload):
    constants()
    check(sha256(payload).hexdigest()==p.DIGEST, "wrong witness")
    w = json.loads(payload)
    basis = [p.Box.of(v,w["scale"]) for v in w["p0"][0]]
    theta = [p.Box.of(v,w["scale"]) for v in zip(*w["theta"])]
    caps = []
    for i in range(5):
        v = sections(basis,weights(i),theta)
        check(min(v.v)+v.e >= 0, "squared section upper bounds")
        total = sum(isqrt(a+v.e)+1 for a in v.v)
        caps.append(ceil(10**24*p.H*EXP_252*total**2/p.S))
    return caps


def charge(caps):
    fail = Q(sum(caps[:4])+41*caps[4],10**24)
    rad = 4*Q("1.068832")*C*fail
    return ceil(TICK*fail+Q(root_up(TICK**4*rad),TICK))


if __name__=="__main__":
    caps = compute(Path(sys.argv[1]).read_bytes())
    check(caps == CAPS and charge(caps)==COST,"unexpected result")
    print("Failure mass caps in 1e-24 units",caps)
    print("Combined lower-gate cost in 1e-12 units",charge(caps))
