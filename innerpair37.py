"""Arithmetic endpoint bounds under Li's original inner prime discrepancy.

All calculations are integer or rational. A proof of applicability and exact
references for the analytic inputs are in innerpair37.md.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil
from pathlib import Path
import json
import sys

import profile37 as p
from profile37 import ceildiv, H, N, S
from hybrid37 import PREC, SUBDIV, S as SUPPORT
from endpoint37 import roots
from li_margin import check, log_up, GATES, TICK
from gatemass37 import ROWS, tilted
import lower37

ALPHA = Q(".26247")
CAP = Q(".1499")
MIX = Q(".18")
LOSS = Q(".000044792529")
REFERENCE = 35*H**2/37


def one_owner(w):
    """Strict sign of the profile on each required one-owner fibre."""
    values = w['p0'][0]
    check(min(values[0]) > 0 and len(values) == 9, "positive zeroth basis")
    h = values[0]
    count = 0
    for j in range(1186, 1313):
        for i in range(N-j):
            v = sum(t*(35*g[0]*h[j]*h[i]+g[j]*h[0]*h[i]+g[i]*h[0]*h[j])
                    for g,t in zip(values,w['theta'][i+j]))
            check(v < 0, "nonzero collapsed profile")
            count += 1
    return count


def prices(t,q):
    """Return geometric price and cost of discarding unit insertion mass."""
    u = min(CAP,max(0,ALPHA-t))
    v = 2/(q*(Q(1,2)-t)**2)
    k = 1/(1/v+(1-q)*u)
    return k,(1-q)*k*v,(1-q)*k*v*(k+v)


def base_weights(q):
    """Upper average of the base price and its square over 35 offsets."""
    check(0 < q <= 1, "invalid mixture")
    a,b = q.numerator,q.denominator
    d = 5000*SUBDIV
    check((d*ALPHA).denominator == (d*CAP).denominator == 1,"offset precision")
    top,cap = int(d*ALPHA), int(d*CAP)
    ratio = 2*b*d*d*PREC
    grid = [ceildiv(ratio, a*(d//2-i)**2+2*d*(b-a)*min(cap,max(0,top-i)))
            for i in range((N+35)*SUBDIV+1)]
    masses,den = p.masses(35,SUBDIV,True)

    def average(values,scale):
        z = p.convolution(values,masses[::-1],len(values))
        return p.Box([ceildiv(S*z[(i+35)*SUBDIV],den*scale) for i in range(N)])
    return average(grid,PREC),average([m*m for m in grid],PREC**2)


def gate_losses(basis,two):
    """Upper bound lost inserted length on each retained index layer."""
    total = p.Box([0]*N)
    for row in ROWS:
        mu,_,r = tilted(*row)
        # Truncate both arrays *before* convolving. This enforces
        # i <= floor(CAP/H) and i+y <= floor(ALPHA/H).
        f = p.Box([v if i <= CAP//H else 0 for i,v in enumerate(mu.v)])
        g = p.Box([v if i <= ALPHA//H else 0 for i,v in enumerate(r.v)])
        inserted = f.conv(g.flip()).flip()
        v = p.grams(basis,mu,{35:two})[35]
        total = total+v.prod(inserted)

    # When a lower gate fails on the retained slots, discard the whole
    # insertion. Its length is at most CAP.
    lower37.constants()
    fail = Q()
    for i,mult in enumerate([1,1,1,1,41]):
        v = p.grams(basis,lower37.weights(i),{35:two})[35]
        fail += v.total(REFERENCE*mult*lower37.EXP_252)[1]
    return total,fail


def evaluate(basis,two,q=MIX,lost=LOSS):
    """Use the erased 35-slot profile before all upper gates.

    Multipliers on the two erased cells must have absolute value <= 1.
    'lost' is a bound on the unweighted symmetric upper-gate deletion.
    The resulting 'cost' still needs division by the gated mass lower bound.
    """
    check(isinstance(q,Q) and 0 < q <= 1 and lost >= 0,"pair inputs")
    wt,ws = base_weights(q)
    z = p.grams(basis,p.cell_weights(),{35:two})[35]
    t = z.prod(wt).total(REFERENCE)[1]
    u = z.prod(ws).total(REFERENCE)[1]
    total,fail = gate_losses(basis,two)
    def penalty(i):
        prices_i = p.Box([ceil(S*prices((j+35)*H,q)[i]) for j in range(N)])
        return total.prod(prices_i).total(REFERENCE*H)[1]
    v = 2/(q*(Q(1,2)-SUPPORT)**2)
    gate1,gate2 = penalty(1),penalty(2)
    first = t+gate1+v*fail
    second = u+gate2+v**2*fail
    err2 = lost
    for d in (37,36):
        err2 *= H*(N+Q(d-1,2))*log_up(d)/(d-1)
    err = roots(err2)[1]
    cost = first+2*err*roots(second)[1]+err2*v
    return dict(cost=cost,first=first,second=second,upper_penalty=gate1,
                lower_penalty=v*fail,erasure=err,base=t,base_square=u,
                upper_square=gate2,failure=fail)


def symmetric(payload):
    check(sha256(payload).hexdigest()==p.DIGEST, "wrong witness")
    w = json.loads(payload)
    count = one_owner(w)
    basis = [p.Box.of(t,w['scale']) for t in w['p0'][0]]
    theta = [p.Box.of(t,w['scale']) for t in zip(*w['theta'])]
    m = p.cell_weights()
    one = p.erase(basis,m,theta,36)
    two = p.erase(basis,m,one,35)
    ans = evaluate(basis,two)
    ordinary = p.grams(basis,m,{37:theta})[37].total()[0]
    check(ordinary > LOSS, 'normalization')
    ans.update(count=count,denominator=ordinary-LOSS,
               probability=ans['cost']/(ordinary-LOSS))
    return ans


if __name__ == "__main__":
    out = symmetric(Path(sys.argv[1]).read_bytes())
    print("Strictly negative cells",out.pop("count"))
    for key,value in out.items():
        print(key,ceil(value*10**18),"at scale 1e-18, rounded up")
