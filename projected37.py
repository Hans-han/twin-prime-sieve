"""Outer Selberg projections and a full-resolution auxiliary transfer.

Run with the original hash-pinned Li witness. Only the auxiliary certificates
are modified. The arithmetic mother and the rough labels are unchanged.
"""
import hashlib
import json
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil
from pathlib import Path
import sys

import li_margin as lm
from li_margin import C, check, log_up
from lower37 import COST
import profile37 as pr
from tail37 import reprice

B=Q(".1028")
S=Q(".208")
T=Q(".089")
EDGE=26248
LAST=29140
PRICE_SCALE=10**14


def a_lo(t):
    """Integral of 1-log_+(v/B) from v=0 to v=t, lower bound."""
    return t if t<=B else 2*t-B-t*log_up(t/B)


def log_lo(t):
    """Lower bound by truncation of the positive atanh series."""
    check(1<=t<=2,"lower-log domain")
    z=(t-1)/(t+1)
    return 2*sum(z**j/j for j in range(1,41,2))


def shared(u,v):
    check(min(u,v)>0,"positive fibre masses")
    return u*v/(u+v)


S_LO=a_lo(S)
S_HI=2*S-B-S*(log_lo(S/(2*B))+log_lo(Q(2)))


@lru_cache(None)
def cap(j):
    """Upper bound on the two-component diagonal cost, unit 1/PRICE_SCALE."""
    R=Q(499999-10*j,10**6)
    d=R-S
    check(0<d<B and T<B<S and 2*B<S<R and R<5*B/2,"support")
    h=a_lo(R)
    empty=shared(S_LO,h-S_HI)
    # One large prime in (B,R-B) and in [R-B,S].
    v=(R-B)/B
    early=shared(B-d,d*(1-log_up(v)))*log_lo(v)
    late=d*(S*log_lo(S/(R-B))-d*log_up(B/d))/R
    check(min(early,late)>0,"one-large savings")
    first=1/S-(empty+early+late)/S**2
    second=1/h
    fee=Q(".996")*first+Q(".004")*second
    upper=ceil(fee*PRICE_SCALE)
    check(0<upper<C*PRICE_SCALE,"strict cost reduction")
    return upper


def new_lengths(old):
    """Index p=0,...,2891 corresponds to the individual layer j=26249+p."""
    check(B<1-2*Q(".44858"),"rough support")
    q=[ceil(old[p//2]*cap(EDGE+1+p)/(PRICE_SCALE*C))
       for p in range(LAST-EDGE)]
    for p in reversed(range(len(q)-1)):
        q[p]=max(q[p],q[p+1])
    for p,t in enumerate(q):
        check(0<t<=old[p//2] and cap(EDGE+1+p)*old[p//2]<=t*PRICE_SCALE*C,
              "outer charge")
    return q


def rates(w):
    """Return prices rounded down at scale pr.S, preserving all outer prices."""
    z=reprice(w)
    old=z["price"]
    q=new_lengths(old)
    levels=z["T"]
    costs=z["b"]
    check(len(levels)==18 and min(levels)==20*EDGE and levels==sorted(levels)
          and all(d%10==0 for d in levels),"level grid")
    check(len(costs)==19 and costs==sorted(costs) and
          costs[0]==0 and costs[-1]==76300000,"error schedule")
    den=z["op"]*10**8
    bounds=[(d//10-EDGE,v-u) for d,u,v in zip(levels,costs,costs[1:])]
    ticks=[]
    for i in range(EDGE+1):
        psi=sum(c*q[a-i] for a,c in bounds if a-i<len(q))
        ticks.append((pr.S*den)//(den+psi))
    base=pr.prices(z)
    ticks.extend(base[EDGE+1:])
    check(all(u>=v for u,v in zip(ticks,ticks[1:])),"signed price order")
    check(all(u>=v for u,v in zip(ticks,base)),"price domination")
    return ticks


def evaluate(payload):
    check(hashlib.sha256(payload).hexdigest()==pr.DIGEST,"wrong witness")
    w=json.loads(payload)
    basis=[pr.Box.of(v,w["scale"]) for v in w["p0"][0]]
    t=[pr.Box.of(v,w["scale"]) for v in zip(*w["theta"])]
    mu=pr.cell_weights()
    one=pr.erase(basis,mu,t,36)
    z=pr.grams(basis,mu,{36:one})[36]
    ticks=rates(w)
    return {key:pr.interval(z.prod(pr.price_weights(ticks,exact)).total(36*pr.H))
            for key,exact in [("grid40",False),("continuous",True)]}


def margins(file):
    raw=evaluate(file.read_bytes())
    costs=lm.DEN+lm.upper_charge(file)+COST
    return raw,{k:v[0]//10**6-costs for k,v in raw.items()}


if __name__=="__main__":
    values,surplus=margins(Path(sys.argv[1]))
    print("Base intervals at scale 1e18",values)
    print("Net conditional surplus at scale 1e12",surplus)
