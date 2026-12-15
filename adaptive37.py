"""Rough projections adapted to the active prefix of outer layers.

Only auxiliary coefficients change. The projected price bound for outer
layers is retained exactly. All divisions use rational arithmetic.
"""
import hashlib
import json
from fractions import Fraction as Q
from functools import lru_cache
from math import ceil
from pathlib import Path
import sys

import profile37 as pr
from projected37 import S,T,C,EDGE,LAST,PRICE_SCALE,check,shared
from tail37 import reprice

WIDTH=LAST-EDGE
DEN=2**60
HEIGHTS=(524960,526000,527000,528000,529000,529680,530000,530350,530700,
        531000,531500,532000,532500,533000,534000,535000,536000,537000)
ROUGH=(0,19129,18329,17529,16723,16069,15909,15631,15347,15103,
       14669,14267,13885,13483,12675,11875,11079,10283)
LOGDEN=10**20


@lru_cache(None)
def log_bounds(x):
    """Outward log bounds for x >= 1 via a positive series and doubling."""
    check(x>=1,'log denominator')
    if x>2:
        l,u=log_bounds(x/2)
        p,q=log_bounds(Q(2))
        return l+p,u+q
    z=(x-1)/(x+1)
    t=sum(2*z**k/k for k in range(1,41,2))
    err=2*z**41/(41*(1-z*z))
    return Q(int(LOGDEN*t),LOGDEN),Q(ceil(LOGDEN*(t+err)),LOGDEN)


@lru_cache(None)
def cap(j,k,terminal=False):
    """Ceiling on the diagonal, units 1/PRICE_SCALE."""
    b=Q(ROUGH[k],10**5)
    R=Q(499999-10*j,10**6)
    s=Q(".237") if terminal else S
    d=R-s
    check(0<d<b and T<b<s<R<5*b/2,"range")
    lower,upper=log_bounds(s/b)
    small=2*s-b-s*upper
    high=2*s-b-s*lower
    h=2*R-b-R*log_bounds(R/b)[1]
    empty=shared(small,h-high)
    split=max(b,R-b)
    early=0
    if R>2*b:
        lo,hi=log_bounds(split/b)
        early=shared(b-d,d*(1-hi))*lo
    late=d*(s*log_bounds(s/split)[0]-d*log_bounds((R-split)/d)[1])/R
    check(min(early,late)>=0,"savings")
    fee=1/s-(empty+early+late)/s**2
    if not terminal:
        fee=Q(".996")*fee+Q(".004")/h
    out=ceil(fee*PRICE_SCALE)
    check(0<out<C*PRICE_SCALE,"projection cost")
    return out


def max_level(p):
    """Largest nonterminal rough row for prefix of length p+1."""
    return min(17,sum(h<10*(2*EDGE+1+p) for h in HEIGHTS))


@lru_cache(None)
def schedule(old):
    # Duration in units 1/DEN. Segments with the same largest activated
    # label are accumulated separately when summing inverse costs.
    total=[0]*18
    duration=[0]*WIDTH
    for p in reversed(range(WIDTH)):
        k=max_level(p)
        j=EDGE+1+p
        need=old[p//2]*DEN/(2**28*C)
        have=sum(Q(v*PRICE_SCALE,cap(j,a))
                 for a,v in enumerate(total) if v)
        add=max(0,ceil((need-have)*cap(j,k)/PRICE_SCALE))
        duration[p]=add
        total[k]+=add
        check(have+Q(add*PRICE_SCALE,cap(j,k))>=need,"coverage")
    for p in reversed(range(WIDTH-1)):
        duration[p]+=duration[p+1]
    return tuple(duration)


def rates(w):
    z=reprice(w)
    q=schedule(tuple(z['price']))
    costs=w['b']
    check(tuple(w['T'])==HEIGHTS and len(costs)==19 and costs==sorted(costs)
          and costs[0]==0 and costs[-1]==76300000,"section schedule")
    offsets=[(d//10-EDGE,v-u) for d,u,v in zip(HEIGHTS,costs,costs[1:])]
    den=DEN*10**8
    ticks=[]
    for i in range(EDGE+1):
        psi=sum(c*q[a-i] for a,c in offsets if a-i<WIDTH)
        at=HEIGHTS[-1]//10-EDGE-i
        if at<WIDTH:
            limit=cap(i,17,terminal=True)
            credit=Q(PRICE_SCALE,limit)-Q(".237")
            check(0<credit<Q(".763")-Q(costs[-2],10**8),"terminal fee")
            psi-=int(credit*10**8*q[at])
        ticks.append((pr.S*den)//(den+psi))
    ticks.extend(pr.prices(z)[EDGE+1:])
    check(all(a>=b for a,b in zip(ticks,ticks[1:])),"monotone")
    return ticks


def evaluate(payload):
    check(hashlib.sha256(payload).hexdigest()==pr.DIGEST,"wrong witness")
    w=json.loads(payload)
    basis=[pr.Box.of(v,w['scale']) for v in w["p0"][0]]
    t=[pr.Box.of(v,w['scale']) for v in zip(*w["theta"])]
    mu=pr.cell_weights()
    one=pr.erase(basis,mu,t,36)
    z=pr.grams(basis,mu,{36:one})[36]
    ticks=rates(w)
    return {key:pr.interval(z.prod(pr.price_weights(ticks,exact)).total(36*pr.H))
            for key,exact in [("grid40",False),("continuous",True)]}


def margins(file):
    import gatemass37 as g
    from lower37 import COST
    payload=file.read_bytes()
    raw=evaluate(payload)
    last=g.row(g.inputs(payload),g.ROWS[3],True)
    cost=g.lm.DEN+sum(g.upper(file,last))+COST
    return raw,{k:v[0]//10**6-cost for k,v in raw.items()}


if __name__=='__main__':
    print(margins(Path(sys.argv[1])))
