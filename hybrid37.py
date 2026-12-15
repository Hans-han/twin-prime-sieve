"""Rigorous constants for a mixed arithmetic upper bound on the endpoint pair.

Requires the pinned Li witness for the symmetric profile. Pass an optional
bands37 executable to check the asymmetric profile.
"""
import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import profile37 as p
from endpoint37 import roots
from li_margin import GATES,TICK,check,log_up
from bands37 import CUT,build,inputs
from spectrum37 import matrices,score

A=Q(sum(i for _,_,i,_,_ in GATES),TICK)
S=Q(".2916")
ERROR=Q(".000198321")
MIX=Q(107,250)
SUBDIV=40
PREC=10**26


def price_grid(q):
    """Upper price and price square on a mesh of 1/(5000*SUBDIV)."""
    # For q=u/v and T=n/d the denominator is
    # [u*(d/2-n)^2+2d*(v-u)*(d/4-n)_+]/(2 v d^2).
    check(0<q<=1,'mixture weight')
    u,v=q.numerator,q.denominator
    d=5000*SUBDIV
    price=[]
    num=2*v*d*d
    for n in range((p.N+35)*SUBDIV+1):
        den=u*(d//2-n)**2+2*d*(v-u)*max(0,d//4-n)
        price.append(p.ceildiv(PREC*num,den))
    return price


def weights(q):
    grid=price_grid(q)
    masses,den=p.masses(35,SUBDIV,True)
    def average(poly,scale):
        # Integer convolution returns all dot products with reversed masses.
        out=p.convolution(poly,masses[::-1],len(poly))
        indices=[(i+35)*SUBDIV for i in range(p.N)]
        return p.Box([p.ceildiv(p.S*out[j],den*scale) for j in indices])
    return average(grid,PREC),average([z*z for z in grid],PREC**2)


def totals(payload):
    check(sha256(payload).hexdigest()==p.DIGEST,"unexpected input")
    w=json.loads(payload)
    basis=[p.Box.of(v,w['scale']) for v in w['p0'][0]]
    theta=[p.Box.of(v,w['scale']) for v in zip(*w['theta'])]
    mass=p.cell_weights()
    one=p.erase(basis,mass,theta,36)
    two=p.erase(basis,mass,one,35)
    return p.grams(basis,mass,{35:two})[35]


def erasure_check():
    upper=A
    for d in (37,36):
        upper*=p.H*(p.N+Q(d-1,2))*log_up(d)/(d-1)
    check(upper<ERROR**2,"gated erasure bound")


def charge(t,u,q=MIX):
    erasure_check()
    return t+2*ERROR*roots(u)[1]+2*ERROR**2/(q*(Q(1,2)-S)**2)


def symmetric(payload):
    z=totals(payload)
    def value(v,side=1):
        return z.prod(v).total(35*p.H**2/37)[side]
    wt,ws=weights(MIX)
    t,u=value(wt),value(ws)
    upper=charge(t,u)
    ref=json.loads(Path(__file__).with_name('profile37.json').read_text())
    check(ref["witness_sha256"]==p.DIGEST,"ordinary reference")
    lower=Q(ref["intervals"]["ordinary"][0],ref["scale"])-A
    check(lower>0,'positive denominator')
    # Conditional on the cell, at least 34 slots have uniform offsets.
    # Jensen applied to the increasing convex price gives a lower bound.
    triangle=p.Box([2*p.S*5000**2//(2500-y-17)**2 for y in range(p.N)])
    _,square=weights(Q(1))
    floor=value(triangle,0)-2*ERROR*roots(value(square))[1]
    return dict(hybrid_t=t,hybrid_u=u,hybrid_cost=upper,
                ordinary_lower=lower,probability_upper=upper/lower,
                triangle_floor=floor)


def asymmetric(payload,exe):
    d=inputs(payload)
    d[22],d[23]=weights(MIX)
    r=build(exe,d,CUT)
    a=matrices(r)
    trials=json.loads(Path(__file__).with_name("trials37.json").read_text())
    check(all(0<=z<=10**9 for z in trials['gated']), 'multiplier range')
    v=score(a,trials["gated"])
    unit=10**18*r["unit"]
    t=Q(v["L"][1],unit)
    u=Q(v["U"][1],unit)
    lower=Q(v["D"][0],unit)-A
    check(lower>0,'positive denominator')
    upper=charge(t,u)
    return dict(hybrid_t=t,hybrid_u=u,hybrid_cost=upper,
                ordinary_lower=lower,probability_upper=upper/lower)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("witness",type=Path)
    cli.add_argument("executable",type=Path,nargs="?")
    args=cli.parse_args()
    raw=args.witness.read_bytes()
    print('Symmetric', {k:float(v) for k,v in symmetric(raw).items()},flush=True)
    if args.executable:
        print('Asymmetric', {k:float(v) for k,v in asymmetric(raw,args.executable.resolve()).items()})
