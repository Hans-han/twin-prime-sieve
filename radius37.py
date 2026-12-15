"""Integer tests for variable two-endpoint triangle prices.

Uses the 19-band engine in bands37.cpp. Each call repurposes its three
pair matrix slots ('Q','L','U') to evaluate three separate layer prices.
"""
from pathlib import Path
from fractions import Fraction as Q
import argparse
import json

from endpoint37 import roots
from bands37 import inputs,CUT,build
import profile37 as p
import spectrum37 as sp
from verify_bands37 import gate_bounds
from li_margin import check,TICK
from lower37 import COST

BOX=10**9
UNIT=10**19
C=Q(253078316+220831+COST,TICK)
S=Q(".2916")
EPS=Q(".000200835")
MARGIN=Q("0.00000008")


def price(b,lower):
    """Lower and upper estimates of conditional mean triangular cost."""
    check(b>S,"radius")
    vals=[]
    for y in range(p.N):
        if lower:
            den=b-p.H*(y+Q("17.4996"))
            g=2/den**2
        else:
            den=b-p.H*(y+Q("17.5"))
            end=b-p.H*(y+35)
            g=2/den**2+35*p.H**2/(2*end**4)
        vals.append(int(p.S*g))
    return p.Box(vals,1)


def build_forms(exe,raw,values):
    check(len(values)==3,"three matrices per contraction")
    u=inputs(raw)
    u[-3:]=[price(Q(b),lower) for b,lower in values]
    r=build(exe,u,CUT)
    check(r['unit']==UNIT,"matrix scale")
    return r


def quadratic(a,x,k):
    check(len(x)==len(a['D']) and all(type(v)==int for v in x),"trial")
    h=sp.score(a,x)
    def bounds(key):
        return tuple(Q(v,UNIT*BOX**2) for v in h[key])
    return bounds("S")[0]-bounds("D")[1],bounds(k)


def dominate(m,r,u,cap):
    """Enclose the matrix below by subtracting row radii and rounding."""
    n=len(m)
    for i in range(n):
        for j in range(i+1):
            m[i][j]+=u[i]*u[j]//cap
        m[i][i]-=r[i]+n
    for i in range(n):
        d=m[i][i]
        check(d>0,"rank-one pivot")
        for j in range(i+1,n):
            for l in range(i+1,j+1):
                m[j][l]-=m[i][l]*m[j][i]//d
            m[j][j]-=n-i-1


def rank_one(a,key,x,b,sigma,alpha):
    """A sufficient obstruction to the constant-charge gate test."""
    a=a.copy()
    # Round the scaled lower cost matrix independently outwards.
    a[key]=[[[int(sigma*u//1),-int(-sigma*v//1)] for u,v in row]
            for row in a[key]]
    # In units of 2*UNIT, m is the midpoint of I+sigma*L-S.
    m,r=sp.combine(a,Q(1),Q(1),key)
    u=[-sum(t*v for t,v in zip(row,x)) for row in m]
    cap=sum(t*v for t,v in zip(u,x))-2*UNIT*BOX**2*MARGIN
    check(cap>0,"rank-one denominator")
    dominate(m,r,u,cap)
    # Decompose u as u-alpha*L*x plus alpha*L*x, L already scaled.
    t=Q(0)
    pmax=0
    for i,row in enumerate(a[key]):
        lo=sum(min(l*v,h*v) for (l,h),v in zip(row,x))
        hi=sum(max(l*v,h*v) for (l,h),v in zip(row,x))
        pmax+=sum(max(abs(l),abs(h)) for l,h in row)
        t+=max(abs(u[i]-2*alpha*lo),abs(u[i]-2*alpha*hi))
    d=t/(2*UNIT*BOX)
    kap=cap/(2*UNIT*BOX**2)
    e=roots(2*sigma)[0]*EPS/(b-S)
    pmax=roots(Q(pmax,UNIT))[1]
    amax=alpha*roots(quadratic(a,x,key)[1][1])[1]

    def gap(v):
        return C+e**2+2*e*v-(d+amax*v)**2/kap

    out=min(gap(Q(0)),gap(pmax))
    check(out>0,"rank-one endpoint tests")
    return out


def gated_trial(r,a,key,trial,b,sigma):
    x,t=trial
    gain,(_,cost)=quadratic(a,x,key)
    c=gate_bounds(r,x,t)[-1]
    e=roots(Q(2))[1]*EPS/(b-S)
    margin=gain-c-sigma*(roots(cost)[1]+e)**2
    check(margin>0,"gated trial")
    return margin


def verify(exe,payload):
    v=json.loads(Path(__file__).with_name("radius37.json").read_text())
    # Density, Lipschitz constant and at most one nonuniform coordinate.
    check(2*749>1421 and 2*1422<2*1499,"cell ranges")
    check(Q(1)+Q(7,10)+Q(7,10)**2/2+Q(7,10)**3/6>2,"log two")
    check((p.H/Q(".1499"))/(12*Q(".3"))<Q(".0004"),"mean deviation")
    out={}
    r=build_forms(exe,payload,[(".98560",True),(".98569",False),("1.096",True)])
    a=sp.matrices(r)
    odd=sp.matrices(r,-1)
    # The alternating sector has zero pair trace in every form.
    sp.certify(odd,Q(1),Q(0),"Q")
    sp.certify(a,Q(1),Q(1),"Q")
    gain,(_,cost)=quadratic(a,v["radius"],"L")
    out["radius_trial"]=gain-cost
    out["radius_dual"]=rank_one(a,"U",v["radius_dual"],Q("1.096"),Q(1),Q(".0106"))

    r=build_forms(exe,payload,[("1.100",False),(".5",True),(".5",False)])
    a=sp.matrices(r)
    out["radius_gated"]=gated_trial(r,a,"Q",v["radius_gated"],Q("1.100"),Q(1))
    sp.certify(a,Q(1),Q(".15963"),"L")
    gain,(_,cost)=quadratic(a,v["discount"],"U")
    out["discount_trial"]=gain-Q(".15960")*cost
    out["discount_dual"]=rank_one(a,"L",v["discount_dual"],Q(".5"),Q(".1231"),Q(".0147"))
    out["discount_gated"]=gated_trial(r,a,"U",v["discount_gated"],Q(".5"),Q(".1224"))
    check(min(out.values())>0,"strict gaps")
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness",type=Path)
    parser.add_argument("executable",type=Path)
    args=parser.parse_args()
    for k,v in verify(args.executable.resolve(),args.witness.read_bytes()).items():
        print(k,float(v))
