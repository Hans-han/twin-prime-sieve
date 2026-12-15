"""Exact tests for the relative cost of the mixed endpoint bounds."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb, factorial
import json

from bands37 import CUT, build, inputs
from endpoint37 import roots
from li_margin import GATES, TICK, log_up, check
from lower37 import COST
from radius37 import dominate, MARGIN, UNIT, BOX
from verify_bands37 import discrepancy, trial_values
import spectrum37 as sp
import profile37 as p
import hybrid37 as hybrid
import adaptive37

GATE=GATES[:3]+((45,27,219676,31846,1429668),)
A=Q(sum(i for _,_,i,_,_ in GATE),TICK)
M=Q(sum(m*i for _,m,i,_,_ in GATE),TICK)
J=Q(sum(j for _,_,_,j,_ in GATE),TICK)
C=Q(227418627+42871+COST,TICK)
FREQ=Q(2,37)
N=len(CUT)-1
OUTER_Q=Q('.476')
INNER_Q=Q('.21')


def erasure_error():
    norm=A
    for d in (37,36):
        norm*=p.H*(p.N+Q(d-1,2))*log_up(d)/(d-1)
    return roots(norm)[1]


def singles(raw):
    v=inputs(raw)
    v[19]=p.price_weights(adaptive37.rates(json.loads(raw)),True)
    return v


def costs(r,x,t):
    check(len(x)==N*(N+1)//2 and len(t)==N and
          all(type(v) is int and 0<=v<=BOX for v in x+t),'bounded trial')
    R,e=discrepancy(r,x,t)
    bad=FREQ*Q("1.068832")*A*e*e
    return bad+2*roots(FREQ*J*bad)[1],2*roots(FREQ*M*R)[1]


def double_erase(data,x):
    """Erase both endpoint slots using a further cut on the second."""
    basis,theta,mu=data[:9],data[9:18],data[18]
    check(len(x)==N*(N+1)//2 and all(0<=v<=BOX for v in x),'multiplier')
    two=[p.Box([0]*p.N) for _ in basis]
    for b in range(N):
        factor=[x[sp.idx(b,j)] for j in range(N)
                for _ in range(CUT[j],CUT[j+1])]
        mix=mu.prod(p.Box.of(factor,BOX))
        band=p.Box([u if CUT[b]<=i<CUT[b+1] else 0 for i,u in enumerate(mu.v)],mu.e)
        one=p.erase(basis,mix,theta,36)
        both=p.erase(basis,band,one,35)
        two=[t+b for t,b in zip(two,both)]
    return two


def trial(r,a,entry):
    x,t=entry
    v=trial_values(r,a,x)
    j,k=costs(r,x,t)
    gain=v['S'][0]-v['D'][1]-C-j-k
    check(gain>0 and v['D'][0]>A,'positive surplus')
    return dict(J_extra=j,K_extra=k,surplus=gain,mass_lower=v['D'][0]-A,
                mass_upper=v['D'][1],sufficient=gain/v['D'][1])


def results(v,charge):
    return dict(**v,pair_charge=charge,probability=charge/v['mass_lower'],
                fraction=v['surplus']/charge,
                ratio=charge*v['mass_upper']/(v['mass_lower']*v['surplus']))


def tangent(q0,q,top,cap):
    """Affine lower prices using the 35 independent uniform moments."""
    vals=[]
    for y in range(p.N):
        t=5000*top-y
        if t<=0:
            a=Q(0)
        elif t>=35:
            a=t-Q(35,2)
        else:
            a=sum((-1)**j*comb(35,j)*(t-j)**36
                  for j in range(int(t)+1))/factorial(36)
        a=min(cap,(a+Q('.0004'))*p.H)
        b=Q((2*(2500-y)-35)**2*3+35,24*5000**2)+Q('.0002')*p.H
        den=a+(b-a)*q0
        slope=(a-b)/den**2
        vals.append(int(((1/den+(q-q0)*slope)*p.S)//1))
    return p.Box(vals)


def upper_test(a,key,x,sigma):
    """Rank-one proof of S-D-sigma L < C on the signed box."""
    z=a.copy()
    z[key]=[[[int(l*sigma//1),-int(-h*sigma//1)] for l,h in row] for row in a[key]]
    m,error=sp.combine(z,Q(1),Q(1),key)
    u=[-sum(t*v for t,v in zip(row,x)) for row in m]
    denom=sum(t*v for t,v in zip(u,x))-2*UNIT*BOX**2*MARGIN
    check(denom>0,"rank-one correction")
    dominate(m,error,u,denom)
    return C-Q(sum(map(abs,u))**2,denom*2*UNIT)


def ordinary_cost(data,two):
    trace=p.grams(data[:9],data[18],{35:two})[35]
    wt,ws=hybrid.weights(OUTER_Q)
    scale=35*p.H**2/37
    t=trace.prod(wt).total(scale)[1]
    u=trace.prod(ws).total(scale)[1]
    e=erasure_error()
    charge=t+2*e*roots(u)[1]+2*e**2/(OUTER_Q*(Q('.5')-hybrid.S)**2)
    return charge,trace.total(scale)


def verify(exe,raw):
    import innerpair37 as inner
    import tiltedpair37 as tilt
    v=json.loads(Path(__file__).with_suffix('.json').read_text())
    data=singles(raw)
    out={}
    check(A==inner.LOSS==Q('.000044792529') and COST==328560,'gate data')
    check(inner.ALPHA==Q('.26247') and inner.CAP==Q('.1499'),'inner range')
    check(inner.one_owner(json.loads(raw))>0,'inner test')
    check(Q(1)+sum(Q('.7')**i/factorial(i) for i in range(1,4))>2 and
          p.H/(12*Q('.1499')*Q('.3'))<Q('.0004'),'offset drift')
    check(2*749>1421 and 2*1422<2*1499,'offset regime')
    configs=[('',Q('.4765'),Q('.25'),Q('.25'),Q('.1726')),
             ('in',Q('.20'),inner.ALPHA,inner.CAP,Q('.205'))]
    for prefix,q0,top,cap,sigma in configs:
        data[-3:]=[tangent(q0,q,top,cap) for q in (Q(0),Q(1))]+[p.Box.of([1]*p.N)]
        r=build(exe,data,CUT)
        check(r['unit']==UNIT and r['cut']==CUT,'band model')
        a=sp.matrices(r)
        sp.certify(sp.matrices(r,-1),Q(1),Q(0),'U')
        qmax=Q(sum(max(abs(l),abs(h)) for row in a['U'] for l,h in row),UNIT)
        beta=sigma*(1+2*erasure_error()/roots(qmax)[1])
        label='inner_' if prefix else ''
        check(beta<(Q('.20794') if prefix else Q('.17508')),'uniform cap')
        out[label+'tangent_bound']=beta
        for key in ('Q','L'):
            vec=v[prefix+key]
            check(len(vec)==len(a['D']) and all(type(c)==int for c in vec),'dual vector')
            gap=upper_test(a,key,vec,beta)
            check(gap>Q('.0000005'),'rank-one gap')
            out[label+'dual_'+key]=gap
        entry=v[prefix+'trial']
        result=trial(r,a,entry)
        two=double_erase(data,entry[0])
        if prefix:
            detail=inner.evaluate(data[:9],two,INNER_Q,A)
            charge=detail['cost']
            saving=tilt.tighten(data[:9],two,INNER_Q,detail)
        else:
            charge,trace=ordinary_cost(data,two)
            saving=tilt.tighten(data[:9],two,OUTER_Q)
            enclosed=trial_values(r,a,entry[0])['U']
            check(enclosed[0]<=trace[0]<=trace[1]<=enclosed[1],'trace agreement')
        check(0<=saving<charge,'positive adjusted charge')
        out[label+'original_ratio']=results(result,charge)['ratio']
        out[label+'savings']=saving
        result=results(result,charge-saving)
        out.update({label+k:z for k,z in result.items()})
    return out


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness',type=Path)
    parser.add_argument('executable',type=Path)
    args=parser.parse_args()
    for key,val in verify(args.executable.resolve(),args.witness.read_bytes()).items():
        print(key,float(val))
