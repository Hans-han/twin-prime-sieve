"""Integer checks for 361 endpoint cells, including the gated trial."""
from fractions import Fraction as Q
from pathlib import Path
import argparse
import json

from bands37 import CUT, triangle
from spectrum37 import matrices, idx, score, certify
from profile37 import DIGEST
from endpoint37 import roots
from li_margin import GATES, check, TICK
from lower37 import COST
from tail37 import INTERVALS


def trial_values(r,a,v):
    unit=r['unit']*10**18
    check(len(v)==len(a["D"]) and all(type(i)==int for i in v),"trial")
    vals=score(a,v)
    return {k:tuple(Q(n,unit) for n in pair) for k,pair in vals.items()}


def discrepancy(r,x,t):
    n=len(CUT)-1
    check(len(t)==n and all(0<=u<=10**9 for u in x+t),"multipliers")
    total=0
    deviation=0
    for b in range(n):
        d=[x[idx(b,i)]-t[b] for i in range(n)]
        deviation=max(deviation,max(map(abs,d)))
        for i,j in triangle(n):
            u,v=r["R"][b][idx(i,j)]
            coef=d[i]*d[j]*(1 if i==j else 2)
            total+=max(coef*u,coef*v)
    R=Q(2*total,r["unit"]*10**18)
    check(R>=0,"negative squared norm")
    return R,Q(deviation,10**9)


def gate_bounds(r,x,t):
    R,e=discrepancy(r,x,t)
    A=Q(sum(i for d,m,i,j,k in GATES),TICK)
    J=Q(sum(j for d,m,i,j,k in GATES),TICK)
    M=Q(sum(m*i for d,m,i,j,k in GATES),TICK)
    freq=Q(2,37)
    bad=freq*Q("1.068832")*A*e*e
    extra_j=bad+2*roots(freq*J*bad)[1]
    extra_k=2*roots(freq*M*R)[1]
    check(COST==328560,"lower charge")
    return extra_j,extra_k,Q(253078316+220831+COST,TICK)+extra_j+extra_k


def certify_all(r):
    check(r["sha256"]==DIGEST and r["cut"]==CUT and r["unit"]==10**19,"source")
    trials=json.loads(Path(__file__).with_name("trials37.json").read_text())
    a=matrices(r)
    odd=matrices(r,-1)
    orig=trial_values(r,a,[10**9]*len(a["D"]))
    base=json.loads(Path(__file__).with_name("profile37.json").read_text())
    for key,source in [("D","ordinary"),("Q","ungated_pair"),
                       ("L","cost_left"),("U","cost_right"),("S",None)]:
        lo,hi=INTERVALS["continuous"] if not source else base["intervals"][source]
        check(orig[key][0]<=Q(lo,10**18)<=Q(hi,10**18)<=orig[key][1],key)
    for b in (a,odd):
        certify(b,Q(".996816"),Q(1),"L")
        certify(b,Q(1),Q("3.012"),"Q")
    tri=trial_values(r,a,trials["triangle"])
    net=(tri["S"][0]-tri["U"][1])/tri["D"][1]
    check(net>Q(".996749"),"triangle lower")
    rate=trial_values(r,a,trials["rate"])
    test=(rate["S"][0]-rate["D"][1])/rate["Q"][1]
    check(test>Q("3.010"),"rate lower")
    x=trials["gated"]
    j,k,cost=gate_bounds(r,x,trials["anchor"])
    v=trial_values(r,a,x)
    gain=v["S"][0]-v["D"][1]-cost
    trace=(roots(v["Q"][1])[1]+Q(".000200835"))**2
    check(Q(".88")<v["D"][0]<=v["D"][1]<Q(".8834781") and gain>Q("2.317")*trace,"gated certificate")
    check(j<Q(".000001201") and k<Q(".000005620") and
          cost<Q(".000260449") and trace<Q(".00048164") and
          v["S"][0]-v["D"][1]>Q(".001376698") and gain>Q(".00111625"),
          "published bands")
    check(gain>Q(".001263")*v["D"][1],"probability")
    return {"trial_net":net,"trial_rate":test,"J_extra":j,"K_extra":k,
            "cost":cost,"gain":gain,"trace_upper":trace,"ratio":gain/trace,
            "mass_upper":v["D"][1],"probability_cut":gain/v["D"][1],
            "base_surplus":v["S"][0]-v["D"][1],"ungated_trace":v["Q"][1]}


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("matrix",type=Path)
    for name,n in certify_all(json.loads(ap.parse_args().matrix.read_text())).items():
        print(name,float(n))
