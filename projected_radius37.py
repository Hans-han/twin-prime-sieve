"""Replay the triangle tests with the layer-dependent projected Selberg rates."""
from fractions import Fraction as Q
from pathlib import Path
from radius37 import (S,EPS,BOX,UNIT,price,rank_one,quadratic,gated_trial)
import argparse
import json
import spectrum37 as sp
import profile37 as p
from bands37 import inputs,build,CUT
from endpoint37 import roots
from li_margin import check
from verify_bands37 import gate_bounds
import projected37 as proj


def projected_inputs(raw):
    u=inputs(raw)
    w=json.loads(raw)
    z=proj.rates(w)
    # Outer prices unchanged. The marked residual norm uses only the
    # negative part and the universal upper bound of one on positive prices.
    u[19]=p.price_weights(z,True)
    return u


def projected_forms(exe,u,values):
    check(len(values)==3,"three forms per call")
    u[-3:]=[price(Q(b),lower) for b,lower in values]
    r=build(exe,u,CUT)
    check(r['unit']==UNIT,"matrix scale")
    return r


def verify(exe,payload):
    v=json.loads(Path(__file__).with_suffix(".json").read_text())
    u=projected_inputs(payload)
    out={}
    r=projected_forms(exe,u,[(".91139",True),(".91148",False),("1.0054",True)])
    a=sp.matrices(r)
    odd=sp.matrices(r,-1)
    sp.certify(odd,Q(".9970588"),Q(0),"Q")
    sp.certify(a,Q(1),Q(1),"Q")
    gain,(_,cost)=quadratic(a,v["radius"],"L")
    out["radius_trial"]=gain-cost
    out["radius_dual"]=rank_one(a,"U",v["radius_dual"],Q("1.0054"),Q(1),Q(".0116"))

    r=projected_forms(exe,u,[("1.0083",False),(".5",True),(".5",False)])
    a=sp.matrices(r)
    out["radius_gated"]=gated_trial(r,a,"Q",v["radius_gated"],Q("1.0083"),Q(1))
    sp.certify(a,Q(1),Q(".19283"),"L")
    gain,(_,cost)=quadratic(a,v["discount"],"U")
    out["discount_trial"]=gain-Q(".19279")*cost
    out["discount_dual"]=rank_one(a,"L",v["discount_dual"],Q(".5"),Q(".1511"),Q(".0155"))
    out["discount_gated"]=gated_trial(r,a,"U",v["discount_gated"],Q(".5"),Q(".15018"))
    sp.certify(a,Q(".9970588"),Q(1),"L")
    raw=sp.score(a,v["full"])
    out["full_ratio_lower"]=Q(raw["S"][0]-raw["U"][1],raw["D"][1])
    check(out["full_ratio_lower"]>Q(".9970584"),"full price")

    # The trace price is constant one. Set b-s to an upper bound on sqrt(2)
    # in the rank-one checker so its norm correction rounds down to EPS.
    u[-3]=p.Box.of([1]*p.N)
    r=build(exe,u,CUT)
    a=sp.matrices(r)
    sp.certify(a,Q(1),Q("3.655"),"Q")
    gain,(_,cost)=quadratic(a,v["trace"],"Q")
    out["trace_trial"]=gain-Q("3.654")*cost
    out["trace_dual"]=rank_one(a,"Q",v["trace_dual"],S+roots(Q(2))[1],Q("2.88"),Q(".01"))
    x,t=v["trace_gated"]
    gain,(_,cost)=quadratic(a,x,"Q")
    net=gain-gate_bounds(r,x,t)[2]
    q=(roots(cost)[1]+EPS)**2
    lo,hi=sp.score(a,x)["D"]
    check(Q(lo,UNIT*BOX**2)>Q(".85"),"mass")
    out["trace_factor"]=net/q
    out["probability_cut"]=net/Q(hi,UNIT*BOX**2)
    check(out["trace_factor"]>Q("2.855") and out["probability_cut"]>Q(".001453"),"trace")
    # Check against the separately computed single-site contraction.
    ref=sp.score(a,[1]*len(a["D"]))["S"]
    base=1002029503365176314
    check(ref[0]<=10*base<10*(base+1)<=ref[1],"projected base")
    check(min(out.values())>0,"strict gaps")
    return out


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("witness",type=Path)
    parser.add_argument("executable",type=Path)
    args=parser.parse_args()
    for k,v in verify(args.executable.resolve(),args.witness.read_bytes()).items():
        print(k,float(v))
