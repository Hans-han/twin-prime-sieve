"""Build the 37-axis endpoint band matrices from the same pinned witness.
Python 3.9+. The helper executable is built from bands37.cpp.
"""
import argparse
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
import subprocess

import profile37 as p
from li_margin import log_up

CUT = [0, 1, 3, 5, 8, 11, 16, 22, 30, 40, 54, 72, 95, 125, 165, 220, 290, 390, 520, 1422]


def inputs(raw,revised=True):
    if hashlib.sha256(raw).hexdigest()!=p.DIGEST:
        raise ValueError("unexpected witness")
    w=json.loads(raw)
    basis=[p.Box.of(a,w['scale']) for a in w['p0'][0]]
    theta=[p.Box.of(a,w['scale']) for a in zip(*w['theta'])]
    from tail37 import reprice
    rates=p.prices(reprice(w) if revised else w)
    prices=p.price_weights(rates,True)
    mark=[]
    for y in range(p.N):
        length=(p.N-y)*p.H
        b=Q(".009")
        if length<=b:
            mark.append(0)
            continue
        mass=min(length-b,length*log_up(length/b)-length+b)
        factor=max(Q(1),-Q(rates[20*(y+36)],p.S))
        a=mass*factor**2*p.S
        mark.append(p.ceildiv(a.numerator,a.denominator))
    costs=[p.Box.of([1]*p.N)]
    for offset in (0,35):
        costs.append(p.Box([2*p.S*5000**2//(2500-i-offset)**2 for i in range(p.N)],1))
    return basis+theta+[p.cell_weights(),prices,p.Box(mark)]+costs


def encode(boxes,cut):
    n=cut[-1]
    lines=[str(n),str(len(cut)-1)," ".join(map(str,cut))]
    if len(boxes)!=24 or any(len(box.v)!=n for box in boxes):
        raise ValueError("invalid array shape")
    for box in boxes:
        for a in box.v:
            # The exact fraction may be smaller than the interval radius.
            x=float(Q(a,p.S))
            r=2*float(Q(box.e,p.S))+abs(x)*2**-48+1.e-280
            if Q(r)<abs(Q(x)-Q(a,p.S))+Q(box.e,p.S):
                raise ArithmeticError("failed to enclose input")
            lines.append(f"{x:.17e} {r:.17e}")
    return "\n".join(lines)+"\n"


def triangle(n):
    return [(i,j) for i in range(n) for j in range(i+1)]


def parse(text,cut):
    # D and H are per ordered cell, E per erased endpoint. Q, L and U
    # act on the sums of coefficients with the same unordered pair.
    g=len(cut)-1
    data=iter(text.splitlines())
    unit=10**19
    def take(scale):
        x,r=map(lambda t:Q(float.fromhex(t)),next(data).split())
        if r<0:
            raise ArithmeticError("negative radius")
        return [int((x-r)*unit*scale//1),-int(-(x+r)*unit*scale//1)]
    out={"unit":unit,"cut":cut,"D":[],"H":[],"E":[],"R":[],"Q":[],"L":[],"U":[]}
    for a in range(g):
        for b in range(a+1):
            out["D"].append(take(Q(1,37)))
            out["H"].append(take(35*p.H/37))
        for k in ("E","R"):
            out[k].append([])
        for _ in triangle(g):
            for k in ("E","R"):
                out[k][-1].append(take(p.H/37))
    for _ in triangle(g*(g+1)//2):
        for k in ("Q","L","U"):
            out[k].append(take(p.H**2/37))
    if next(data,None) is not None:
        raise ValueError("excess output")
    return out


def build(exe,boxes,cut):
    proc=subprocess.run([str(exe)],input=encode(boxes,cut),check=True,
                        capture_output=True,text=True)
    return parse(proc.stdout,cut)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("witness",type=Path)
    ap.add_argument("executable",type=Path)
    args=ap.parse_args()
    ans=build(args.executable.resolve(),inputs(args.witness.read_bytes()),CUT)
    ans["sha256"]=p.DIGEST
    print(json.dumps(ans,separators=(",",":")))
