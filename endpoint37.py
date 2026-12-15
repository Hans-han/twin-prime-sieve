"""Consequences of the saved intervals. No prime-pair estimate is assumed true."""
import json
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path
from li_margin import GATES, HASH, BASE40, BASE_FULL, DEN, TICK, check, log_up


def roots(v):
    """Two-sided square-root bounds with 21 decimal places."""
    a = 10**21
    n = isqrt(v.numerator*a*a//v.denominator)
    return Q(n,a),Q(n+1,a)


def check_endpoints():
    raw = json.loads(Path(__file__).with_name("profile37.json").read_text())
    check(raw["witness_sha256"]==HASH and raw["scale"]==10**18,"input data")
    v = {k: (Q(a,raw["scale"]),Q(b,raw["scale"]))
         for k,(a,b) in raw["intervals"].items()}
    check(v["ordinary"][1]<=Q(DEN,TICK),"denominator")
    check(v["paper_grid"][0]>=Q(BASE40,TICK),"paper base")
    check(v["continuous_offsets"][0]>=Q(BASE_FULL,TICK),"fine base")
    surplus = Q(1115068407,TICK)
    A = Q(sum(row[2] for row in GATES),TICK)
    check(A == Q(".000046189832"),"deletion bound")
    S = Q(".2916")
    er = Q(".000200835")
    check(S*S*A*log_up(37)*log_up(36)<er*er*36*35,"two erasures")
    amin = roots(v["ungated_pair"][0])[0]-er
    amax = roots(v["ungated_pair"][1])[1]+er
    qmin,qmax = Q(".000732971"),Q(".000754882")
    check(amin>0 and amin*amin>qmin and amax*amax<qmax,"gated trace")
    check(Q("1.477")*qmax<Q(1115068407,DEN),"sufficient factor")
    cmin = roots(v["cost_left"][0])[0]-roots(Q(2))[1]*er/(Q(1,2)-S)
    check(cmin>0 and cmin*cmin>Q(".013099")>Q("11.74")*surplus,"cost")
    check(2*qmin>surplus,"even a radius of one")
    check(v["dual_20"][0]>Q(".0788414551799727"),"dual integral")
    shift = roots(v["dual_20"][0]-20*surplus)[0]-roots(A)[1]
    check(shift>Q(".2309"),"displacement")
    return qmin,qmax,cmin*cmin,shift


if __name__ == "__main__":
    lower,upper,cost,distance = check_endpoints()
    print("Gated two-axis integral between",lower,"and",upper)
    print("Triangle cost exceeds",float(cost),"   distance exceeds",float(distance))
    print("The actual weighted endpoint probability remains unknown.")
