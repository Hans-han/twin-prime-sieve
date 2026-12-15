"""Exact arithmetic for the post-processing of the conditional Li 37-axis ledger.

Usage: python3 li_margin.py path/to/target168_rough_witness_2.json
The original analytic inputs and the I,J,K, tiny, numerator and denominator
certificates are hypotheses. This script checks the changed inequalities only.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path
import json
import sys

HASH = '238994f35bae9c1eafb4a3d1ec041b7515af8ead32f2bc5c60ec559a17cdeb87'
TICK = 10**12
DEN = 1000000000042
BASE40 = 1001043559689
BASE_FULL = 1001373198550
C = Q(996,208) + Q(4,89)
H = Q(1,5000)
# d, maximal repair multiplicity, I, J, K in row order. All three costs are upper bounds in ticks.
# PrimeGaps168/numerics/results/target168_helmcert_rational_{0,1,2,3}.json,
# field rounded_1e12. Rounding is outward, even when obtaining a credit.
GATES = (
    (235, 4, 30783605, 9901023, 44924221),
    (165, 6, 11010848, 3066722, 19812909),
    (90, 12, 2778400, 600084, 7524462),
    (45, 27, 1616979, 258039, 6106125),
)


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def root_up(x):
    q = isqrt(x.numerator // x.denominator)
    return q + int(q*q < x)


def log_up(x):
    """Exact upper bound via the atanh series after range reduction."""
    def part(u):
        z = (u-1)/(u+1)
        check(0 <= z <= Q(1,3), "range reduction")
        return 2*(sum(z**j/j for j in range(1,41,2)) + z**41/(41*(1-z*z)))
    x = Q(x)
    n = 0
    while x > 2:
        n += 1
        x /= 2
    return n*part(Q(2)) + part(x)


def lower_charge():
    lo, hi = Q(1,500), Q(14,500)
    # Each coordinate separately is linear-fractional.
    c1 = max((j*hi+(37-j)*lo)/((1+hi)**j*(1+lo)**(37-j)) for j in range(38))
    c2 = hi/((1+hi)*(1+lo)**36)
    check(c1<Q(".373") and c2<Q(".025348"), "product ratios")
    ins = H*1429*log_up(15)/14*max(c1,15*c2)
    check(ins < Q(".02102"), "lower-gate insertion")
    # The original 1e-18 cap includes the enlarged insertion factor .2916.
    fail = Q(15667425,10**18)*Q(".02102")/Q(".2916")
    u = Q(DEN,TICK)*37*H*1440*log_up(37)/36
    check(u < Q("1.068832"), "quadratic norm")
    # ceil(f + sqrt(rad)) in ticks. Give the root sub-tick precision.
    rad = 4*Q("1.068832")*C*fail
    cost = ceil(TICK*fail+Q(root_up(TICK**4*rad),TICK))
    check(cost==4830954,"lower charge")
    return cost


def gamma_caps(witness):
    raw = Path(witness).read_bytes()
    check(sha256(raw).hexdigest()==HASH, "wrong witness")
    p = json.loads(raw)['price']
    check(len(p)==1446 and min(p)>0 and all(u>=v for u,v in zip(p,p[1:])),
          "price order")
    caps = [Q(0), Q(0), Q(".000086171355"), Q(".003970069132")]
    for y in range(1422):
        j = 20*(y+36)
        if j <= 26248:
            continue
        price = C*2**28/p[(j-26249)//2]
        length = (1422-y)*H
        check(length < Q(".1499"), "mass exceeds cap")
        for (d, *_), g in zip(GATES, caps):
            cut = d*H
            if length > cut:
                mass = length*log_up(length/cut)-length+cut
                check(0 < mass*price <= g, "negative price")
    return caps


def upper_charge(witness):
    gamma = gamma_caps(witness)
    linear = 0
    neg = []
    for (d,m,i,j,k),g,cap in zip(GATES,gamma,[178000,191900,212900,235400]):
        check(m==min(1421//d,1+cap//(200*d)) and m*k>=i, "multiplicity or monotonicity")
        linear += j + root_up(4*m*i*k) - i
        if g > 0:
            neg.append(m*i*g)
    u, v = neg
    # (sqrt(u)+sqrt(v))^2, both inputs in ticks.
    cross = ceil(u+v+Q(root_up(4*u*v*TICK**2),TICK))
    check((linear,cross)==(253078316,220831), "upper charges")
    return linear+cross


def margin_ticks(witness, numerator=BASE40):
    return numerator-DEN-upper_charge(witness)-lower_charge()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Pass the path to Li's original witness-2 JSON file.")
    path = sys.argv[1]
    for base in (BASE40,BASE_FULL):
        ticks = margin_ticks(path,base)
        print("assumed base",base,"surplus in 1e-12 units",ticks,
              "endpoint allowance in probability units",Q(ticks,DEN))
