"""Pair charge with a separate first-failure bound on the cross term."""
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil
from pathlib import Path
import json
import sys

import profile37 as p
from profile37 import H, S, N
from endpoint37 import roots
import hybrid37 as bv
import innerpair37 as lp
from gatemass37 import ROWS, tilted
from li_margin import GATES, TICK, check, log_up

CAPS = [x[2] for x in GATES[:3]]+[219676]


def erasure():
    err = lp.LOSS
    for d in (37,36):
        err *= H*(N+Q(d-1,2))*log_up(d)/(d-1)
    return roots(err)[1]


def charges(basis,two):
    """Four squared traces with two tilted endpoint inserts."""
    ans = []
    for (d,m,rate),cap in zip(ROWS,CAPS):
        mu,marked,r = tilted(d,m,rate)
        v = p.grams(basis,mu,{35:two})[35]
        # At least one marked endpoint. Two marked endpoints may be counted twice.
        insert = mu.conv(marked).ratio(2).conv(r.flip()).flip()
        mark_cap = min((N-1)//d, 2+(m+1)//d)
        fraction = 1-Q((37-mark_cap)*(36-mark_cap),37*36)
        ans.append((Q(cap,TICK)*fraction,v.prod(insert)))
    return ans


def baseline(q,t,enhanced):
    room = min(lp.CAP,max(0,lp.ALPHA-t)) if enhanced else max(0,Q(1,4)-t)
    return 1/(q*(Q(1,2)-t)**2/2+(1-q)*room)


def cross(rows,q,enhanced):
    prices = p.Box([ceil(S*baseline(q,(y+35)*H,enhanced)**2) for y in range(N)])
    return [roots(cap*b.prod(prices).total(lp.REFERENCE*H**2)[1])[1]
            for cap,b in rows]


def tighten(basis,two,q,inner=None):
    """Subtract this nonnegative rational from the old charge.

    The 'two' array is the ungated profile after two ordinary erasures.
    Pass the matching innerpair37.evaluate result for the enhanced comparison.
    Both earlier charges must use the revised four deletion caps.
    """
    check(type(q) is Q and 0<q<=1 and Q(sum(CAPS),TICK)==lp.LOSS,"tilt inputs")
    e = erasure()
    v = 2/(q*(Q(1,2)-lp.SUPPORT)**2)
    terms = cross(charges(basis,two),q,inner is not None)
    if inner is None:
        z = p.grams(basis,p.cell_weights(),{35:two})[35]
        square = z.prod(bv.weights(q)[1]).total(lp.REFERENCE)[1]
        extra = Q()
    else:
        check(e==inner["erasure"],"erasure agreement")
        square = inner["second"]
        extra = inner["upper_square"]+v*v*inner["failure"]
    return max(Q(),2*(e*roots(square)[1]-sum(terms)-e*roots(extra)[1]))


def symmetric(payload):
    check(sha256(payload).hexdigest()==p.DIGEST,"wrong witness")
    w = json.loads(payload)
    lp.one_owner(w)
    basis = [p.Box.of(t,w['scale']) for t in w['p0'][0]]
    theta = [p.Box.of(t,w['scale']) for t in zip(*w['theta'])]
    m = p.cell_weights()
    one = p.erase(basis,m,theta,36)
    two = p.erase(basis,m,one,35)
    z = p.grams(basis,m,{35:two,37:theta})
    den = z[37].total()[0]-lp.LOSS
    check(den>0,"positive mass")
    outer = bv.weights(bv.MIX)
    first,square = [z[35].prod(a).total(lp.REFERENCE)[1] for a in outer]
    old = first+2*erasure()*roots(square)[1]+2*erasure()**2/(bv.MIX*(Q(1,2)-bv.S)**2)
    charge = old-tighten(basis,two,bv.MIX)
    enhanced = lp.evaluate(basis,two)
    new = enhanced['cost']-tighten(basis,two,lp.MIX,enhanced)
    return dict(bv_charge=charge,bv_probability=charge/den,
                inner_charge=new,inner_probability=new/den)


if __name__ == '__main__':
    for key,x in symmetric(Path(sys.argv[1]).read_bytes()).items():
        print(key,ceil(x*10**18),"at scale 1e-18, rounded up")
