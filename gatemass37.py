"""A tilted one-variable bound for upper gate costs of the Li witness."""
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil
from pathlib import Path
import json
import sys
import li_margin as lm
from li_margin import check,root_up,TICK
import profile37 as p
from profile37 import ceildiv,N,S,H
from tail37 import reprice

ROWS=((235,890,24),(165,959,28),(90,1064,40),(45,1177,70))


def tilted(d,threshold,rate):
    """Enclose two normalized cell masses and the layer compensation."""
    a=1000-rate
    check(0<a<1000 and 1<=d<750 and d<threshold<N,'tilt parameters')
    prefix=[0]
    marked=[]
    mass=[]
    v=0
    base=S
    for j in range(N):
        if j>=d:
            cap=ceildiv(S*(j<=749)+prefix[j+1-d]-prefix[max(0,j-750)],j)
        else:
            cap=0
        prefix.append(prefix[-1]+cap)
        past=ceildiv(v*a,1000)
        v=past+ceildiv(cap*1000,a)
        step=ceildiv(past*(1000+a),2000)+ceildiv(cap*(1000+2*a),6*a)
        marked.append(step)
        mass.append(ceildiv(base*d,max(d,j))+step)
        base=ceildiv(base*a,1000)
    r=[0]*N
    r[threshold]=S
    for j in reversed(range(threshold)):
        r[j]=ceildiv(r[j+1]*a,1000)
    for j in range(threshold+1,N):
        r[j]=ceildiv(r[j-1]*1000,a)
    return p.Box(mass),p.Box(marked),p.Box(r)


def inputs(payload):
    check(sha256(payload).hexdigest()==p.DIGEST,'unexpected input')
    w=json.loads(payload)
    basis=[p.Box.of(v,w['scale']) for v in w['p0'][0]]
    theta=[p.Box.of(v,w['scale']) for v in zip(*w['theta'])]
    one=p.erase(basis,p.cell_weights(),theta,36)
    rates=p.prices(reprice(w))
    price=p.Box([ceildiv(max(S,-rates[20*(y+36)])**2,S) for y in range(N)])
    return basis,theta,one,price


def row(data,params,all_costs):
    basis,theta,one,price=data
    mu,marked,r=tilted(*params)
    profiles={37:theta,36:one} if all_costs else {37:theta}
    v=p.grams(basis,mu,profiles)
    i=ceil(v[37].prod(r).total(TICK)[1])
    if not all_costs:
        return i
    j=ceil(v[36].prod(r).total(36*H*TICK)[1])
    # The full profile is supported on the index simplex.
    insert=marked.conv(r.flip()).flip()
    k=ceil(v[36].prod(insert).prod(price).total(36*H**2*TICK)[1])
    return i,j,k


def upper(file,last):
    gamma=lm.gamma_caps(file)
    gates=lm.GATES[:3]+((45,27,*last),)
    linear=0
    neg=[]
    for (_,m,i,j,k),g in zip(gates,gamma):
        check(m*k>=i,'credit monotonicity')
        linear+=j+root_up(4*m*i*k)-i
        if g>0:
            neg.append(m*i*g)
    u,v=neg
    cross=ceil(u+v+Q(root_up(4*u*v*TICK**2),TICK))
    return linear,cross


def margins(file):
    import projected37
    last=row(inputs(file.read_bytes()),ROWS[3],True)
    old=lm.upper_charge(file)
    charges=upper(file,last)
    gain=old-sum(charges)
    before=projected37.margins(file)[1]
    return last,charges,before,{k:v+gain for k,v in before.items()}


def revised_probability(payload, fourth_mass):
    """Use the first three imported caps and the revised fourth row."""
    import hybrid37 as hy
    from endpoint37 import roots
    lost=Q(sum(row[2] for row in lm.GATES[:3])+fourth_mass,TICK)
    norm=lost
    for d in (37,36):
        norm*=H*(N+Q(d-1,2))*lm.log_up(d)/(d-1)
    erasure=roots(norm)[1]
    sym=hy.symmetric(payload)
    cost=(sym["hybrid_t"]+2*erasure*roots(sym["hybrid_u"])[1]
          +2*norm/(hy.MIX*(Q(1,2)-hy.S)**2))
    lower=sym["ordinary_lower"]+hy.A-lost
    check(lower>0,"positive mass")
    return cost,cost/lower


def pair_bounds(payload,exe):
    """Recompute the pair bound with all four gate masses checked here."""
    import hybrid37 as hy
    from endpoint37 import roots
    data=inputs(payload)
    mass=[row(data,r,False) for r in ROWS]
    lost=Q(sum(mass),TICK)
    norm=lost
    for d in (37,36):
        norm*=H*(N+Q(d-1,2))*lm.log_up(d)/(d-1)
    error=roots(norm)[1]
    def describe(t,u,den):
        cost=t+2*error*roots(u)[1]+2*norm/(hy.MIX*(Q(1,2)-hy.S)**2)
        check(den>lost,'ordinary mass')
        return cost,cost/(den-lost)
    basis,theta,one,_=data
    m=p.cell_weights()
    two=p.erase(basis,m,one,35)
    v=p.grams(basis,m,{37:theta,35:two})
    def total(price,side=1):
        return v[35].prod(price).total(35*H**2/37)[side]
    wt,ws=hy.weights(hy.MIX)
    sym=describe(total(wt),total(ws),v[37].total()[0])
    tri=p.Box([2*S*5000**2//(2500-y-17)**2 for y in range(N)])
    floor=total(tri,0)-2*error*roots(total(hy.weights(Q(1))[1]))[1]
    # The earlier gate allowance is exactly canceled in the following sum.
    a=hy.asymmetric(payload,exe)
    asym=describe(a["hybrid_t"],a["hybrid_u"],a["ordinary_lower"]+hy.A)
    return mass,sym,asym,floor


if __name__=="__main__":
    file=Path(sys.argv[1])
    ledger=margins(file)
    print("Last row, charges, old and new surpluses in ticks",ledger,flush=True)
    print("Revised cost and probability",*map(float,revised_probability(file.read_bytes(),ledger[0][0])))
    if len(sys.argv)>2:
        v,s,a,f=pair_bounds(file.read_bytes(),Path(sys.argv[2]).resolve())
        print("All four tilted mass caps in ticks",v)
        print("Symmetric cost, probability, triangle floor",*map(float,(*s,f)))
        print("Modified cost, probability",*map(float,a))
