"""Independent integer intervals for the ungated 37-axis Li profile.

Input is the public, hash-pinned rational witness. Python standard library.
Polynomial products use decimal Kronecker substitution with inexact traps.
"""
import argparse
from decimal import Decimal, Inexact, Rounded, localcontext
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import comb, factorial
from pathlib import Path

DIGEST = "238994f35bae9c1eafb4a3d1ec041b7515af8ead32f2bc5c60ec559a17cdeb87"
N = 1422
S = 10**48
H = Q(1,5000)


def ceildiv(x,y):
    return -(-x//y)


def convolution(a,b,n):
    """Exact first n coefficients of a*b, including signed coefficients."""
    a,b = a[:n],b[:n]
    if not a or not b:
        return [0]*n
    ma,mb = max(map(abs,a)),max(map(abs,b))
    if not ma or not mb:
        return [0]*n
    size = len(a)+len(b)-1
    width = len(str(2*max(ma,mb,min(len(a),len(b))*ma*mb)))+1
    bias = 5*10**(width-1)

    def offset(length):
        return Decimal(str(bias)*length)

    def pack(seq):
        return Decimal("".join(str(x+bias) for x in reversed(seq)))-offset(len(seq))

    with localcontext() as ctx:
        ctx.prec = (size+2)*width
        ctx.Emax = max(ctx.Emax,ctx.prec)
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        raw = format(pack(a)*pack(b)+offset(size),"f")
    if len(raw)!=size*width:
        raise ArithmeticError("digit packing failure")
    return [int(raw[(size-j-1)*width:(size-j)*width])-bias
            for j in range(min(n,size))]+[0]*max(0,n-size)


class Box:
    """Each entry is in (midpoint +- e)/S. The error e is uniform."""
    def __init__(self, mid, e=0):
        self.v,self.e = list(mid),e

    @staticmethod
    def of(values,den=1):
        return Box([x*S//den for x in values],1)

    def __add__(self,other):
        if len(self.v)!=len(other.v):
            raise ArithmeticError("length mismatch")
        return Box((a+b for a,b in zip(self.v,other.v)),self.e+other.e)

    def ratio(self,p,q=1):
        return Box([a*p//q for a in self.v],ceildiv(self.e*abs(p),q)+1)

    def prod(self,other,poly=False):
        a,b = self.v,other.v
        if len(a)!=len(b):
            raise ArithmeticError("length mismatch")
        n = len(a)
        if poly:
            u,v = sum(map(abs,a)),sum(map(abs,b))
            values = convolution(a,b,n)
        else:
            u,v = max(map(abs,a)),max(map(abs,b))
            values = [x*y for x,y in zip(a,b)]
        err = u*other.e+v*self.e+(n if poly else 1)*self.e*other.e
        return Box([x//S for x in values],ceildiv(err,S)+1)

    def conv(self,other):
        return self.prod(other,True)

    def flip(self):
        return Box(self.v[::-1],self.e)

    def total(self,scale=Q(1)):
        x,y = sum(self.v),len(self.v)*self.e
        return scale*Q(x-y,S),scale*Q(x+y,S)


def log_interval(a,b):
    """Integer enclosure of S*log(a/b) for 1 <= a/b <= 2."""
    if not 0<b<=a<=2*b:
        raise ValueError("log out of range")
    z = Q(a-b,a+b)
    terms = 55
    total = sum(2*z**(2*i+1)/(2*i+1) for i in range(terms))
    tail = 2*z**(2*terms+1)/((2*terms+1)*(1-z*z))
    return int(S*total),int(S*(total+tail))+1


def cell_weights():
    # Primitive of the Dickman density up to 2c, measured in grid units.
    def primitive(i):
        if 2*i <= 1499:
            return i*S,i*S
        l,u = log_interval(2*i,1499)
        b = (4*i-1499)*S//2
        return b-i*u,b-i*l
    t = [primitive(i) for i in range(N+1)]
    l = [v[0]-u[1] for u,v in zip(t,t[1:])]
    r = [v[1]-u[0] for u,v in zip(t,t[1:])]
    return Box(l,max(b-a for a,b in zip(l,r)))


def prices(w):
    levels,errors,posted = w["T"],w["b"],w["price"]
    op = w['op']
    C = Q(996000,208000)+Q(4000,89000)
    def rate(j):
        if j>26248:
            return -C*op/posted[(j-26249)//2]
        den = 10**8*op
        t = den
        for d,u,v in zip(levels,errors,errors[1:]):
            index = (d-10*j-262480)//20
            if index<0:
                raise ArithmeticError("unsupported grid cell")
            if index<len(posted):
                t += (v-u)*posted[index]
        return Q(den,t)
    ticks = [int((S*rate(j))//1) for j in range(29141)]
    if any(u<v for u,v in zip(ticks,ticks[1:])):
        raise ArithmeticError("prices out of order")
    return ticks


def masses(d,grid,exact):
    # Unit cell residual coordinates. The price changes on a 1/grid mesh.
    if exact:
        den = factorial(d)*grid**d
        cdf = [sum((-1)**j*comb(d,j)*(v-grid*j)**d for j in range(v//grid+1))
               for v in range(d*grid+1)]
        mass = [r-l for l,r in zip(cdf,cdf[1:])]
    else:
        # Round each offset upward on twice the price grid, as in the paper.
        den = (2*grid)**d
        coeff = [1]
        for _ in range(d):
            nxt = [0]*(len(coeff)+2*grid)
            for j,c in enumerate(coeff):
                for i in range(1,2*grid+1):
                    nxt[j+i] += c
            coeff = nxt
        mass = [u+v for u,v in zip(coeff[1::2],coeff[2::2])]
    if min(mass)<0 or sum(mass)!=den:
        raise ArithmeticError("invalid offset law")
    return mass,den


def price_weights(ticks,exact):
    mass,den = masses(36,20,exact)
    return Box([sum(x*y for x,y in zip(ticks[20*j+1:20*j+721],mass))//den
                for j in range(N)],2)


def erase(basis,weights,theta,retained):
    v = [p.prod(weights) for p in basis]
    z = [v[0].conv(t.flip()).flip() for t in theta]
    extra = Box([0]*N)
    for p,t in zip(v,theta):
        extra = extra+p.conv(t.flip()).flip()
    z[0] = z[0]+extra.ratio(1,retained)
    return z


def grams(basis,weights,profiles):
    """Return the slice sums divided by the number of possible first marks."""
    one = [p.prod(weights).prod(basis[0]) for p in basis]
    powers = {0:Box([S]+[0]*(N-1)),1:one[0]}
    def power(i):
        if i not in powers:
            powers[i] = power(i//2).conv(power(i-i//2))
        return powers[i]
    result = {d:Box([0]*N) for d in profiles}
    for i,u in enumerate(basis):
        for j,v in enumerate(basis[:i+1]):
            same = u.prod(v).prod(weights).conv(one[0])
            diff = one[i].conv(one[j])
            for d,theta in profiles.items():
                term = (same+diff.ratio(d-1)).conv(power(d-2))
                entry = theta[i].prod(theta[j]).prod(term)
                result[d] = result[d]+entry.ratio(1 if i==j else 2)
    return result


def interval(bounds,digits=18):
    factor = 10**digits
    lo,hi = bounds
    return [int(lo*factor//1),ceildiv(hi.numerator*factor,hi.denominator)]


def evaluate(payload):
    if sha256(payload).hexdigest()!=DIGEST:
        raise ValueError("unexpected witness bytes")
    w = json.loads(payload)
    p = [Box.of(v,w['scale']) for v in w['p0'][0]]
    t = [Box.of(v,w['scale']) for v in zip(*w['theta'])]
    weights = cell_weights()
    rates = prices(w)
    single = erase(p,weights,t,36)
    double = erase(p,weights,single,35)
    slices = grams(p,weights,{37:t,36:single,35:double})
    stats = {
        "ordinary": slices[37].total(),
        "ungated_single_sum": slices[36].total(36*H),
        "ungated_pair": slices[35].total(35*H*H/37),
        "paper_grid": slices[36].prod(price_weights(rates,False)).total(36*H),
        "continuous_offsets": slices[36].prod(price_weights(rates,True)).total(36*H)
    }
    for key,offset in [("cost_left",0),("cost_right",35)]:
        factor = Box([2*S*5000**2//(2500-j-offset)**2 for j in range(N)],1)
        stats[key] = slices[35].prod(factor).total(35*H*H/37)
    for tau in (20,):
        vals = [2*tau*S*5000**2//((2500-j)**2+tau*(1458-j)**2) for j in range(N)]
        stats["dual_"+str(tau)] = slices[35].prod(Box(vals,1)).total(35*H*H/37)
    return {"witness_sha256":DIGEST,"scale":10**18,
            "intervals":{k:interval(v) for k,v in stats.items()}}


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("witness",type=Path)
    print(json.dumps(evaluate(parser.parse_args().witness.read_bytes()),indent=2))
