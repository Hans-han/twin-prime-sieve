"""Enclose the best signed score and endpoint penalties in a band subspace.

All acceptance tests use integers, including the definiteness check.
"""
import argparse
from fractions import Fraction as Q
from pathlib import Path
import json
from bands37 import triangle
from profile37 import DIGEST


def idx(a,b):
    if a<b:
        a,b=b,a
    return a*(a+1)//2+b


def matrices(raw,sign=1):
    g=len(raw["cut"])-1
    # Each variable stands for one or two ordered cells, according to
    # the symmetry type; the original reference is recovered by all +1.
    cells=[[(a,b,1)] if a==b else [(a,b,1),(b,a,sign)]
           for a,b in triangle(g) if a!=b or sign==1]
    n=len(cells)
    z=[0,0]
    result={k:[[z]*n for _ in range(n)] for k in "DHEQLU"}
    for i,j in triangle(n):
        a,b,_=cells[i][0]
        c,d,_=cells[j][0]
        if i==j:
            for key in "DH":
                result[key][i][i]=[len(cells[i])*t for t in raw[key][idx(a,b)]]
        if sign==1:
            for key in "QLU":
                result[key][i][j]=result[key][j][i]=[
                    len(cells[i])*len(cells[j])*t for t in raw[key][idx(i,j)]]
        lo=hi=0
        for u,v,s in cells[i]:
            for w,x,t in cells[j]:
                if u==w:
                    l,h=raw["E"][u][idx(v,x)]
                    if s!=t:
                        l,h=-h,-l
                    lo+=2*l
                    hi+=2*h
        result["E"][i][j]=result["E"][j][i]=[lo,hi]
    return result


def score(a,x):
    den=sum(xi*xi for xi in x)
    if den==0:
        raise ValueError("zero trial")
    ans={}
    for k,rows in a.items():
        lo=hi=0
        for i,row in enumerate(rows):
            for j,(u,v) in enumerate(row):
                c=x[i]*x[j]
                lo+=min(c*u,c*v)
                hi+=max(c*u,c*v)
        ans[k]=[lo,hi]
    ans["S"]=[a+b for a,b in zip(ans["H"],ans["E"])]
    return ans


def combine(a,alpha,beta,key="L"):
    # Form alpha*D + beta*penalty - (H+E). Return lower Loewner bound
    # and midpoint, both scaled by the same positive factor.
    if alpha<=0 or beta<0:
        raise ValueError("invalid parameters")
    scale=alpha.denominator*beta.denominator
    codes=[int(alpha*scale),int(beta*scale),-scale,-scale]
    parts=[a[k] for k in ("D",key,"H","E")]
    n=len(parts[0])
    mid=[[0]*n for _ in range(n)]
    err=[0]*n
    for i,j in triangle(n):
        s=t=0
        for c,m in zip(codes,parts):
            u,v=m[i][j]
            s+=c*(u+v)
            t+=abs(c)*(v-u)
        mid[i][j]=mid[j][i]=s
        err[i]+=t
        if i!=j:
            err[j]+=t
    return mid,err


def certify(a,alpha,beta,key):
    # Integer Schur complements rounded *down* in the Loewner order.
    # Each rounding error is below one matrix unit per entry.
    b,r=combine(a,alpha,beta,key)
    n=len(b)
    for i in range(n):
        b[i][i]-=r[i]
    for i in range(n):
        d=b[i][i]
        if d<=0:
            raise ArithmeticError(("nonpositive pivot",i,d))
        for j in range(i+1,n):
            t=b[j][i]
            for k in range(i+1,j+1):
                b[j][k]-=t*b[k][i]//d
            b[j][j]-=n-i-1
    return True


def search(a,key,critical=False):
    # Floating point is used only to suggest a rational test vector.
    n=len(a["D"])
    diag=[sum(a["D"][i][i]) for i in range(n)]
    p=[[sum(uv) for uv in row] for row in a[key]]
    h=[[sum(a["H"][i][j])+sum(a["E"][i][j]) for j in range(n)] for i in range(n)]
    def solve(t):
        c=1 if critical else t
        q=t if critical else 1
        m=[[q*v-w for v,w in zip(u,r)] for u,r in zip(p,h)]
        for i in range(n):
            m[i][i]+=c*diag[i]
        x=[v for v in diag]
        for i in range(n):
            if m[i][i]<=0:
                return None
            for j in range(i+1,n):
                f=m[j][i]/m[i][i]
                x[j]-=f*x[i]
                for k in range(i+1,n):
                    m[j][k]-=f*m[i][k]
        for i in reversed(range(n)):
            x[i]=(x[i]-sum(m[i][j]*x[j] for j in range(i+1,n)))/m[i][i]
        return x
    l,r=(0.0,10.0) if critical else (.8,1.1)
    if solve(r) is None or solve(l) is not None:
        raise ValueError("failed search bracket")
    for _ in range(42):
        t=(l+r)/2
        if solve(t) is None:
            l=t
        else:
            r=t
    x=solve(r)
    return r,[round(u*10**9/x[0]) for u in x]


def summary(a,x):
    raw=score(a,x)
    v={k:sum(t)/sum(raw["D"]) for k,t in raw.items()}
    v["critical"]=(v["S"]-1)/v["Q"] if v["Q"] else None
    v["net_L"]=v["S"]-v["L"]
    v["net_U"]=v["S"]-v["U"]
    return v


def bounded_trial(r,a,t=Q("2.32")):
    """Heuristic coordinate ascent under 0<=W<=1, followed by anchor fitting."""
    mid,_=combine(a,Q(1),t,"Q")
    x=[1.0]*len(mid)
    for _ in range(5000):
        err=0.
        for i,row in enumerate(mid):
            old=x[i]
            x[i]=max(0,min(1,old-sum(c*w for c,w in zip(row,x))/row[i]))
            err=max(err,abs(old-x[i]))
        if err<1e-11:
            break
    n=len(r["cut"])-1
    anchor=[]
    for b in range(n):
        m=[[sum(r["R"][b][idx(i,j)]) for j in range(n)] for i in range(n)]
        den=sum(map(sum,m))
        z=sum(x[idx(i,b)]*sum(row) for i,row in enumerate(m))/den if den>0 else 0
        anchor.append(max(0,min(1,z)))
    return [round(u*10**9) for u in x],[round(u*10**9) for u in anchor]


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("matrix",type=Path)
    args=ap.parse_args()
    raw=json.loads(args.matrix.read_text())
    if raw["sha256"]!=DIGEST:
        raise ValueError("unexpected input")
    a=matrices(raw)
    anti=matrices(raw,-1)
    print("bounded trial and anchors",bounded_trial(raw,a))
    print("reference",summary(a,[1]*len(a["D"])))
    for key,critical in [('L',False),('U',False),('Q',True)]:
        top,x=search(a,key,critical)
        print(key,top,summary(a,x))
        print("trial",x)
        for gap in (1e-7,1e-6,1e-5,1e-4,.001):
            alpha,beta=(Q(1),Q(str(top+gap))) if critical else (Q(str(top+gap)),Q(1))
            try:
                certify(a,alpha,beta,key)
                certify(anti,alpha,beta,key)
                print("certified",key,alpha,beta)
                break
            except ArithmeticError as e:
                print("upper check",gap,e)
