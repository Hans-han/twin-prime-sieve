"""Integer certificate for the extra dyadic lower bound in second_marker.md."""
from fractions import Fraction as Q
from functools import lru_cache

from rough_switch import direct


@lru_cache(None)
def gain(G=3500,m=12):
    assert G>=700 and G%700==0 and m>=1
    g=cnt=0
    # Units of 1/(2G) for exponents.
    L=8*G//7
    for i in range(G//10,20*G//100):
        h=max(G+i+1,L)
        for j in range(7*G//100,min(i,15*G//100)):
            p=i+j
            # require strict t+u<2/7.
            if 7*(p+2)>=2*G: continue
            l=min(G+p,2*G-3*(p+2))
            base=max(h,2*(p+2)+4*(j+1)) # enforce r>=2
            step=l-base
            if step<=0:continue
            d=2*m*j
            for k in range(1,m+1):
                r=m*(base-2*p)+k*step
                if 2*r>9*d:break
                # B >= s/(s-1)-log(s-1) - max(0,s-4)^3/36
                # log(s-1) <= 2t+2t^3/[3(1-t^2)] with t=(s-2)/s
                z=r-2*d
                a=max(0,r-4*d)
                top=6*d*r*r-12*d*(r-d)*z-z**3
                bot=6*d*r*(r-d)
                if a:
                    top=top*36*d**3-bot*a**3
                    bot*=36*d**3
                if top<=0:break
                num=4*m*G*step*top
                den=(r-step)*r*(i+1)*(j+1)*bot
                g+=num*10**15//den
                cnt+=1
    return Q(g,10**15),cnt


def certify():
    saving, pieces = gain()
    bounds = []
    for a, b, target in [(".275", ".275", ".33988"),
                         (".2805", ".296", ".00208"),
                         (".2805", ".2961", ".00048")]:
        lo = direct(Q(a), Q(b))+saving
        assert lo > Q(target)
        bounds.append((b, lo))
    return saving, pieces, bounds


if __name__ == "__main__":
    saving, pieces, bounds = certify()
    print("gain >=", saving, "pieces", pieces)
    for b, lo in bounds:
        print(b, "coefficient in billionths >=", lo*10**9//1)
