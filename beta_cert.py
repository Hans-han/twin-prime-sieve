"""Rational interval proof 0.62498 < beta < 0.625.
Composite midpoint quadrature on [0,6], 8192 points.
The omitted normalizing constant sqrt(2/pi) is positive.
"""
from math import isqrt
from fractions import Fraction as Q
N=8192
S=1 << 96
M=1 << 36

def up(a,b): return -(-a//b)

def weight(u,v):
    # exp(-u/v) lies between (1-u/(v*M))^M and (1+u/(v*M))^(-M)
    a=S*(M*v-u)//(M*v)
    b=up(S*M*v,M*v+u)
    for _ in range(36):
        a=a*a//S
        b=up(b*b,S)
    return a,b

def bracket(t):
    total_lo=total_hi=0
    for j in range(N):
        # x = 3*(2j+1)/N
        i=3*(2*j+1)
        a,b=weight(i*i,2*N*N)
        s=t*t+Q(i*i,N*N)
        v=isqrt(s.numerator*S*S//s.denominator)
        l=v-up(S*S,v)
        h=(v+1)-S*S//(v+1)
        total_lo+=min(a*l,b*l)
        total_hi+=max(a*h,b*h)
    # For 0.6<=t<=1, |F|<=9, |F'|<=4, |F''|<=11,
    # where F=sqrt(t^2+x^2)-1/sqrt(t^2+x^2) on 0<=x<=6.
    # |(F exp(-x²/2))''|<=11+8+9<32.
    # The omitted tail is positive, <= (7/6) exp(-18).
    err=Q(6**3*32,24*N*N)
    tail=Q(7*weight(18,1)[1],6*S)
    return Q(6*total_lo,N*S*S)-err,Q(6*total_hi,N*S*S)+err+tail

if __name__=="__main__":
    a,b=bracket(Q(62498,100000))
    c,d=bracket(Q(5,8))
    print(float(a),float(b),float(c),float(d))
    assert b<0<c
