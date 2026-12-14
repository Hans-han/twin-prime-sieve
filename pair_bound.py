"""Rigorous pair correction for a=.118, b=.221, c=.313, D=4/7.

All proof comparisons use integer arithmetic or Fraction. The bound on
H-V+3.5J and the lower bound on M are quoted from the existing certificate.
Python 3, standard library only.
"""
from fractions import Fraction as Q
from math import factorial as fac

A, B, C = 118, 221, 313
a, b, c = (Q(i, 1000) for i in (A, B, C))
D = Q(4, 7)
N, K = 100_000, 10**15
H, V, J, M = map(Q, ('4.770767004', '1.368645752', '.072062496', '2.337318429'))


def ceil(n, d):
    assert d > 0
    return -(-n // d)


def upper(x, places=12):
    scale = 10**places
    y = ceil(x.numerator * scale, x.denominator)
    return f'{y // scale}.{y % scale:0{places}d}'


def lower(x, places=12):
    # Used only for strictly positive numbers.
    assert x > 0
    scale = 10**places
    y = x.numerator * scale // x.denominator
    return f'{y // scale}.{y % scale:0{places}d}'


def buchstab():
    # Entries enclose K*B(i/N), B(u)=u*omega(u), starting at u=1.
    bl = [K] * (ceil(1000 * N, A) + 1)
    bu = bl[:]
    for i in range(2 * N, len(bl) - 1):
        bl[i + 1] = bl[i] + bl[i - N] // (i - N + 1)
        bu[i + 1] = bu[i] + ceil(bu[i + 1 - N], i - N)
    return bl, bu


def integral_lower():
    assert N % 1000 == 0 and 2*a < c < a+b
    assert c-a < D-c and 2 < (D-c)/a < (D-2*a)/a < 3
    bl, bu = buchstab()
    start, stop = int(2*a*N), int(c*N)
    total = 0
    for j in range(start, stop):
        # For v in [j/N,(j+1)/N], use monotonicity of B in its argument.
        delta = bl[(N-j-1)*1000 // A] - bu[ceil((N-j)*1000, B)]
        assert delta > 0
        margin = 7*delta*N // (2*(N-j)) - ceil(14*K*N, 4*N-7*j-7)
        assert margin > 0
        # log((v-a)/a) >= 2*atanh((j-start)/j), using six positive terms.
        log_lo = sum((2*K*(j-start)**k) // (k*j**k) for k in range(1, 12, 2))
        total += margin * log_lo // (K*(j+1))
    return Q(total, K)


def tail_upper():
    # N=5 with P=10.  Log coordinates lie in z_i+z_j <= 2L.
    # Bound L=log(c/(2a)) by its atanh series with a geometric tail.
    assert 5*c/2 < 1 and 5*a+2*b > 1
    z = (c-2*a)/(c+2*a)
    L = sum(2*z**k/k for k in range(1, 12, 2)) + 2*z**13/(13*(1-z*z))
    five = 2*L**5/(fac(5)*b)
    # N=6 with P>=13 has a perfect matching. Only a single large
    # cofactor can contribute to the main term.
    assert 3*c < 1 and 6*a+b < 1 < 6*a+2*b
    six = (1-6*a-b)**6/(fac(6)**2*a**6*b)
    assert 7*a+b > 1 and 8*a < 1 < 9*a
    def all_marked(k):
        return (1-k*a)**(k-1)/(fac(k-1)*fac(k)*a**k)
    masses = (five, six, all_marked(7), all_marked(8))
    return sum(Q((k-3)*(k-4), 12)*m for k, m in enumerate(masses, 5))


if __name__ == '__main__':
    I, E = integral_lower(), tail_upper()
    old = H - V + Q(7, 2)*J
    light = (old - Q(3, 28)*I)/M
    gain = I/6 - Q(7, 2)*E
    heavy = (old - gain)/M
    print('Pair integral lower bound', lower(I))
    print('Excess mass upper bound', upper(E))
    print('Gain in numerator for lambda=1/6 at least', lower(gain))
    print('limsup K upper bound for lambda=3/28', upper(light))
    print('limsup K upper bound for lambda=1/6', upper(heavy))
    assert light < Q('1.560975') and heavy < Q('1.56')
