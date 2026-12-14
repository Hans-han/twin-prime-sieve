"""Independent rational polynomial-residual certificate for the direct sampler.
Python 3.8+.  No floating-point math or external dependencies.
"""
from fractions import Fraction as Q

M, L, K = 16, 26, 10**40  # cells per unit, degree, common fixed-point scale
D = Q(4, 7)


def down(x):
    return x.numerator // x.denominator


def up(x):
    return -down(-x)


def extend(previous, delay, r):
    # On 0 <= u <= 1, dY/du = delayed(u)/(r+u). All units here are 1/K.
    p, e = delay
    c, old_error = previous
    a = [sum(c)]
    q, residual = 0, 0
    for j in range(L):
        q, rem = divmod(p[j] - q, r)
        residual += rem
        a.append(q // (j + 1))
    residual += abs(p[L] - q)
    return a, old_error + L + (e + residual + r - 1) // r


def tables(end=12):
    # Cells [i/M, (i+1)/M] of f0, F0. Buchstab B = f0+F0.
    f = {i: ([0] * (L + 1), 0) for i in range(M, 2*M)}
    F = {i: ([K] + [0]*L, 0) for i in range(M, 2*M)}
    for i in range(2*M, end*M + 1):
        f[i] = extend(f[i-1], F[i-M], i-M)
        F[i] = extend(F[i-1], f[i-M], i-M)
    B = {i: ([x+y for x, y in zip(f[i][0], F[i][0])], f[i][1]+F[i][1])
         for i in f}
    return f, F, B


def value(T, z):
    i = down(z*M)
    p, e = T[i]
    v = 0
    for c in reversed(p):
        v = v * (z*M-i) + c
    return (v-e)/K, (v+e)/K


def compose(p, c, h):
    # Coefficients of p(c+h*u) computed by exact Horner arithmetic.
    if c == 0 and h == 1:
        return p
    a = [p[-1]]
    for d in reversed(p[:-1]):
        a = [d + c*a[0]] + [c*x + h*y for x, y in zip(a[1:], a)] + [h*a[-1]]
    return a


def integral(T, A, B, a, b):
    # Integral T((A-t)/B) dt / [t(A-t)], in cells of increasing argument.
    assert Q(0) < a <= b < A and B > 0
    lo = hi = 0
    t = b
    while t > a:
        z = (A-t)*M/B
        i = down(z)
        delta = t - max(a, A-B*Q(i+1, M))
        assert delta > 0
        p, e = T[i]
        p = compose(p, z-i, M*delta/B)
        # t -> t - delta*u; denominator d0 + d1*u + d2*u^2.
        d0, d1, d2 = t*(A-t), delta*(2*t-A), -delta*delta
        last = penultimate = total = 0
        for j, c in enumerate(p):
            q = (c - d1*last - d2*penultimate)/d0
            total += q/(j+1)
            last, penultimate = q, last
        residual = abs(d1*last + d2*penultimate) + abs(d2*last)
        err = (e + residual)/((t-delta)*(A-t))
        lo += down(delta*(total-err))
        hi += up(delta*(total+err))
        t -= delta
    return Q(lo, K), Q(hi, K)


f, F, B = tables()


def certify(a, b):
    """Return inclusive pairs of Fraction bounds, using exact rational inputs."""
    if isinstance(a, float) or isinstance(b, float):
        raise TypeError("pass exact numbers, e.g. '0.118' and '0.221'")
    a, b = Q(a), Q(b)
    assert 0 < a <= b < D/2 and D-b > 2*a
    s, h, v, u, m, j, w, r = ([] for _ in range(8))
    ib, ia = integral(B, Q(1), b, a, b), integral(B, Q(1), a, a, b)
    iv, iu = integral(f, D, a, a, b), integral(F, D, a, a, b)
    ie = integral(F, Q(1), b, a, b)
    me = [value(f, 1/b)[i] + ie[i]/2 for i in (0,1)]
    for i in (0, 1):
        s.append(2/D * value(f, D/a)[i])
        h.append(2/D * value(F, D/a)[i])
        v.append(iv[i])
        u.append(iu[i])
        m.append(value(B, 1/b)[i] - 1 + ib[i]/2)
        j.append(m[i]+1-value(B, 1/a)[1-i]+ia[i]/2)
    assert m[0] > 0 and h[0] > v[1] and s[0] > u[1]
    for i in (0, 1):
        w.append((s[i] - u[1-i]) / m[1-i])
        r.append((h[i] - v[1-i] + 2/D*j[i]) / m[1-i])
    margin = [s[i]-u[1-i]-Q(4,3)*m[1-i] for i in (0, 1)]
    ke = [2*me[i]/m[1-i] for i in (0,1)]
    return dict(S=s, H=h, V=v, U=u, M=m, J=j, M_even=me, K_even=ke,
                threshold=w, ceiling=r, margin=margin)


def fixed(n, places):
    return ('-' if n<0 else '') + str(abs(n)//10**places) + '.' + str(abs(n)%10**places).zfill(places)


if __name__ == '__main__':
    for x, y in [('0.118','0.221')]:
        print('a =', x, 'b =', y)
        for name, (lo, hi) in certify(Q(x), Q(y)).items():
            assert hi >= lo and hi-lo < Q(1,10**23)
            n = 22
            print(name, fixed(down(lo*10**n),n), fixed(up(hi*10**n),n))
