"""Exact checks for avoiding the all-ones string under limited independence."""
import csv
from fractions import Fraction as Q
from math import ceil, comb, prod
import sys
import poisson_edge as edge


def expectation(n, q, coeff):
    """If E_Poisson[g] has coefficients c_j, E_Bin[g] is sum c_j(n)_j q^j."""
    falling = Q(1)
    value = Q(0)
    for j,c in enumerate(coeff):
        value += c * falling
        falling *= (n-j)*q
    return value


def polynomial(roots):
    return edge.poisson_coefficients([
        prod(r-y for r in roots) for y in range(len(roots)+1)
    ])


def distribution(n, q, roots):
    """Lagrange weights on roots together with the endpoint n."""
    nodes = tuple(roots)+(n,)
    if n <= max(roots):
        raise ValueError("endpoint overlaps support")
    out = {}
    for j in nodes:
        rest = [r for r in nodes if r!=j]
        out[j] = expectation(n, q, polynomial(rest))/prod(r-j for r in rest)
    return out


def verify(n, q, roots):
    k = len(roots)
    if sorted(set(roots)) != list(roots) or k%2 != 1 or roots[0] != 1:
        raise ValueError("wrong sign pattern")
    if any(b!=a+1 for a,b in zip(roots[1::2],roots[2::2])):
        raise ValueError("roots are not consecutive pairs")
    if n<=k or not 0<q<=Q(1,2):
        raise ValueError("invalid parameters")
    left = expectation(n-1, q, polynomial(roots))
    if left<=0:
        raise ValueError("no proof at n-1")
    weights = distribution(n, q, roots)
    if min(weights.values())<0:
        raise ValueError("negative probability")
    for j in range(k+1):
        if sum(w*comb(y,j) for y,w in weights.items()) != comb(n,j)*q**j:
            raise ValueError("moment mismatch")
    return left, weights


def certify_near(q, roots, theta):
    """Local search only. Accept an answer only with both certificates."""
    start = int(theta/q)
    for n in range(max(start-6, max(roots)+1),start+8):
        try:
            verify(n, q, roots)
        except ValueError:
            continue
        return n
    raise ValueError("the selected support did not supply a certificate")


def lower(m,q):
    return ceil((m+1)/q)


def sufficient(n,m,q):
    p = 1-q
    d = n*q-m
    return d >= 2*p and (d-2*p)*(d+q)>=m*p


def upper(m,q):
    if m == 0:
        return ceil(1/q)
    low, high = lower(m,q)-1, ceil(2*(m+2)/q)
    while high-low>1:
        mid = (high+low)//2
        if sufficient(mid,m,q):
            high = mid
        else:
            low = mid
    return high


def spectral_sufficient(n, m, q):
    """Use 5/8 in place of beta to keep the comparison rational."""
    p = 1-q
    excess = n*q-m-1-Q(2,3)*(p-q)
    return excess >= 0 and 64*excess**2 >= 25*n*q*p


def spectral_upper(m, q):
    low, high = lower(m,q)-1, ceil(3*(m+2)/q)
    while high-low>1:
        mid = (high+low)//2
        if spectral_sufficient(mid,m,q):
            high = mid
        else:
            low = mid
    return high


def row_test(n, m, q):
    """Scaled twice-row sums, using ratios to avoid huge binomials."""
    p = 1-q
    prior = Q(0)
    for i in range(m+1):
        val = n*q-m-2*p-prior
        if i == m:
            val += q*(p-q)*(n-m)
        yield val
        prior = (1+prior)*(i+1)*p/((n-i)*q)


def table(stream):
    wr = csv.writer(stream, lineterminator="\n")
    wr.writerow(("k","q","bggp_lower","explicit_upper","spectral_upper_5_8","exact_nc","support_at_nc"))
    for roots, left in edge.BRACKETS:
        theta, _, _ = edge.certify(roots, left)
        m = (len(roots)-1)//2
        for denom in (256, 500, 1000, 1024, 10000, 1000000):
            q = Q(1,denom)
            n = certify_near(q, roots, theta)
            a, b = lower(m,q), upper(m,q)
            c = spectral_upper(m,q)
            if not a<=n<=min(b,c) or min(row_test(b,m,q))<0:
                raise ValueError("inconsistent analytic bound")
            wr.writerow((len(roots),str(q),a,b,c,n," ".join(map(str,roots+(n,)))))


if __name__ == "__main__":
    table(sys.stdout)
