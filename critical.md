# Avoiding the all-ones string under limited independence

**Hans Han · 15 December 2026 · Research draft for verification**

## Problem and comparison

Let $1/2\le p<1$, $q=1-p$, and let $n_c(k,p)$ be the smallest $n\ge k$ for which some $k$-wise independent Bernoulli-$p$ bits of length $n$ never give the all-ones string. This is a **minimum** probability problem. The [maximum probability problem](https://doi.org/10.1007/s10959-026-01487-4) has a different objective.

[Benjamini, Gurel-Gurevich and Peled (BGGP), Theorem 27, equations (14)–(15)](https://arxiv.org/pdf/1201.3261#page=11) give a lower bound for all these biases and an upper bound $C(k/q)\log(1/q)$ when $1/q$ is a prime power. We obtain a uniform leading constant, remove the logarithmic loss in that upper estimate, and allow arbitrary real biases in the stated range. The comparison is with the specified theorem. A priority claim would require further literature review.

**Theorem 1.** For every integer $m\ge0$,

$$
\left\lceil\frac{m+1}{q}\right\rceil
\le n_c(2m+1,p)
\le \left\lceil\frac{m+D}{q}\right\rceil,\qquad
D=\frac{3p-1+\sqrt{(1+p)^2+4mp}}{2}.
$$

Moreover $n_c(2m+2,p)=1+n_c(2m+1,p)$. In particular $n_c(k,p)=(1+O(k^{-1/2}))k/(2q)$ uniformly as $k\to\infty$. At $k=1$ the lower bound is exact.

**Theorem 2.** Put $C_p=1+\frac23(p-q)$. The [spectral argument](spectral.md) also gives the following finite upper bound, preferred when it is smaller.

$$
n_c(2m+1,p)\le
\left\lceil\frac{m+C_p+\beta^2p/2+\beta\sqrt{p(m+C_p)+\beta^2p^2/4}}{q}\right\rceil,
\qquad 0.62498<\beta<0.625 .
$$

Thus $q n_c(2m+1,p)\le m+\beta\sqrt{mp}+O(1)$. The coefficient is sharp for the sufficient quadratic test used below. A matching second term for $n_c$ itself does not follow.

## 1. Reduction to a finite moment problem

Write $Y$ for the number of zeros. Under full independence its law is $\mathrm{Bin}(n,q)$, denoted by $\mathbb E_n$ in expectations. Under $k$-wise independence, summing indicators of all-zero subsets gives

$$
\mathbb E\binom Yj=\binom nj q^j,\qquad 0\le j\le k.
$$

Conversely, sample $Y$ from any such law on $0,\ldots,n$ and choose a uniform subset of $Y$ zero positions. Every specified $j$-set for $j\le k$ consists of zeros with probability $q^j$. Inclusion-exclusion recovers all mixed patterns. Adjoining independent bits preserves avoidance once attained.

The minimum probability of $Y=0$ is strictly positive iff there is a polynomial $F$ of degree at most $k$ with

$$
F(0)=1,\quad F(i)\le0\quad(1\le i\le n),\qquad \mathbb E_n F(Y)>0.
$$

Indeed the moment vector then lies outside the convex hull of the vectors for $1,\ldots,n$. Conversely, strict finite-dimensional separation from this compact hull gives such a polynomial after subtracting the maximum on the hull and normalizing. This is the discrete moment method of [Boole–Bonferroni linear programming](https://doi.org/10.1287/opre.36.1.145).

If a positive expectation is possible, it is attained or exceeded by a vertex. The nonnegative expectation constraint bounds every nonpositive lattice value from below since the binomial weights are strictly positive. Interpolation gives compactness of this restricted feasible set, and the positive maximizing face is a face of the original polyhedron. A vertex must vanish at $k$ distinct positive integers. Otherwise one could perturb in both directions while fixing zero and every active constraint. All these roots are simple. The signs force a first root 1, then adjacent pairs, with an extra terminal root $n$ when the degree is even.

For $k=2m+1$ each such vertex has the form

$$
F(y)=(1-y)\frac{G(y)G(y-1)}{G(0)G(-1)},
$$

where the monic $G$ has the smaller root from each pair, and $G(0)G(-1)>0$. For $k=2m+2$ multiply an odd vertex on $0,\ldots,n-1$ by $1-y/n$. Because

$$
\mathbb E_n[(1-Y/n)F(Y)]=p\,\mathbb E_{n-1} F(Y),
$$

positivity at even degree is equivalent to positivity at the odd degree for length $n-1$. This proves the even identity. For $k=1$ the only vertex is $1-y$.

## 2. A polynomial calculation for the lower bound

Put $\mu=nq$, $a=q/p$, $b=p-q$ and use the Krawtchouk polynomials

$$
B(s,y)=(1-s)^y(1+as)^{n-y},\qquad
B_i(y)=[s^i]B(s,y),\qquad w_i=\binom ni a^i.
$$

The expectation of $B(s,Y)B(t,Y)$ is $(1+ast)^n$. Inserting $Y$ gives $\mu(1-s)(1-t)(1+ast)^{n-1}$. Thus for $G=\sum_{i=0}^m x_i B_i$ with $x_{m+1}=0$,

$$
\mathbb E_n G^2=\sum_i w_i x_i^2,\qquad
\mathbb E_n [Y G^2]=\sum_i q(n-i)w_i(x_i-x_{i+1})^2.
$$

Set $x_i=m+1-i$. Using $i p w_i=q(n-i+1)w_{i-1}$ and $B_i(0)=w_i$, subtraction gives

$$
\mathbb E_n[(1-Y)G(Y)^2]=(m+1-\mu)G(0).
$$

Indeed in the difference from the right side the terms $\sum_i i p w_i x_i$ cancel $\sum_i q(n-i)w_i x_{i+1}$. Dividing by $G(0)^2$ proves the BGGP lower bound.

## 3. An upper bound by row sums

A sufficient condition for avoidance by Section 1 is that

$$
Q(G)=\mathbb E_n[(Y-1)G(Y)G(Y-1)]\ge0
$$

for **every** polynomial of degree at most $m$. This enlarges the test family beyond polynomials with the prescribed lattice roots. Write $Q=x^\top A x$ with $A$ symmetric. Expanding

$$
\mathbb E_n[(Y-1)B(s,Y)B(t,Y-1)]
=\mu(1-s)(1+at)(1+ast)^{n-1}
-(1+ast)^n\frac{1+at}{1-t}
$$

gives $A_{ii}=[q(n-2i)-1]w_i$ and, for $i<j$,

$$
2A_{ij}=-(1+a)w_i-\mathbf1_{\{j=i+1\}}q(1-a)(n-i)w_i\le0 .
$$

Adding the entries and using the weight recurrence yields

$$
\frac{2p(A\mathbf1)_i}{w_i}
=\mu-m-2p-R_i+\mathbf1_{\{i=m\}}qb(n-m),\qquad
R_i=\sum_{j<i}\frac{w_j}{w_i}.
$$

For $d=\mu-m>0$, each successive downward ratio is at most $\rho=mp/((n-m+1)q)<1$, so $R_i\le\rho/(1-\rho)=mp/(d+q)$. The last-row correction is nonnegative. It suffices that $d\ge2p$ and $(d-2p)(d+q)\ge mp$. These hold when $d\ge D$ in Theorem 1. Indeed then

$$
Q=\sum_i (A\mathbf1)_i x_i^2+\sum_{i<j}(-A_{ij})(x_i-x_j)^2\ge0.
$$

Taking the ceiling proves the upper bound. The simple estimate $D\le1+\sqrt{m+1}$ gives the uniform asymptotic.

**Consequence for arrays allowing repeated rows.** For any integer alphabet size $s\ge2$, set $q=1/s$. Feasibility of the moment system with no mass at zero gives rational weights by rational linear programming. Replace each one bit independently by a uniform nonzero letter and keep each zero. All $k$ columns are uniform and every word contains a zero. Clearing denominators gives an orthogonal array with multiplicities. Conversely the nonzero indicators of such an array give the bit law. This controls the number of columns needed for avoidance, with no restriction on the number of rows.

## 4. Exact finite thresholds and a small-bias limit

The [exact table](critical.csv) contains 18 checks. The upper column uses Theorem 1. The CSV also reports the spectral upper bound using $5/8$ in place of $\beta$ for rational evaluation. At $k=20{,}001$ and $q=1/1024$, BGGP (14) gives 10,241,024, Theorem 1 gives an upper bound of 10,343,378 and the spectral calculation lowers the latter to 10,305,880. The unspecified constant in BGGP (15) precludes a numerical ratio to that expression.

| $k$ | $q$ | BGGP (14) | Theorem 1 upper | Exact minimum $n$ |
|---:|---:|---:|---:|---:|
| 5 | 1/1024 | 3,072 | 4,844 | 3,193 |
| 7 | 1/1024 | 4,096 | 6,142 | 4,244 |
| 9 | 1/1024 | 5,120 | 7,408 | 5,365 |
| 7 | 1/1000 | 4,000 | 5,998 | 4,144 |
| 7 | 1/1000000 | 4,000,000 | 5,999,998 | 4,143,772 |

Here is a two-sided certificate and an explanation of the nodes. For $k=5,7,9$ use the [Poisson nodes and certified simple roots](resolution.md#4-exact-cutoffs-for-three-orders-in-the-comparison-model) $J,\theta_k$. Write $g(y)=\prod_{u\in J}(u-y)$ and $F(t)=\mathbb E_{\mathrm{Pois}(t)}g(Y)=\sum_j c_j t^j$. Define

$$
K(t,q)=\sum_j c_j\prod_{h=0}^{j-1}(t-hq)
=F(t)-qtF''(t)/2+O(q^2).
$$

The falling factorial identity gives $\mathbb E_n g=K(nq,q)$. By the implicit function theorem there is a unique nearby zero

$$
t(q)=\theta_k+q\,\frac{\theta_k F''(\theta_k)}{2F'(\theta_k)}+O(q^2).
$$

**For all sufficiently small $q>0$ we have $n_c(k,1-q)=\lceil t(q)/q\rceil$.** To prove it take $n$ equal to that ceiling. At $n-1$, the expectation of $g/g(0)$ is positive by the negative derivative. The sign pattern makes this a valid minorant. At $n$, interpolate through degree $k$ on $J\cup\{n\}$ and use the expectations of the Lagrange polynomials as weights. The weight at $n$ is $K(nq,q)/g(n)\ge0$. Each remaining weight tends to its strictly positive Poisson weight since the extra factor $(n-Y)/(n-u)$ tends coefficientwise to one and bounded-degree moments converge. This constructs the avoiding law. In particular $q n_c\to\theta_k$. The exact root, including the remainder, belongs inside the ceiling.

For each listed finite case [critical.py](critical.py) checks the strict inequality at $n-1$, nonnegative weights at $n$ and every moment equation with rational arithmetic. These checks do not require evaluating an asymptotic error term. The fixed support search is deliberately restricted and may fail outside the certified cases.

## Relation to the sieve

An uncovered location in a sieve and an all-ones bit string are both zero counts of failures. The same polynomial tests apply after specifying the moments. Prime divisibility in an interval does **not** furnish the binomial moment identities assumed here. See the [separate arithmetic comparison](benchmark.md) for what survives on actual integer samples.
