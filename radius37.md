# How much cheaper must the exceptional pair become?

**Hans Han · Finite comparison · 15 December 2026**

The [361-cell model](bands37.md) did not break even when paying the full two-endpoint triangular price with radius $1/2$. We vary one parameter at a time. We keep the 19 endpoint bands, interior profile, signed lower sum, uniform offsets and [21-knot terminal repricing](tail37.md) of that experiment. This note concerns the specified numerical tests only. A geometric radius is a parameter of an integral. We make no assertion of a distribution result at a larger radius.

| Test | Critical radius $b_*$ at full price | Critical fraction $\sigma_*$ at radius $1/2$ |
|---|---:|---:|
| Before gate costs | $0.98560<b_*<0.98569$ | $0.15960<\sigma_*<0.15963$ |
| With the previous conservative gate accounting | $1.096<b_*<1.100$ | $0.1224<\sigma_*<0.1231$ |

A larger radius or smaller fraction makes the test easier. In the second row, at radius $1/2$ the auxiliary charge would need a reduction of about **87.7%**. Equivalently, the factor of improvement needed in this test lies between $1/0.1231$ and $1/0.1224$. The thresholds include reoptimization over the band coefficients. They say nothing directly about the frequency of simultaneous prime hits. Neither the hypothetical discounts nor the required arithmetic comparisons have been proved.

## 1. The tests

Use the notation $F_w,S,I,D,T$ from [the band calculation](bands37.md), where $S$ is a signed lower sum and $I$ the ungated ordinary mass divided by $D$. Write $s=0.2916$, $b>s$, $\sigma>0$, and

$$
C_b(w)=\frac1D\int\frac{2|E_{ab}F_w|^2}{(b-T)^2}\,d\lambda_c^{35},
\qquad
e_b=\frac{\sqrt2\,(0.000200835)}{b-s}.
$$

The labels in $E_{ab}$ denote the two slots, independent of the radius variable. The first test allows all real $19\times19$ multipliers and requires

$$
S(w)-I(w)>\sigma C_b(w).
\tag{1}
$$

The second test uses the bounded symmetric trial and anchor class from Section 3 of the band calculation. Specifically $w_{ij}=w_{ji}\in[0,1]$, $t_j\in[0,1]$. Use the same gate accounting as there, including the fixed term

$$
c_0=(253078316+220831+328560)10^{-12}=0.000253627707.
$$

With the two additional losses $J_{\rm extra},K_{\rm extra}$ in that section it requires

$$
S(w)-I(w)>c_0+J_{\rm extra}(w,t)+K_{\rm extra}(w,t)
            +\sigma\big(\sqrt{C_b(w)}+e_b\big)^2 .
\tag{2}
$$

For precision the two extra losses are the bounding expressions $B_0+2\sqrt{2JB_0/37}$ and $2\sqrt{M D^{-1}\sum_i\int d_y R_i^2}$, with the upper slice multipliers of the checker. The last square bounds the gated triangular cost because the double-erasure difference has normalized norm at most $0.000200835$ and $T\le s$. We discount just the resulting auxiliary charge, leaving the other gate costs intact. This is a sufficient numerical budget under the assumed form of charge. A direct calculation of the gated integrals could behave differently.

For each row, $b_*$ is the infimum of radii giving a strict win at $\sigma=1$ and $\sigma_*$ is the supremum of fractions giving one at $b=1/2$. The tests are monotone in these parameters. The strict certificates below persist in a neighborhood by continuity, with the no-win direction uniform on the unit sphere for (1) and the compact box for (2). For (2) the no-win certificate even allows signed nonsymmetric multipliers in $[-1,1]$ after discarding both extra losses.

## 2. Controlling the actual layer cost

The pair trace is constant on each retained cell. Condition on a vector of 35 cell indices of sum $y\le1421$. The residuals $U_i=t_i/h-j_i$ are conditionally independent, with nonincreasing densities on $[0,1]$, $h=1/5000$. At most one can be nonuniform because such an index is at least 749. On the active interval the one-slot length density is 1 up to $c=0.1499$ and $1-\log(t/c)$ above it, as in [the original contraction](profile37.md). It is at least $1-\log 2>0.3$ with Lipschitz constant at most $1/c$.

Consequently the mean of the one potentially nonuniform residual deviates from $1/2$ by at most $h/(12c\cdot0.3)<0.0004$. Indeed, for a uniform $U$, the covariance of $U$ with its density weight is bounded in magnitude by the Lipschitz constant $h/c$ times $\operatorname{Var}(U)$, by introducing an independent copy. Divide by the mean weight. On the other hand each residual is stochastically bounded above by a uniform. Put $g(u)=2/(b-u)^2$. Jensen below, and Taylor expansion for independent uniforms above, give

$$
g(h(y+17.4996))\le \mathbb E[g(T)\mid\text{cell}]
\le g(h(y+17.5))+\frac{35 h^2}{2(b-h(y+35))^4}.
$$

For the upper bound the variance is $35 h^2/12$ and the maximum second derivative is $12/(b-h(y+35))^4$. These are common bounds on each slice of fixed $y$. Their Gram matrices bound $C_b$ in quadratic form order even for signed trial coefficients. The [checker](radius37.py) evaluates both prices with rational arithmetic before calling the interval contraction.

## 3. Rank-one upper test for the box

For (1) the method of [the original spectral tests](bands37.md) suffices. To exclude a win in (2), discard the nonnegative extra losses. The alternating sector contributes zero pair trace and has strictly negative $S-I$ on every nonzero vector by a separate definiteness check. Replacing the multiplier by its symmetric part preserves its box constraint and cannot decrease the relaxed objective. We use the 190 symmetric variables below.

Let $L$ be the lower slice Gram matrix **including** $\sigma$, and use $A$ for the matrix representing $S-I-L$ in the corresponding quadratic form notation. Choose $e$ a positive lower bound on $\sqrt{\sigma}\,e_b$. A necessary condition for a win is

$$
w^\top A w>c_0+e^2+2ep,\qquad p=\sqrt{w^\top L w}.
$$

For a fixed rational vector $x$, let $\widehat A$ denote the midpoint of the interval matrix for $A$. Compute

$$
u=\widehat A x,\qquad \kappa=x^\top\widehat A x-8\cdot10^{-8}.
$$

The checker verifies $\kappa>0$ and $\kappa^{-1}uu^\top-A\succ0$ by integer Schur complements. This last matrix is the negative of the original matrix with a rank-one correction. Clearing denominators, the program floors the entries of the correction, then pays one diagonal unit per column for this extra rounding. Together with interval row radii and the downward Schur steps this gives a lower bound in quadratic form order.

For a nonnegative rational $\alpha$, take simultaneous upper bounds

$$
d\ge\|u-\alpha Lx\|_1,\qquad
a\ge\alpha\sqrt{x^\top Lx},\qquad
P^2\ge\sum_{i,j}|L_{ij}| .
$$

Since $\|w\|_\infty\le1$, one has $0\le p\le P$. Splitting $u=(u-\alpha Lx)+\alpha Lx$ and applying Cauchy–Schwarz in the positive semidefinite form $L$ gives $|u^\top w|\le d+ap$. No win is possible if

$$
c_0+e^2+2ep-\frac{(d+ap)^2}{\kappa}>0
$$

at both $0$ and $P$, since the expression is concave in $p$. Both endpoint checks pass at $(b,\sigma,\alpha)=(1.096,1,0.0106)$ and $(0.5,0.1231,0.0147)$. The two dual checks give strict margins of more than $10^{-6}$ and $1.7\cdot10^{-7}$ respectively on the original run. They exclude all multipliers in the box, independently of convergence of the search for $x$.

## 4. Witnesses and verification

The [integer vectors](radius37.json) use denominator $10^9$ and the lower-triangle ordering of the band model. The two unrestricted primal vectors were suggested by a spectral search near the boundary. For the box, coordinate maximization of $S-I-\beta C_b$ with a nearby $\beta$ gives dual and primal candidates. The stored gated primal entries consist of a multiplier vector and anchors. The strict wins use upper slice prices. No optimizer output is trusted without substitution.

The original run gives the following rounded gains, each evaluated using a certified lower bound.

| Test | $b$ | $\sigma$ | Gain beyond break-even |
|---|---:|---:|---:|
| (1) | 0.98569 | 1 | $4.26\cdot10^{-8}$ |
| (1) | 0.5 | 0.15960 | $7.87\cdot10^{-9}$ |
| (2) | 1.100 | 1 | $1.55\cdot10^{-6}$ |
| (2) | 0.5 | 0.1224 | $2.16\cdot10^{-7}$ |

Use the [pinned witness](profile37.md#reproduction) and compile the unchanged interval engine with IEEE binary64 arithmetic.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 radius37.py /tmp/prime37-input.json /tmp/bands37
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_radius37
~~~

The three pair slots in each engine call are used for three different radius prices. The ordinary and single-site matrices are unchanged. The [tests](test_radius37.py) also check the rank-one step on two small examples and bracket the center of every slice.
