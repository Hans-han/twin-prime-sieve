# Crediting interior prime hits against an auxiliary pair bound

**Hans Han · Research draft · 15 December 2026**

For the [37 shifts of diameter 168](gaps.md) the two endpoints are the only pair farther apart than 166. We ask whether information from the other 35 sites can reduce the cost of a trace-preserving auxiliary square. The finite inequality below allows this credit. A second result limits how much can be gained on the [specific grid](profile37.md). Neither proves a new prime-gap bound.

## 1. A finite inequality requiring prime estimates only on the short trial

Let $I_L,I_R$ be the two endpoint prime indicators, $Z_0$ the number of interior primes, and $Z=Z_0+I_L+I_R$. Work on any finite set of translates with fixed nonnegative weights. Denote the weighted sum by $\langle\cdot\rangle$ and use its $L^2$ norm. Suppose no translate has two prime hits at distance at most 166. Then $Q=1-Z_0$ takes values 0 and 1, and $I_L I_R\le Q$.

Take three real amplitudes $A,U,V$ satisfying $A=U+V$ whenever both endpoints are prime. Thus $A$ is the original trial, $U$ can use a larger support, and $V$ is any trial for which interior prime estimates are available. Then

$$
\langle (Z-1)A^2\rangle
\le\langle I_L I_R A^2\rangle
\le \left(\|U\|+\sqrt{\|V\|^2-\langle Z_0 V^2\rangle}\right)^2 . \tag{1}
$$

Indeed $Z-1\le I_LI_R$. On the pair event use the triangle inequality, discard the indicator on $U$ and bound it by $Q$ on $V$. If $U=0$ the entire count of interior hits weighted by $V^2$ is credited back. No estimate for $\langle I_i U^2\rangle$ is needed at any site.

[Kapila §8.1](https://hexagonmath.org/pdf/2610.00419v2#page=18) and [Allahyar and Yianni, Propositions 2.2 and 4.3](https://hexagonmath.org/pdf/2612.00427v2#page=7) give the comparison with a full auxiliary square. The new question here is about splitting its trace and using the absence of a short pair in (1). We make no priority claim.

## 2. The exact optimization in a finite trace space

Suppose the long trial pays the ideal triangular cost
$C_b(g)=\langle g,W_b^{-1}g\rangle$ on retained data $g$, where $W_b$ multiplies by $(b-T)^2/2$ for retained size $T<b$. Let $E$ be the short trial's pair trace, $g$ the required trace and $M(V)$ a positive definite quadratic bound on the short trial's cost after credit. Use a common normalization. The best price given these two inputs is

$$
\inf_V\left(\sqrt{C_b(g-EV)}+\sqrt{M(V)}\right)^2
=
\min_{0\le q\le1}
\left\langle g,\left(q W_b+(1-q) E M^{-1}E^*\right)^{-1}g\right\rangle. \tag{2}
$$

Here $M$ also denotes its matrix in orthonormal coordinates, with trace constraints understood on the common space. For nonnegative $a,c$ minimize $a^2/q+c^2/(1-q)$ over $q$, obtaining $(a+c)^2$. At fixed $0<q<1$ minimize the two quadratics under the linear constraint that traces sum to $g$. The minimizers have traces $q W_b f$ and $(1-q) EM^{-1} E^*f$, with $f$ given by the inverse in (2) applied to $g$. At $q=0$ take the limit from above, using the inverse on the range and infinite cost off the range. At $q=1$ use only the long trial.

A fixed $g$ admits a strict improvement precisely if there exists $V$ with

$$
|\langle W_b^{-1}g,EV\rangle|^2>C_b(g) M(V).
$$

For $g\ne0$ this follows by the right derivative of the convex unsquared objective at zero in the direction $V$ or $-V$. For $g=0$ both assertions are false. In particular if $C_b(EV)\le M(V)$ for every $V$, the triangle inequality rules out any gain for every trace. This last statement applies also in infinite dimension with nonnegative $M$.

## 3. A necessary 36-coordinate test on the 37-coordinate grid

We prove a restriction for the **geometric** comparison of Section 2. This comparison assumes common physical units and the exact prescribed equality of traces in (1) when used for a sieve. Establishing those arithmetic inputs for a particular trial remains separate.

Use $h=1/5000$, $S=1458h=0.2916$, $c=0.1499$ and $b\ge0.4999$. The one-axis measure $\nu$ has nonnegative size with density at most one, equal to one up to $c$. This includes the physical measure in [Li §3.1](https://hexagonmath.org/pdf/2612.01881v1#page=6). Angular data besides size are allowed. Products of $\nu$ are used throughout. A grid support condition in any number of axes means the sum of the size indices $j(t)=\lfloor t/h\rfloor$ is at most 1421. Write $z$ for the 35 interior coordinates of total size $T$, $x,y$ for two additional axes, and use $x,y$ also for their sizes when they occur in size formulas.

Let $\pi$ be any bounded nonincreasing real price at most 1, for example the layer price before the lower cuts in [Li §12.1](https://hexagonmath.org/pdf/2612.01881v1). Define $\mathcal H_t$ on the 35 axes by the support restriction $\sum j(z_i)\le 1421-j(t)$. Let $E_i$ integrate out coordinate $i$, and put

$$
M_t(H)=\|H\|^2-\sum_{i=1}^{35}
\int \pi(t+T-z_i)\,|E_i H|^2\,d\nu^{34},
\qquad H\in\mathcal H_t .
$$

In the price, $T-z_i$ denotes the sum of the other 34 physical sizes. Define $M_{x,y}$ by the same formula with price argument $x+y+T-z_i$ and the **separate** grid indices $j(x)+j(y)$ in place of $j(t)$. Put $M(V)=\iint M_{x,y}(V_{x,y})\,d\nu(x)d\nu(y)$, $EV=\iint V_{x,y}\,d\nu(x)d\nu(y)$ for every 37-axis grid trial $V$.

**Proposition.** Suppose that every 36-axis grid trial $H$ on $(x,z)$ satisfies

$$
\int M_x(H_x)\,d\nu(x)\ \ge\
\eta\left\|\int H_x\,d\nu(x)\right\|^2,\qquad \eta=0.47. \tag{3}
$$

Then every 37-axis grid trial satisfies

$$
\int \frac{2|EV(z)|^2}{(b-T)^2}\,d\nu^{35}(z)\le M(V). \tag{4}
$$

Thus any strict gain in (2) forces a 36-axis trial whose 35 signed single-axis contributions plus **0.47 times one unsigned erasure** exceed its squared norm. This applies even if the short cost is increased by further nonnegative errors. No symmetry of the 37-axis trial is required. The 36-axis hypothesis ranges over the full grid space with no gates. Its last erasure is unsigned and the method does not establish (3). A violation of (3) need not be an admissible 36-shift prime estimate. In particular a price below 0.47 on some layers cannot simply be replaced by 0.47 in a prime lower bound.

### 3.1. A bound on each 35-dimensional section

Write $\kappa=3.66$, $a=1440h-1/\kappa$. For fixed $t$ and $H\in\mathcal H_t$ we have

$$
M_t(H)\ge\kappa(t-a)\|H\|^2. \tag{5}
$$

For a nonempty section set $N=1422-j(t)-\sum_{\ell\ne i} j(z_\ell)$ at axis $i$. In insertion cell $j$ use the positive weight $w_i=h[N+34(j+1/2)]$. The integral of its reciprocal is at most

$$
\sum_{j=0}^{N-1}\frac{1}{N+34(j+1/2)}
\le \frac{\log35}{34},
$$

by convexity on each unit interval. Cauchy–Schwarz on each erasure and $\pi\le1$ bound their total contribution by the integral of $|H|^2$ times $(\log35/34)\sum_i w_i$. On a full grid vector $\sum_i w_i=35h(1422-j(t)+17)$. Since $35\log35/34<\kappa$ and $h j(t)> t-h$, the claimed bound follows. This argument allows variation within cells.

### 3.2. A scalar response to a retained test function

Fix any real retained test $f$ supported on $T\le S$ in $L^2$. For $\epsilon>0$ put

$$
r(t)=\sup_{H\in\mathcal H_t}
\left(2\langle f,H\rangle-M_t(H)-\epsilon\|H\|^2\right).
$$

The forms $M_t$ increase on nested, shrinking spaces, since the prices decrease. They are nonnegative for $t>0$ by (3). Indeed a negative example at $t>0$ could be used on every sufficiently small positive $x<t$ and zero elsewhere, violating (3). The point $t=0$ is immaterial. Thus $r$ is finite, nonnegative and nonincreasing on $t>0$. In addition

$$
\int r(t)\,d\nu(t)\le\|f\|^2/\eta. \tag{6}
$$

Here and below a scalar integrand uses the size distribution of $\nu$. For any joint trial, integrate the expression defining $r$, apply (3) and maximize $2\langle f,v\rangle-\eta\|v\|^2$ over $v$. To reach the pointwise supremum in the integral, partition the active size interval into equal subintervals, choose a near maximizer at each right endpoint and use it on that subinterval. The objective can only increase toward the left, and bounded monotonicity gives convergence of these lower sums. For $t>a$, (5) and completion of a square also show

$$
r(t)\le\frac{\int_{T\le S-t}|f(z)|^2\,d\nu^{35}(z)}
                  {\kappa(t-a)}. \tag{7}
$$

Indeed every $z$ in the section has $T+t\le S$.

### 3.3. Reducing the double integral

The pointwise response for the pair $(x,y)$ with $M_{x,y}$ in the objective is at most $r(x)$ for $y<h$, and at most $r(x+y-h)$ for $y\ge h$. The latter follows from $j(x+y-h)\le j(x)+j(y)$ and price monotonicity. The first strip integrates to at most $h\|f\|^2/\eta$ by (6). The rest integrates to at most $\int_0^S t r(t)\,dt$, by the density bound and the substitution $t=x+y-h$.

Take $d=0.0099$. Then $d<a<2d<c$. Monotonicity gives $\int_0^{2d}(t-d)r(t)\,dt\le0$ by reflection around $d$. Using the exact density up to $c$ in (6) therefore gives

$$
\int_0^S t r(t)\,dt
\le\frac{d}{\eta}\|f\|^2+
\int_{2d}^c(t-d)r(t)\,dt+\int_c^S t r(t)\,dt.
$$

Apply (7). With $R=S-T$ the total pair response is bounded by the integral of $|f|^2 L(R)$, where

$$
L(R)=\frac{h+d}{\eta}+
\int_{2d}^{\min(R,c)}\frac{t-d}{\kappa(t-a)}\,dt+
\int_c^R\frac{t}{\kappa(t-a)}\,dt.
$$

Intervals whose upper endpoint is below the lower endpoint contribute zero.

### 3.4. The scalar comparison

Put $\delta=0.4999-S$. On $0\le R\le S$ one has

$$
L(R)\le\frac{(\delta+R)^2}{2}\le\frac{(b-T)^2}{2}.
$$

For $R\le 2d$, $\delta^2/2-(h+d)/\eta>0.0002$. In the middle interval the difference $g(R)=(\delta+R)^2/2-L(R)$ has second derivative at least 1. Hence $g(R)\ge g(r_0)-g'(r_0)^2/2$ for $r_0=0.084$. In the first integral the value at $r_0$ is
$(r_0-2d+(a-d)\log((r_0-a)/(2d-a)))/\kappa$. Using 2.63 as an upper bound for the logarithm gives $g(r_0)-g'(r_0)^2/2>0.00018$. For $R\ge c$ the derivative of the difference is positive since $\delta+c> c/(\kappa(c-a))$ and the right-hand side decreases as $c$ is replaced by a larger $R$. The [rational checker](auxiliary.py) verifies these comparisons using the first 21 terms of the exponential series as lower bounds at positive arguments.

Finally every trial satisfies

$$
2\langle f,EV\rangle-M(V)-\epsilon\|V\|^2
\le\int |f|^2(b-T)^2/2\,d\nu^{35}.
$$

Take $f=2EV/(b-T)^2$ on the retained support and let $\epsilon$ decrease to zero. This proves (4).
