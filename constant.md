# The constant-scale joint bound and a narrower lower window

**Hans Han · Conditional research draft · 15 December 2026**

This note assumes [Hughes v1, Theorem 28](https://arxiv.org/pdf/2612.15815v1#page=28), as in [the split-coefficient comparison](split.md). Use the notation $B,\theta,\lambda,h_{ij}$ of [the table argument](lift.md). We show that for some fixed $t_0$, uniformly over $t_0\le i+j\le5\lambda$,

$$
h_{ij}\gg B\,\frac{\theta^{i+j}}{i!\,j!}.
$$

In particular this matches the classical upper bound in [§1](lift.md) up to a constant. This refinement uses small prime factors. We do not claim the additional preservation of prime labels from the split-coefficient argument here.

## Removing the small-prime restriction on the planted factors

Retain [the proof of the split comparison](split.md), but require $s_1$ to be odd in place of requiring its primes to exceed $w$. Also allow any $K$-subset of the available bands in place of the first $K$, as in the uniform statement of Theorem 28. The argument using the multiplicative large sieve is uniform too, because the selected products are always between $f$ and $\exp(K L^{1/4})$. The bilinear coefficient bounds and the form of each divisor convolution remain unchanged.

In the Type I argument split off only the two rough variables $d,\ell$. Coincidences with each other or with $s,e$ cost $O(L^{O(1)}/Z)$ by the same harmonic sum bound. They are coprime to the small conductor $r$. Keep the full factor $1/\varphi(se)$ and the condition $r\mid se$ in the remaining sums, including when $s$ and $e$ share factors. Thus the terms containing $D(Y)$ are still negligible. After extending the sieve sum by Rankin's estimate, the two remaining expressions to compare are

$$
C_y\sum_{s\le E}\sum_{\substack{e\mid P_y\\r\mid se,\ (se,Y)=1}}
\frac{b(s)\mu(e)}{\varphi(se)},\qquad y=Z,w.
$$

The Rankin estimate is valid since $1/\varphi(se)\le1/(\varphi(s)\varphi(e))$. For $y=Z$ write $e=e_0 f'$ with $e_0\mid P_w$, $f'\mid P_Z/P_w$. The condition $r\mid se$ is $r\mid se_0$ since $r<w$. Separating $f'$ from $se_0$ costs $O(L^{O(1)}/w)$ since all primes of $f'$ exceed $w$. The remaining factor relative to the model is

$$
\frac{C_Z}{C_w}\prod_{\substack{w<p\le Z\\p\nmid Y}}\left(1-\frac1{p-1}\right)=1+O(L/w).
$$

This proves the same comparison with the relaxed support.

## Summing disjoint choices of bands

Use $A=24$, $\kappa=1/20$ and the resulting fixed $K$. Put $t_0=2K-1$, $t=i+j$, $d=\min(i,j)$, $D=\max(i,j)$ and $l=D-K$. Among the first

$$
M=K+\lfloor .005\lambda/t\rfloor
$$

bands, choose any $K$-subset $T$. There are enough bands, since their number is $(.2/(2\log16)+o(1))\lambda$. Force one prime from each chosen band in $a$. Use the same prime pool for $s,c$,

$$
\mathcal S=\{p:10000<p\le X^{10^{-6}}\}\setminus\bigcup_{i=1}^M\mathcal P_i.
$$

As in [the split proof](split.md), sum over the possible numbers of the $d$ primes in $s$ on each side of $Z$. Restrict the two parts of $s$ and also $c$ to be at most $E'=X^{1/200}$. These are restrictions on separate coefficients. Each contributing $Y=acq$ determines $T$ uniquely since $c$ has no prime in the first $M$ bands and $q>\sqrt x$. Thus the resulting actual counts are disjoint, and the polynomially many comparisons in $\lambda$ still have combined error $O(XL^{-20})$.

For the model at $u=ac$ only moduli $se$ coprime to $u$ contribute. A modulus has at most $\tau(se)$ decompositions. Use the classical Bombieri–Vinogradov theorem for all moduli, since $se$ can have squares. To see that the weight is harmless, let $\Delta(q)$ denote the maximum absolute progression error at an endpoint $Y_0\asymp X/u$ for modulus $q\le X^{.02}$. The square of the weighted sum is at most

$$
\sum_q\Delta(q)\ \sum_q\tau(q)^2\Delta(q).
$$

The first factor admits any fixed power of log saving, and the second is $O(Y_0 L^5)$ by $\Delta(q)\ll Y_0 L/q$ and the elementary divisor moment bound. For $(s,u)=1$ the extended model factor satisfies

$$
C_w \sum_{\substack{e\mid P_w\\(e,u)=1}}\frac{\mu(e)}{\varphi(se)}
\gg\frac1{\varphi(s)}.
$$

Indeed each odd prime $p\le w$ gives density zero if it divides $u$, density $1/p$ if it divides $s$, and $1/(p-1)$ otherwise. The resulting product is bounded below by the old positive product. This justifies the same lower bound in terms of the sum of $1/(acs)$.

The reciprocal mass of $\mathcal S$ is $S=\theta-O(1+.005\lambda/t)$ by Mertens' theorem. More precisely $S=\theta-M\log2+O(1)$ uniformly, so $S>.49\lambda$ for large $X$. In $d+l$ independent draws weighted by $1/p$, the probability of a repeated prime is at most
$\binom{5\lambda}{2}S^{-2}\sum_{n>10000}n^{-2}<.01$.
Here the binomial notation with real argument means the quadratic polynomial. The expected log of the product is at most $(5\lambda/S)(10^{-6}L+O(1))<.00002L$. Markov's inequality thus leaves a fixed positive proportion with distinct primes and the product below $E'$. The separate restrictions on $s_1,s_2,c$ all hold there.

Consequently the reciprocal weight, summed over $T$, is

$$
\gg \binom MK \frac{S^{t-K}}{d!\,l!}\gg \frac{\theta^t}{i!\,j!}.
$$

Indeed $(S/\theta)^{t-K}\gg1$, $\binom MK\gg_K(\lambda/t)^K$ and $D!/(D-K)!\gg_K t^K$. The aggregate error is negligible by Stirling as in [the one-cell proof](single_cell.md). This proves the asserted bound.

## A narrower lower window for the count table

We now apply the constant-scale lower estimate
$h_{ij}\gg B\theta^{i+j}/(i!\,j!)$ for $t_0\le i+j\le5\lambda$ with fixed $t_0$. This stronger input uses small primes and does not by itself keep their labels. For any fixed $A>0$ the tensor construction in [lift, §4](lift.md) then permits every origin count up to $AB$ with both strips extending to order $\lambda-O_A(\sqrt\lambda)$. This refines the lower estimate for the table model alone. We give details because using only bounded interval discrepancy in the logarithmic potential would lose a factor $\sqrt{\log\lambda}$ in the width of the transition.

Use the density of [the table argument, §3](lift.md) with $s=1-C/\sqrt\theta$, $C\ge 4$ fixed (distinct from the coefficient $1-s$ in that argument) and large enough that $C^2/4-1>t_0$. Equivalently on $[a,b]$,

$$
f(v)=\frac2\pi\arccos\frac{1+v-s}{2\sqrt v}
$$

as follows by differentiation and the value at $b$. Set $F(y)=\theta\int_0^{y/\theta} f(u)\,du$. Use every $l\ge1$ with

$$
n_l=\lceil F(l+1/2)\rceil-\lceil F(l-1/2)\rceil=1 .
$$

The cap one makes all increments zero or one. Their sum is $2s\theta+O(1)$. The chosen integers are at least $a\theta-1/2$ and at most $b\theta+1/2<4\theta$. We claim the absolute bound

$$
|\ell_j|\ll C e^{-C^2/2}\frac{\theta^j}{j!}. \tag{4}
$$

For a selected node $j$, set $\phi(y)=\log(y/|y-j|)$ with grid value $\phi(j)=\log j$. Let $m_l=F(l+1/2)-F(l-1/2)$. Midpoint evaluation gives

$$
\sum_l m_l\phi(l)=\int_0^\infty f(y/\theta)\phi(y)\,dy+O(1).
$$

Indeed the central cell has bounded error by integrability of $\log|y-j|$. Off the central cell the sum of the suprema of $|\phi''|$ is bounded by summability of inverse squares. The linear Taylor terms over centered intervals have total error $O(1)$ since $|\phi'(l)|\le2$ there and $f$ has total variation at most two.

Put $E_l=\lceil F(l+1/2)\rceil-F(l+1/2)\in[0,1)$. The grid values $\phi(l)$ increase through $j+1$ and then decrease to zero. Summing by parts and removing the evaluation node, we get

$$
\begin{aligned}
\log|\ell_j|-\sum_l m_l\phi(l)
&=\sum_{l\ge1}E_l(\phi(l)-\phi(l+1))-\log j\\
&\le\log(j+1)-\log j-\sum_{l<j} E_l/l+O(1),
\end{aligned}
$$

since $\phi(l+1)-\phi(l)\ge\log(1+1/l)$ for $l<j$. The one-sided rounding therefore saves the half-logarithm in Stirling's formula if

$$
\sum_{l<j}\frac{E_l}{l}\ge\frac12\log j-\log C-O(1). \tag{5}
$$

For this put $H(y)=y-F(y+1/2)$ so $E_l=\{H(l)\}$. Restrict to $4C^2\le y\le \min(j,\theta/4)$. Here

$$
H'(y)=\frac2\pi\arcsin\left(\frac{y+1/2+C\sqrt{\theta}}{2\sqrt{\theta(y+1/2)}}\right)
\asymp \frac{C}{\sqrt y}+\sqrt{\frac y\theta},
$$

and $H'$ has at most two monotonicity intervals. On each dyadic interval $[D,2D)$, possibly cut short, replacing $\sum E_l/l$ by $\int\{H(y)\}\,dy/y$ costs $O(1/D+\sup H')$ by bounded variation. Indeed the number of jumps of the fractional part is at most one plus the total increment of $H$. In this integral replace $\{H\}$ by $1/2$. The replacement error is $O(1/(D\inf H'))$ by the bounded periodic primitive of $\{u\}-1/2$, integrating by parts on each monotonicity interval of $H'$ against $1/(yH'(y))$. The variation of that product is $O(1/(D\inf H'))$ there. The error bounds sum to $O(1)$ by the displayed estimates on $H'$. Since $j\le4\theta$, truncation at $\theta/4$ drops at most a constant from the logarithm. This proves (5), also when the interval is empty.

At the selected node write $v=j/\theta$. The potential in [that argument](lift.md) is constant on $[a,b]$. A node can be within $1/(2\theta)$ just outside either endpoint. There $|D'(v)|$ is bounded absolutely. Indeed from the Cauchy transform there, integrating outwards from $a$ gives an upper bound
$O((1+(1-s)/a)/\sqrt\theta)=O(1)$ since $v\ge a/2$ and $b-a\asymp1$. The upper endpoint is easier. Thus $\theta D(v)\ge C^2/2-O(1)$. Combining the midpoint estimate, (5) and Stirling gives (4).

Choose $C$ sufficiently large, depending on $A$ and the implicit constants of the two arithmetic bounds. The axes now cost at most a fixed small fraction of available mass by (4), and interior cells cost the square of the coefficient bound relative to their comparison weight. The same exact residual correction of [the table argument, §4](lift.md) with cutoff $t_0+1$ applies. This proves the asserted range. The estimate concerns the unrestricted counts and gives no extra preservation of individual prime labels.

## Finite checks

[The node program](window_check.py) uses floating point only to propose node sets. For each set it checks every interpolation coefficient relative to the factorial weight using integer products. For $\theta=100,225,400$, the maximum ratio is below $10^{-3}$ at $C=4$ and below $10^{-8}$ at $C=6$. These checks test the rounding construction, independently of any prime estimates.

~~~sh
python3 window_check.py
python3 -m unittest -v test_window_check
~~~
