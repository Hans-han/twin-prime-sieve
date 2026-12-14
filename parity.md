# A parity obstruction for the shifted composite statistic

## What the example establishes

Put $\lambda(n)=(-1)^{\Omega(n)}$, with multiplicities counted. Write $n=m+2$, so the prime test in the original statistic is on $m$. We construct a fixed set $\mathcal P$ of positive integers with the following properties.

- No two elements of $\mathcal P$ differ by two. Also, $m+2$ is composite for every $m\in\mathcal P$.
- For all fixed $\varepsilon>0$ and $A>0$, uniformly for odd $d\le x^{1-\varepsilon}$,

$$
\sum_{\substack{3\le n\le x\\d\mid n\\n-2\in\mathcal P}}\log n
=\frac{x}{\varphi(d)}+O_{\varepsilon,A}\left(\frac{x}{d(\log x)^A}\right).
\tag{1}
$$

- On each fixed layer of integers $n$ with $k$ prime factors, all at least $x^\alpha$ for fixed $\alpha>0$, the logarithmic weight in (1) has mean $2C_2(1+(-1)^k)$ up to a negligible **additive** error in the total. This applies to boxes restricting the individual prime factors as well. Here

$$
C_2=\prod_{p>2}\left(1-\frac{1}{(p-1)^2}\right).
$$

- For $a=0.118$ and $b=0.221$, the resulting composite statistic tends to a number between $1.4340088081981963059288$ and $1.4340088081981963059289$.

Taking $d=1$ and using partial summation gives $\#(\mathcal P\cap[1,x])\sim x/\log x$. The set has the size of the primes and reproduces the displayed divisor information, even with a level arbitrarily close to one. The [appendix](#appendix-average-distribution-in-all-reduced-progressions) also proves an averaged estimate over all reduced residue classes up to level $1/2-\delta$. The construction tests exactly which conclusions follow from the specified estimates. It makes no assertion about the truth of the twin prime conjecture.

## 1. Two distribution inputs

We use the classical Bombieri–Vinogradov theorem for primes and its following Liouville analogue. For every $B>0$,

$$
\sum_{q\le Y^{1/3}}
\max_{(c,q)=1}
\left|\sum_{\substack{j\le Y\\j\equiv c\bmod q}}\lambda(j)\right|
\ll_B \frac{Y}{(\log Y)^B}.
\tag{2}
$$

Here are the details of the second input. In [Granville and Shao, Theorem 1.1(b)](https://arxiv.org/pdf/1706.05710), take $f=\lambda$ and $g=\mu^2$. Their local Dirichlet series are $(1+p^{-s})^{-1}$ and $1+p^{-s}$. They are reciprocal, both functions are multiplicative and 1-bounded, and the coefficients of each negative logarithmic derivative have absolute value $\log p$ on $p^j$ and vanish elsewhere. Thus both functions belong to the required class $\mathcal C$. The prime restriction of $f$ is the negative prime indicator, which satisfies the required Bombieri–Vinogradov hypothesis.

The Siegel–Walfisz criterion for $f$ follows from the uniform exponential sum bound

$$
\sup_{\theta\in\mathbb R}
\left|\sum_{n\le Y}\lambda(n)e^{2\pi i n\theta}\right|
\ll_B Y(\log Y)^{-B}.
$$

This is a consequence of Davenport's estimate for $\mu$ and $\lambda(n)=\sum_{h^2\mid n}\mu(n/h^2)$, splitting at $h=Y^{1/4}$, also recorded in [Higher Moments for Polynomial Chowla, Corollary 2.2](https://doi.org/10.1093/imrn/rnaf097). Finite Fourier inversion gives the same bound for every individual progression. Subtracting the average over the reduced classes costs at most a factor two.

The theorem bounds discrepancy from the mean over reduced classes. To recover (2), use complete multiplicativity to write

$$
\sum_{\substack{n\le Y\\(n,q)=1}}\lambda(n)
=\sum_{h\mid q}\mu(h)\lambda(h)\sum_{j\le Y/h}\lambda(j).
$$

For $q\le Y^{1/3}$ the right side is $O_B(Y(\log Y)^{1-B})$, since $\sum_{h\mid q}1/h\le1+\log q$. The sum of $1/\varphi(q)$ up to $Y$ is $O(\log Y)$. Starting with two extra powers of logarithmic saving absorbs the reduced-class means. The range $Y^{1/3}$ is inside the theorem's range for every fixed saving exponent once $Y$ is sufficiently large.

For primes we use the same range, with $\pi(Y;q,c)-\pi(Y)/\varphi(q)$ in place of the inner sum in (2). The difference between $\pi(Y)$ and the number of primes coprime to $q$ costs at most $\omega(q)$ before division by $\varphi(q)$. When there are two large endpoints, we apply these estimates separately at each one.

## 2. A nonnegative model at scale X

For sufficiently large $X$ set

$$
L=\log\log X,\qquad z=X^{1/L^2},\qquad
P_z=\prod_{p\le z}p,\qquad V_z=\prod_{p\le z}(1-1/p).
$$

For $-1\le\eta\le1$ and $n\ge3$ define

$$
a_X(n)=\frac{1+\eta\lambda(n)}{V_z}\,
\mathbf 1_{(n-2,P_z)=1}.
\tag{3}
$$

Set $a_X(1)=a_X(2)=0$. At $\eta=1$ every prime $n$ gets weight zero. At every $\eta$ the integer $n-2$ receiving positive weight has no prime divisor at most $z$. Mertens' product theorem gives $V_z^{-1}\sim e^\gamma\log z$.

**Divisor estimate.** Uniformly for $X/2\le T\le X$ and odd $d\le X^{1-\varepsilon}$,

$$
\sum_{\substack{n\le T\\ d\mid n}}a_X(n)
=\frac{T}{\varphi(d)}+
O_{\varepsilon,A}\left(\frac{X}{d(\log X)^A}\right).
\tag{4}
$$

Write $n=dj$, $Y=T/d$. Impose oddness of $j$ exactly and use inclusion-exclusion for the odd primes $p\le z$ with $p\nmid d$. Primes dividing $d$ impose no restriction. For a squarefree product $r$ of the remaining odd primes, the simultaneous conditions $r\mid dj-2$ and $j$ odd give a single **reduced** class modulo $2r$. Before division by $V_z$ the weight is $1+\eta\lambda(d)\lambda(j)\ge0$. Consequently adjacent even and odd truncations of inclusion-exclusion give valid Bonferroni bounds.

Take truncation orders $K=\lceil C_A L\rceil$ and $K+1$. All moduli satisfy $2r\le 2z^{K+1}=X^{o(1)}\le Y^{1/3}$ for large $X$. Each occurs at most once in each truncation. Formula (2) bounds the total Liouville error by $O_{\varepsilon,B}(Y/(\log X)^B)$, uniformly in $d$. The constant part gives $Y/(2r)$ with total rounding error $O(z^{K+1})$. Omitting $n=1$ costs at most two before normalization.

For either of the products below, the sum $H$ of the local exclusion probabilities is at most $L+O(1)$ by Mertens' theorem. The gap between the two truncated main terms as a fraction of the unsifted total is bounded by

$$
\frac{H^{K+1}}{(K+1)!}\le
\left(\frac{eH}{K+1}\right)^{K+1}\ll_A(\log X)^{-A-4}
$$

on choosing $C_A$ large enough. The full product lies between the two truncations, by the same Bonferroni inequalities applied to independent events. Here $H=\sum_{2<p\le z,\ p\nmid d}1/p$. After division by $V_z$, the full main term becomes

$$
Y\prod_{\substack{p\le z\\p\mid d}}(1-1/p)^{-1}
=\frac{T}{\varphi(d)}\left(1+O\left(\frac{\log X}{z}\right)\right).
$$

The error comes from primes $p>z$ dividing $d$. It is smaller than every inverse power of $\log X$ even after allowing $d/\varphi(d)\ll\log X$. Taking $B>A+3$ proves (4). The estimate also holds on subintervals of $[X/2,X]$ by subtraction.

## 3. Prime-factor boxes

Let $\mathcal B$ consist of integers $3\le n\le T\le X$ whose ordered prime factors $p_1\le\cdots\le p_k$, with multiplicity, satisfy $p_i\in I_i\subseteq[X^\alpha,X]$. The intervals may depend on $X$. For fixed $k,\alpha>0$ and arbitrary $A>0$,

$$
\sum_{n\in\mathcal B}a_X(n)
=2C_2(1+\eta(-1)^k)\#\mathcal B
+O_{k,\alpha,A}\left(\frac{X}{(\log X)^A}\right).
\tag{5}
$$

Fix the first $k-1$ primes and write $h=p_1\cdots p_{k-1}$, with $h=1$ for $k=1$. The last prime $p$ lies in an interval with lower cutoff at least $X^\alpha$ and upper bound at most $X/h$. Empty intervals contribute nothing. All prime factors exceed $z$ once $X$ is large. The restriction at 2 is automatic. For an odd squarefree product $r$ of primes up to $z$, the condition $r\mid hp-2$ gives the single reduced class $p\equiv2\bar h\bmod r$.

Apply the preceding Bonferroni argument to primes in the interval. At each endpoint $Y\ge X^\alpha-1$, prime Bombieri–Vinogradov applies since $z^{K+1}\le Y^{1/3}$. The error for this prefix is $O_{\alpha,B}((X/h)(\log X)^{-B})$ before normalization, with $C_B$ chosen for that saving. The main term multiplies the ordinary prime count in the interval by $\prod_{2<p\le z}(1-1/(p-1))$. The sum of $1/h$ over ordered prefixes is at most $(1+\log X)^{k-1}$. Increasing $B$ absorbs this loss and $V_z^{-1}$. Finally,

$$
\frac{1}{V_z}\prod_{2<p\le z}\left(1-\frac{1}{p-1}\right)
=2\prod_{2<p\le z}\left(1-\frac{1}{(p-1)^2}\right)
=2C_2+O(1/z).
$$

This proves (5), including boxes with repeated prime factors. All errors are additive. The formula does not assert relative accuracy for boxes of exceptionally small mass.

## 4. A single set with no pairs at distance two

Fix one value of $\eta$ throughout this construction, taking $\eta=1$ for the headline example. We now remove both the dependence of the set on the final observation scale and the use of fractional inclusion weights. For $2^{j-1}<n\le2^j$ put $X=2^j$ and $t_n=a_X(n)/\log n$. Use $t_n=0$ on an initial finite segment so that $0\le t_n\le1/4$ everywhere. This is possible since $V_z^{-1}=O(\log X/L^2)$.

Starting with $r_n=0$ for $n\le0$, put

$$
r_n=\frac{t_n}{1-r_{n-2}},\qquad
B_n\sim\operatorname{Bernoulli}(r_n)\ \text{independently},\qquad
Y_n=B_n(1-B_{n-2}).
$$

Set $B_n=0$ for $n\le0$. Induction gives $0\le r_n\le1/2$. Independence gives $\mathbb E Y_n=t_n$, and $Y_nY_{n-2}=0$ identically. Define

$$
\mathcal P=\{n-2\mid n\ge3,\ Y_n=1\}.
$$

Thus $\mathcal P$ has no two elements differing by two. At $\eta=1$ each selected $n$ has even $\Omega(n)$, so $n$ is composite. The two exclusions concern different tests, since primality of $n$ here refers to the ordinary primes.

Within each residue class modulo 4 the variables $Y_n$ are independent, because distinct indices in that class use disjoint pairs of $B$ variables. On a dyadic block, for a fixed test set containing at most $N$ integers, Hoeffding's inequality in the four classes gives

$$
\Pr\left(
\left|\sum_{\text{test set}}(Y_n-t_n)\log n\right|
>4\sqrt{N}(\log X)^3
\right)\le8\exp(-2(\log X)^4).
$$

For divisor tests use the block up to any integer endpoint $T$ and $d\mid n$, with $N=\lfloor X/d\rfloor$, omitting empty sets. For box tests use $N=X$ and any integer endpoints for the intervals and block cutoff. For each fixed $k$ there are only polynomially many tests per block, since endpoints can be rounded to integers. The union bound and Borel–Cantelli give the simultaneous bounds on all sufficiently large blocks, almost surely. Intersect the probability-one events for all positive integers $k$. Fix any realization in this intersection.

To prove (1), discard blocks with $X\le x^{1-\varepsilon/2}$. Their total weight is at most $(x^{1-\varepsilon/2}/d)\log x$. On later blocks $d\le X^{1-\varepsilon/2}$, so the concentration error is smaller than $X/(d(\log X)^A)$ for each fixed $A$. Apply (4) to the part of each block below $x$ and sum geometrically. The discarded main term is negligible as well.

For (5) at global scale $x$, keep the same intervals $I_i\subseteq[x^\alpha,x]$ throughout. Blocks with $X\le x^{1/2}$ contribute $O(x^{1/2}\log x)$ in total. On the others $X\le 2x$ and $x^\alpha\ge X^{\alpha/2}$ for large $x$. Intersect each interval with $[X^{\alpha/2},X]$ and impose the actual block endpoints by subtraction. This leaves the test unchanged on that block. Use (5) with $\alpha/2$ and sum the concentration errors. Thus (5) holds at scale $x$ with $Y_n\log n$ in place of $a_x(n)$, with any fixed logarithmic saving. In particular, no change of global roughness threshold occurs at the dyadic boundaries.

## 5. The continuous layer masses

For $v>1$ set $B_1(v)=1$ with $B_1(1)=1$ by convention and for $k\ge2$ define

$$
B_k(v)=\frac{1}{k!}
\int_{\substack{t_i\ge1/v\\ t_1+\cdots+t_k=1}}
\frac{dt_1\cdots dt_{k-1}}{t_1\cdots t_k},
\qquad t_k=1-\sum_{i<k}t_i.
\tag{6}
$$

Use zero on empty domains. The last coordinate is eliminated, so this uses coordinate measure on the simplex. With $t_i=\log p_i/\log x$, the ordinary count for the layer is $(B_k(v)+o(1))x/\log x$. Symmetric interval restrictions have the corresponding restricted integral, provided their boundary has zero mass on the simplex. The one-prime layer can be evaluated separately.

For completeness, repeated prime factors cost $O(x\sum_{p\ge x^{1/v}}p^{-2})=o(x/\log x)$. Count ordered tuples, then divide by $k!$. For a fixed prefix of product $h$, the last prime has upper bound $x/h$. In this paragraph $t_k=1-\sum_{i<k} t_i$ is the maximum exponent allowed by the product constraint. On the domain $t_k\ge 1/v$, the prime number theorem gives a uniform upper-end main term $x/(h\,t_k\log x)$. Away from the endpoint $t_k=1/v$, the lower cutoff has negligible relative effect. Restricting the last exponent to an interval keeps this main term when $t_k$ is interior and gives a negligible term outside the closure. The prime reciprocal measures $\sum_{p\ge x^{1/v},\,p\le x}p^{-1}\delta_{\log p/\log x}$ converge weakly to $dt/t$ on $[1/v,1]$ by partial summation. A strip of width $\delta$ around any boundary hyperplane of zero mass contributes $O_v(\delta)$ in the limit, since $1/t_k\le v$. This proves (6) by letting $\delta$ decrease to zero. Formula (5) multiplies each ordinary layer by $2C_2(1+\eta(-1)^k)$ in the weighted count.

Separating a smallest prime gives, for $k\ge2$ and $v>2$,

$$
B_k(v)=\int_{1/v}^{1/2}
\frac{B_{k-1}((1-t)/t)}{t(1-t)}\,dt,\qquad
B_k'(v)=\frac{B_{k-1}(v-1)}{v-1}.
$$

Indeed there are $k$ choices for the smallest coordinate, and rescaling the others by $1-t$ contributes $(1-t)^{-1}$. Boundary values in the integral have no effect. Hence for $v>1$

$$
f_0(v)=\sum_{k\ \mathrm{even}} B_k(v),\qquad
F_0(v)=\sum_{k\ \mathrm{odd}} B_k(v),\qquad
v\omega(v)=F_0(v)+f_0(v).
$$

Here the sums start at $k=1$. The functions $f_0,F_0$ are normalized linear sieve functions. Extend them to $0<v\le2$ by $f_0=0$, $F_0=1$. Above 2 they obey $f_0'(v)=F_0(v-1)/(v-1)$ and $F_0'(v)=f_0(v-1)/(v-1)$. The last identity with Buchstab's function follows from the sum of the recurrences.

## 6. Comparison with the sieve inputs

Normalize weighted shifted counts by $2C_2 x/\log x$. For $0<a\le b<1-a$, count $n\le x$ with least prime factor at least $x^a$. Call the resulting limiting mass $R_\eta$. Also count the same integers with an extra factor $N(n)/2$, where

$$
N(n)=\sum_{x^a\le p<x^b}v_p(n).
$$

Call this second limiting mass $A_\eta$. In the even model $\eta=1$, the simplex identities give

$$
R_1=2f_0(1/a),\qquad
A_1=\int_a^b \frac{F_0((1-t)/a)}{t(1-t)}\,dt .
$$

Marking one factor leaves an odd number of factors, which explains $F_0$ in the second formula. At $\eta=-1$ interchange $f_0$ and $F_0$. Intermediate models interpolate linearly.

The functions $f_0(s)/s$ and $F_0(s)/s$ are respectively nondecreasing and nonincreasing. To see this, define $\rho(u)=F_0(u+1)-f_0(u+1)$ for $u\ge0$. It equals 1 on $[0,1]$ and solves $u\rho'(u)=-\rho(u-1)$ for $u>1$. Therefore $u\rho(u)=\int_{u-1}^u\rho(w)\,dw$ for $u\ge1$, ruling out a first zero. Put $f(s)=f_0(s)/s$ and $F(s)=F_0(s)/s$. For $s>2$,

$$
sf'(s)=F(s-1)-f(s),\qquad sF'(s)=f(s-1)-F(s).
$$

On $2<s\le3$ the respective signs are positive and negative. A first vanishing of either derivative after 3 contradicts $F(s)>f(s)$ and the two monotonicities up to that point.

It follows that for **every** $b<D\le1$,

$$
\frac2D f_0(D/a)\le R_\eta\le\frac2D F_0(D/a),
$$

$$
\int_a^b \frac{f_0((D-t)/a)}{t(D-t)}\,dt
\le A_\eta\le
\int_a^b \frac{F_0((D-t)/a)}{t(D-t)}\,dt .
$$

These are simultaneous comparisons for one model at fixed $\eta$. At $D=1$ the even model attains the lower endpoint for $R$ and the upper endpoint for $A$. This is an algebraic comparison at the endpoint. Estimate (1) itself assumes a fixed positive loss in the exponent of the level.

For any fixed nonnegative combination of the factor boxes in (5), the model's coefficient after dividing out $2C_2$ is at most 2. Thus it respects a box upper bound with coefficient $2/D$, including $3.5$ at $D=4/7$. This comparison concerns the resulting upper inequalities. It does not assert the underlying switched distribution theorems for an arbitrary replacement of the primes.

## 7. Value of the composite statistic

Take $a=0.118$, $b=0.221$ and $w(n)=\max(1-N(n)/2,0)$. Restrict both sums to **ordinary composite** $n\le x$ with least prime factor at least $x^a$. Define

$$
K_{\mathcal P}(x)=\frac{\log x}{2C_2}
\frac{\sum_n w(n)\mathbf 1_{n-2\in\mathcal P}}{\sum_n w(n)}.
$$

In the numerator the outside factor $\log x$ can be replaced by an inside weight $\log n$ at a cost $o(x/\log x)$ before division by the denominator. Below $x/(\log x)^4$ use the trivial bound. Above it the two logarithms have ratio $1+o(1)$, and the weighted sum is $O(x/\log x)$ by (5) and (6).

Only two, three and four factors can occur with positive composite weight, since $5b>1$ and $a+4b>1$. Let $M_k$ be the integral (6) at $v=1/a$ with weight $w$ inserted and let $M=M_2+M_3+M_4$. Equivalently,

$$
M_k=B_k(1/b)+\frac12\int_a^b
\frac{B_{k-1}((1-t)/b)}{t(1-t)}\,dt,\qquad 2\le k\le4.
$$

The two terms respectively count zero and one medium prime factor. The latter factor is unique. For example, with $h(t)=\log((1-t-b)/b)/(t(1-t))$,

$$
M_3=\frac13\int_b^{1-2b}h(t)\,dt+\frac12\int_a^b h(t)\,dt.
$$

In the first integral any of the three prime factors can be marked, giving the divisor three. Equations (5) and (6) give the limit

$$
\lim_{x\to\infty}K_{\mathcal P}(x)
=1+\eta\frac{M_2-M_3+M_4}{M}.
$$

In particular the even model has

$$
K_{\rm even}=2-\frac{2M_3}{M},\qquad
1.4340088081981963059288\le K_{\rm even}
\le1.4340088081981963059289.
$$

The companion program <code>twin_cert.py</code> supplies the rational interval calculation. This limit exceeds $4/3$ and the strengthened sufficient threshold $1.35308061$ from [the main argument](argument.md). For the two-layer sample the same calculation gives $2M_2/M_{23}$ at its own parameters, approximately 1.51796.

## 8. Scope of the obstruction

The even model satisfies (1), the stated rough and marked inequalities, and the nonnegative box upper bounds, while having zero prime layer and zero pairs at distance two. Those inputs alone cannot force a positive twin count or the proposed small upper limit for the composite statistic. In particular, increasing just the level in these inequalities cannot resolve the parity ambiguity.

The selected integers need not be primes. Their divisor averages in (1) refer to the single shifted class $m\equiv-2\bmod d$. The argument supplies neither arbitrary-class equidistribution at level one nor estimates for general bilinear correlations involving the primality of $m$. A proof using further properties of actual primes can evade this example. The construction gives no bound on the true composite statistic beyond the inputs being tested.


## Appendix. Average distribution in all reduced progressions

The same construction can also reproduce a Bombieri–Vinogradov estimate with a fixed loss in the exponent. For every fixed $0<\delta<1/2$ and $A>0$, it can satisfy

$$
\sum_{d\le x^{1/2-\delta}}\,
\max_{(c,d)=1}\,\max_{0\le T\le x}
\left|
\sum_{\substack{3\le n\le T\\n-2\equiv c\bmod d}}
Y_n\log n-\frac{T}{\varphi(d)}
\right|
\ll_{\delta,A}\frac{x}{(\log x)^A}.
\tag{7}
$$

Here $d$ may also be even. This extra estimate addresses a different question from (1), which reaches much larger moduli for one residue class.

First use the scale-dependent weight (3), take $X/2\le T\le X$ fixed and put $Q=X^{1/2-\delta}$. For $n-2\equiv c\bmod d$, every prime dividing $d$ is already excluded from $n-2$. Put $\nu=2$ for odd $d$ and $\nu=1$ for even $d$. For odd $d$ impose $n$ odd by the reduced class $1\bmod 2$. For even $d$ this restriction follows from $(c,d)=1$. Apply the same Bonferroni truncations as in Section 2 to the remaining **odd** primes up to $z$ that do not divide $d$. For a squarefree product $r$ in the truncations, $(d,r)=1$. The congruences

$$
n\equiv c+2\bmod d,\qquad n\equiv2\bmod r,\qquad n\equiv1\bmod\nu
$$

give a single class modulo $\nu dr$. The constant part contributes $T/(\nu dr)+O(1)$. The full main term after division by $V_z$ is

$$
\frac{T}{\nu dV_z}
\prod_{\substack{2<p\le z\\p\nmid d}}(1-1/p)
=\frac{T}{\varphi(d)}\left(1+O\left(\frac{\log X}{z}\right)\right).
$$

The parity factor $1/\nu$ cancels the local factor at 2 in $V_z$ exactly when $d$ is odd. Rounding costs $O(Qz^{K+1}/V_z)$ in total. Summing the truncation errors costs at most one additional power of $\log X$ by $\sum_{d\le Q}1/d\ll\log X$. All these errors admit arbitrary logarithmic savings.

For the Liouville part let $h=(c+2,d)$. The class modulo $\nu dr$ has greatest common divisor $h$ with $\nu dr$, since $r$ is odd and coprime to $d$. On writing $n=hj$, the new variable $j$ lies in a reduced class modulo $q=\nu(d/h)r$. Complete multiplicativity removes $\lambda(h)$ up to sign. Bound the maximum over $c$ by summing over all $h\mid d$ and using a maximum over reduced classes for $j$.

For each $h\le Q$ and $\nu\in\{1,2\}$, put $U=T/h$. Then

$$
q\le 2Qz^{K+1}/h\le U^{1/2-\delta/2}
$$

for sufficiently large $X$, uniformly in $h$ and $T$. Indeed $z^{K+1}=X^{o(1)}$, $U\ge X/(2h)$ and $h\ge1$. In particular $\log U\gg\log X$. At fixed $h,\nu$, each $q$ arises from at most $\tau(q)$ pairs $(d,r)$ by factoring $q/\nu=(d/h)r$. Put

$$
E(q,U)=\max_{(b,q)=1}
\left|\sum_{\substack{j\le U\\j\equiv b\bmod q}}\lambda(j)\right|.
$$

The proof of (2) works throughout $q\le U^{1/2-\delta/2}$. For each fixed $B$ this range lies within the [Granville–Shao Theorem 1.1(b)](https://arxiv.org/pdf/1706.05710) range $\sqrt U/(\log U)^{B'}$ for the required $B'=B'(B)$, once $X$ is sufficiently large. The reduced-class mean is still negligible since every divisor of $q$ is at most $\sqrt U$. In this range $E(q,U)\le 2U/q$. The Cauchy–Schwarz inequality gives, with sums over this range,

$$
\sum_q \tau(q)E(q,U)
\le\left(\sum_q E(q,U)\right)^{1/2}
\left(2U\sum_q\frac{\tau(q)^2}{q}\right)^{1/2}
\ll_{\delta,B} U(\log U)^{2-B/2}
$$

for every fixed $B$. We used $\tau(q)^2\le\tau_4(q)$, where $\tau_4$ counts ordered factorizations into four positive integers. Summation over $\nu,h$ and division by $V_z$ lose at most two more powers of $\log X$. Increasing $B$ gives the required bound for each fixed endpoint.

For the maximum over endpoints in $[X/2,X]$, take a mesh of step at most $X/(\log X)^{A+5}$ and $O((\log X)^{A+5})$ points. Sum the fixed-endpoint estimates with a sufficiently large saving exponent. Since the counts are nondecreasing, interpolation costs at most the step times $\sum_{d\le Q}1/\varphi(d)\ll\log X$. Subtraction gives the same bound for partial dyadic blocks.

In Section 4 add all reduced residue classes and all partial-block endpoints to the polynomial list of test sets. The random variables are still $Y_n\log n$ with expectation $a_X(n)$ in each sufficiently large block, with the same independence within each class modulo 4. Use $N=\lfloor X/d\rfloor+1$. The concentration error summed over $d\le Q$ after taking the maxima is $O(\sqrt{XQ}(\log X)^3)$. Finally, for the global moduli in (7), discard blocks with $X\le x^{1-\delta}$. The discarded contribution and the corresponding main terms sum to $O((x^{1-\delta}\log x+x^{1/2-\delta})\log x)$ by elementary progression counting. On all later blocks $x^{1/2-\delta}\le X^{1/2-\delta/2}$. Apply the block estimate with loss $\delta/2$ and sum geometrically. This proves (7) for the same fixed realization satisfying (1) and (5).
