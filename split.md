# Splitting the planted factors across a bilinear sum

**Hans Han · Conditional research draft · 15 December 2026**

Retain the hypothesis and notation of [the one-cell estimate](single_cell.md). The nonclassical input is [Hughes v1, Theorem 28, pp. 28–29](https://arxiv.org/pdf/2612.15815v1#page=28). Set $x=6N+1$, $\lambda=2\log\log x$, $B=Ne^{-\lambda}$, and

$$
W=\exp((\log\log(3N+1))^2),\qquad V=(3N)^{1/(2000\lambda)}.
$$

Write $g_{ij}$ for the count in cell $(i,j)$ restricted to positions where **every counted prime** lies in $(W,V]$. This condition includes the empty pair. In fact we obtain the lower bounds by counting only squarefree sides, each with exactly one additional prime above $\sqrt x$.

**Proposition.** There are fixed positive integers $K,C_0$ such that for all sufficiently large $N$, uniformly over $i,j\ge0$ with $2K-1\le t=i+j\le5\lambda$,

$$
g_{ij}\gg B\frac{(\lambda/2)^t}{i!\,j!}\lambda^{-C_0}.
\tag{1}
$$

The bound includes both axes in this range. It makes no assertion about the count at the origin.

## 1. A product of two coefficient functions

Fix $\kappa=1/20$ and use $X,L,Z,U,E,Q,w,\nu$ and the first $K$ bands as in [the earlier proof, §1](single_cell.md). Here $w=\exp((\log L)^2)$, $L=\log X$ and $\nu=\pm2$. Put $E'=X^{1/200}$, so $(E')^2=E$. Allow $b(s)$ in the comparison (2) there to have the form

$$
b(s)=b_1(s_1)b_2(s_2),
\qquad s=s_1s_2,
$$

where $s_1$ is the full $Z$-smooth part and $s_2$ is $Z$-rough. Both functions are bounded by one, each supported on integers at most $E'$ with all prime factors greater than $w$. In particular $s\le E$. We claim that for every fixed $A>0$ there is a fixed $K$ such that

$$
\sum_{X<n\le 2X} F(n+\nu)\sum_{sm=n}
 b(s)(\Lambda(m)-\Lambda_w(m))\ll XL^{-A}.
\tag{2}
$$

The estimate is uniform in these two functions and in $|\gamma|\le1$ defining $F$. We give the changes to the proof in full.

### The bilinear term

After insertion of $R(m)$ and Vaughan's identity as before, the last term has $m=dr$ with $d,r>U$ both $Z$-rough. Use the variables $j=s_1d$ and $k=s_2r$. Before any twist the second coefficient is

$$
\beta_k^0=\sum_{\substack{s_2r=k\\r>U\\P^-(s_2)>Z}}
 b_2(s_2)c_U(r)R(r),
$$

where $P^-(1)=+\infty$. Thus $k$ is $Z$-rough on its support, with $|\beta_k^0|\le 2L\tau(k)$ for $k\le 2X$. Truncate this coefficient to zero when its magnitude exceeds $L^C$. The discarded contribution, before separating $X<jk\le2X$, has absolute value at most

$$
4 L^{2-C}\sum_{X<n\le2X}\tau(n+\nu)\tau(n)^3.
$$

Indeed $|\beta_k^0|$ on the discarded set is at most $L^{-C}|\beta_k^0|^2$, each $n$ has at most $\tau(n)$ choices of $k$, and $\tau(k)\le\tau(n)$. By Cauchy–Schwarz and the fixed divisor moments in [§1](single_cell.md), the sum is $O(XL^{O(1)})$ with an absolute exponent. Fix $C$ sufficiently large in terms of $A$ to make the cost $O(XL^{-A})$.

The twisted coefficients on dyadic intervals are now

$$
\alpha_j=j^{iv}b_1(s(j))\mu(r(j))\mathbf1_{r(j)>U},
\qquad
\beta_k=k^{iv}\beta_k^0\mathbf1_{|\beta_k^0|\le L^C},
$$

where $s(j)$ is the $Z$-smooth part and $r(j)=j/s(j)$. The first coefficient follows from uniqueness of $s_1,d$ and is exactly admissible in Theorem 28. Its second coefficient condition uses only the support, interval and magnitude checks above. The two scales are at least $U/2>X^{1/6}$ and their product is comparable to $X$. Use the same Perron separation at height $X$ as before. Its error is still $X^{o(1)}$ since even the additional factor $\tau(k)$ is $X^{o(1)}$. Apply Theorem 28 with this $C$ and $D_*=A+6$ to obtain $K=K_0$, absorbing the $O(L^3)$ cost of separation and summation. This choice works for both shifts.

### The terms with a free divisor

The product $s$ is a single variable of size at most $E$ with a bounded coefficient. Thus the Rankin truncations, oddness restriction, modulus bound $EU^2E=X^{.42}$ and divisor weight bound $\tau_4(y)L^4$ in the Type I argument are unchanged. The extra issue in the low-conductor coefficients $V_r(Y)$ is a possible common factor of $s$ with either of the $Z$-rough variables $d,\ell$. The conductor bound $R_0<w$ still gives $(r,s)=1$.

For a pair of variables among $s,d,\ell,e$ with a common prime greater than $w$, the absolute cost in the coefficient sums is at most

$$
L^{O(1)}\sum_{p>w}\left(\sum_{\substack{j\le X\\p\mid j}}\frac1j\right)^2
\ll L^{O(1)}/w.
$$

This works for both the original and the separated totient denominators, by $j/\varphi(j)\ll L$ for $j\le X$ and the harmonic bounds for the other variables. It covers all possible overlaps since $s,d,\ell$ have no prime divisor at most $w$. Thus $s$ again separates with the factor $\sum_{s\le E,(s,Y)=1} b(s)/\varphi(s)$ or its logarithmically weighted version. All errors here remain negligible after the fixed power of $L$ from summing characters. The two rough sums and the comparison of the Euler factors for $Z,w$ now give (2) exactly as in [§1 and its appendix](single_cell.md).

## 2. Recovering the factorial scale

Take $A=24$ in (2) and its corresponding $K$. Put $d=\min(i,j)$, $D=\max(i,j)$, $l=D-K$. The range ensures $D\ge K$. Use $(\nu,X)=(2,3N)$ when $i\le j$ and $(-2,3N+1)$ otherwise. In both cases $W\ge w$ and all selected bands lie in $(W,V]$ eventually. Put

$$
\mathcal S=\{p:W<p\le V\}\setminus\bigcup_{a=1}^K\mathcal P_a.
$$

Any product of at most $5\lambda$ primes at most $V$ is at most $(3N)^{1/400}<E'$. Let $\gamma$ indicate the factorizations $h=cq$ of [§2](single_cell.md) with $c$ a squarefree product of $l$ primes from this new $\mathcal S$ and $q>\sqrt{x}$ prime. To plant exactly $d$ primes on the other side, sum (2) over $d_1+d_2=d$. Use $b_1$ indicating squarefree products of $d_1$ primes from $\mathcal S$ at most $Z$ and $b_2$ indicating products of $d_2$ distinct primes from $\mathcal S$ above $Z$. The empty product is allowed. Each $s$ occurs once. There are $O(\lambda)$ comparisons.

For fixed band product $a$ and $c$ put $u=ac$. Now $u\le X^{1/400}$, sufficient for the progression argument in [§2](single_cell.md). In particular $q$ in the indicated interval has size $\asymp X/u>\sqrt x$, and the moduli $se\le E^2$ are within the Bombieri–Vinogradov range at both endpoints. They determine $s,e$ uniquely since $e\mid P_w$ and the prime factors of $s$ exceed $w$. The distinct products $u$ have $\sum 1/u\ll L$. The truncation error on the model side and the cost of removing prime powers in the true sum are still negligible. All planted factors lie in $(W,V]$, and $p,q$ in the resulting representations $n=sp$, $n+\nu=acq$ are primes above $\sqrt x$. These representations are unique. Thus the earlier model estimate gives

$$
g_{ij}\gg \frac X{L^2}\sum_{\substack{a,c,s\\(s,ac)=1}}\frac1{acs}
-O(X L^{-20}).
$$

The band product has reciprocal mass $(\log 2+o(1))^K$. By Mertens' theorem,

$$
S=\sum_{p\in\mathcal S}p^{-1}
=\log\log V-\log\log W+O_K(1)
=\lambda/2-3\log\lambda+O_K(1).
$$

As in [§3](single_cell.md), collisions in the $d+l$ independent reciprocal-prime draws have probability $o(1)$. Thus the sum is $\gg S^{t-K}/(d!l!)$. Relative to $(\lambda/2)^t/(i!\,j!)$ this last expression has ratio

$$
\left(\frac{2S}{\lambda}\right)^{t-K}\left(\frac2\lambda\right)^K
\frac{D!}{(D-K)!}\gg \lambda^{-30-K}.
$$

Here $\log(2S/\lambda)=-6\log\lambda/\lambda+O_K(1/\lambda)$ and the factorial ratio is at least one. The error is absorbed uniformly by the Stirling estimate at the end of [§3](single_cell.md), since $-1+5-5\log10>-10$. This proves (1) with $C_0=30+K$.
