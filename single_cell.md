# A conditional lower bound in every cell away from zero

**Hans Han · Conditional research draft · 15 December 2026**

Use the notation of [the aggregate model](width.md). Put $x=6N+1$, $\lambda=2\log\log x$. For $N/2<k\le N$, count distinct primes dividing $(6k-1)(6k+1)$ with square at most $6k+1$. Write $h_{ij}$ for the number of positions with $i$ counted primes on $6k-1$ and $j$ on $6k+1$, and put $h_t=\sum_{i+j=t}h_{ij}$.

**Proposition.** Assume Theorem 28 of [Scott D. Hughes, *Two-point Chowla and multiplicative functions at shifted primes*, arXiv:2612.15815v1](https://arxiv.org/pdf/2612.15815v1). For every fixed $0<v_0<5$ and $\varepsilon>0$, for all sufficiently large $N$, uniformly over nonnegative integers $i,j$ with $v_0\lambda\le t=i+j\le5\lambda$,

$$
h_{ij}\ \ge\ N e^{-\lambda}\frac{(\lambda/2)^t}{i!\,j!}e^{-\varepsilon\lambda},\qquad h_t\ \ge\ N e^{-\lambda}\frac{\lambda^t}{t!}e^{-\varepsilon\lambda}.
\tag{1}
$$

The same bounds hold if we only count positions with every counted prime in $(\exp((\log\log(3N))^2),\exp((\log(3N+1))^{1-2\kappa})]$, with $\kappa$ as selected below. All forced primes in §2 are in this interval and the other two prime factors are too large to be counted. The second inequality follows by summing the first at fixed $t$. It is important that either $i$ or $j$ may vanish. The cited manuscript is a recent preprint. We take its bilinear estimate as a hypothesis and do not certify its proof. The appendix derives the two Type I estimates used below from classical results. In particular the extension below requires the **coefficient class in Theorem 28**, beyond a direct application of the shifted-prime theorem. Nothing here estimates $h_0$ from below.

## 1. A comparison allowing a smooth factor on the prime side

Let the fixed shift be $\nu\in\{-2,2\}$ and $X$ a large integer. Write $L=\log X$. Choose a fixed $\kappa$ with $0<\kappa<1/12$, small enough that $-5\log(1-2\kappa)<\varepsilon/2$. Set

$$
Z=\exp(L^{1-\kappa}),\quad U=X^{1/5},\quad E=X^{1/100},
\quad Q=X^{9/20},\quad w=\exp((\log L)^2).
$$

Use the standard bands of Hughes with $c=2$, $\vartheta=1/4$, $w_i=16^{i-1}L^\kappa$ and $\mathcal P_i=\{p:e^{w_i}<p\le e^{2w_i}\}$. We use the first $K$ bands for a fixed $K$ supplied below. They exist for all large $X$ since $2w_K\le L^{1/4}$. Write $\mathcal A$ for products of one prime from each selected band. Let $\gamma$ be any function of positive integers with $|\gamma|\le1$, and put

$$
F(Y)=\sum_{\substack{ah=Y\\a\in\mathcal A}}\gamma(h),\qquad
C_y=\prod_{p\le y}(1-1/p)^{-1},\qquad
\Lambda_w(m)=C_w\mathbf1_{p\mid m\ \Rightarrow\ p>w}.
$$

Suppose $b(s)$ is bounded by one in absolute value, supported on $s\le E$ all of whose prime factors are in $(w,Z]$. For each fixed $A>0$ one can take $K$ depending only on $A,\kappa$ so that

$$
\sum_{X<n\le2X} F(n+\nu)
\sum_{sm=n} b(s)\big(\Lambda(m)-\Lambda_w(m)\big)
\ll X L^{-A}.
\tag{2}
$$

All estimates in (2) are uniform in $b,\gamma$. We give the adaptation of §3 of Hughes to justify the extra factor $s$. There is **no** application with a growing affine coefficient.

### Decomposition

Write $R(j)=\mathbf1_{p\mid j\Rightarrow p>Z}$. In the $\Lambda$ term insert $R(m)$. The omitted $m$ are prime powers of primes at most $Z$, hence contribute at most $EZ X^{o(1)}$ using $|F(Y)|\le\tau(Y)=X^{o(1)}$ and the possible exponents. Both sides may now be restricted to $n$ odd since $w>2$. For $m\ge X/E>U$, Vaughan's identity gives

$$
\begin{aligned}
\Lambda(m)R(m)
={}&\sum_{\substack{dk=m\\d\le U}}\mu(d)R(d)R(k)\log k\\
&-\sum_{\substack{d\ell k=m\\d,\ell\le U}}\mu(d)\Lambda(\ell)R(d\ell)R(k)\\
&+\sum_{\substack{dr=m\\d,r>U}}\mu(d)R(d)c_U(r)R(r),
\qquad c_U(r)=\sum_{\substack{\ell\mid r\\\ell>U}}\Lambda(\ell).
\end{aligned}
$$

In the last sum put $j=sd$. Since $s$ is $Z$-smooth and $d$ is $Z$-rough, this representation of $j$ is unique. With $s(j)$ the $Z$-smooth part and $r(j)=j/s(j)$, the coefficients after a Mellin twist are

$$
\alpha_j=j^{iv} b(s(j))\mu(r(j))\mathbf1_{r(j)>U},\qquad
\beta_r=r^{iv}c_U(r)R(r).
$$

These are admissible in [Hughes, §8, Theorem 28](https://arxiv.org/pdf/2612.15815v1#page=28), with the chosen $\nu=\pm2$, $\xi=1$ on the bands and $|\beta_r|\le L^2$. Both dyadic variables have scales at least $U/2>X^{1/6}$ and their product is comparable to $X$.

For clarity one can separate $X<jr\le2X$ exactly up to negligible error without any short-interval input. In each dyadic box meeting the interval, take $T=X$ and apply truncated Perron inversion at $X+1/2$ and $2X+1/2$ with real part $1/L$. The coefficient factors $(j/M)^{-1/L},(r/M')^{-1/L}$ on a box of scales $M,M'$ are removed by partial summation, as the theorem allows subintervals. The kernel costs $O(L)$ in absolute integral and the resulting twists have $|v|\le X$. At each endpoint $B$ the summed truncation error is

$$
\ll X^{o(1)}\sum_{n\asymp X}\min(1,1/|n-B|)=X^{o(1)}
$$

using $\tau(n)\tau(n+\nu)L=X^{o(1)}$. Thus $O(L^2)$ boxes cost at most $O(L^3)$ times the bilinear bound. Take Theorem 28 with $C=2$ and $D_*=A+6$ to fix $K=K_0$. The standard start eventually satisfies every fixed lower bound on $w_1/\log L$.

### The terms with a free divisor

Put $P_y=\prod_{2<p\le y}p$. On odd integers expand $R(k)=\sum_{e\mid k,\ e\mid P_Z}\mu(e)$, and expand $\Lambda_w(m)$ similarly with $P_w$ and multiplier $C_w$. Truncate both at $e\le E$. Here is an absolute error bound for this step. For $y\le Z$,

$$
\sum_{\substack{e\mid P_y\\e>E}}\frac1e
\le E^{-1/\log Z}\prod_{p\le Z}(1+p^{-1+1/\log Z})
\ll L^{O(1)}\exp(-L^\kappa/100).
$$

After discarding the condition on $F$, the sum of the nonnegative absolute divisor weights over $n$ is at most $X$ times this bound times a fixed power of $L$, by counting multiples of $sde$ or $sd\ell e$ or $se$. Each weight is at most $O(L^2)\tau_4(n)$, where $\tau_j$ counts ordered factorizations into $j$ factors. Cauchy–Schwarz restores $|F(n+\nu)|\le\tau(n+\nu)$ with a loss of half the exponential saving, using the fixed divisor moments $\sum_{n\le 3X}\tau_j(n)^k\ll X L^{O_{j,k}(1)}$. These follow for positive integer $k$ from $\tau_j^k\le\tau_{j^k}$ and the elementary divisor sum.

For the first sum use $\log k=\log(n+\nu)-\log s-\log d+O(1/X)$. The first logarithm splits into $\log a+\log h$ on $ah=n+\nu$. Divide these coefficients by $2L$ to fit the bounded functions of Hughes' Lemma 22, then restore this factor. The restriction to odd $n$ is imposed on $h$ by replacing $\gamma(h)$ with $\gamma(h)\mathbf1_{2\nmid h}$ since $a$ is odd. In these Type I terms the coefficient on $a$ may be arbitrary and bounded, as specified at the beginning of Hughes' §3.

The resulting sums are over $Y=n+\nu\in I=(X+\nu,2X+\nu]$ with $Y\equiv\nu\bmod y$ for moduli $y=sde,sd\ell e,se$ respectively. These are odd and at most $EU^2E=X^{.42}<Q$. Their weights $W_y$ combine the corresponding coefficients, with $|W_y|\le \tau_4(y)L^4$. For each resulting bounded form $F_1$, [Hughes, Lemma 22](https://arxiv.org/pdf/2612.15815v1#page=20) replaces the progression sum by

$$
\sum_{r\le R_0}\sum_{\psi\bmod r}^{*}\overline{\psi(\nu)}
\sum_{Y\in I}F_1(Y)\psi(Y)V_r(Y),\qquad
V_r(Y)=\sum_{\substack{r\mid y\\(y,Y)=1}}\frac{W_y}{\varphi(y)}
$$

with error $O(XL^{C_2}R_0^{-1/3})$ before restoring any external factor. Choose $R_0=L^B$ with $B>3(A+C_2+5)$, after fixing the divisor exponent. Both signs of the shift give the same coprimality requirement $(y,2)=1$. Eventually $R_0< w$ and $R_0\le\exp(L^\kappa/10)$ as required. Only odd $r$ need consideration.

### Comparison of the small-conductor coefficients

Uniformly in $Y,r$, the factor $s$ can be separated from the rest of $y$ in $V_r$ at cost $O(L^{O(1)}/w)$. In fact $r$ is coprime to $s$, and each rough variable $d,\ell$ is coprime to both $s,e$. The possible obstruction is $(s,e)>1$. The total of $1/\varphi(se)$ or $1/(\varphi(s)\varphi(e))$ over these pairs is

$$
\ll L^{O(1)}
\sum_{w<p\le Z}\left(\sum_{\substack{j\le E\\p\mid j}}\frac{1}{j}\right)^2
\ll L^{O(1)}/w
$$

by $j/\varphi(j)\ll L$ in the relevant ranges. The same argument permits separating $d,\ell$ in the second sum, with cost $O(L^{O(1)}/Z)$. Logarithms and the other harmonic sums cost only fixed powers of $L$. In particular, for terms without $\log s$ the new factor is

$$
B(Y)=\sum_{\substack{s\le E\\(s,Y)=1}}\frac{b(s)}{\varphi(s)}\ll L^{O(1)} .
$$

A term with $\log s$ has this extra logarithm in $B(Y)$.

Define $D(Y)=\sum_{d\le U,(d,Y)=1}\mu(d)R(d)/\varphi(d)$ and $J(Y)=-\sum_{d\le U,(d,Y)=1}\mu(d)R(d)\log d/\varphi(d)$. By Hughes' Lemma 23, $D(Y)$ and $J(Y)-C_Z$ are $O_H(L^{-H})$ for every fixed $H>0$. Thus the second sum and the $\log(n+\nu)-\log s$ part of the first are negligible since they contain $D(Y)$. For the $-\log d$ part and the model the two coefficients, up to $O_H(L^{-H})$, are $B(Y)$ times

$$
C_y\sum_{\substack{e\mid P_y\\r\mid e,\ (e,Y)=1}}\frac{\mu(e)}{\varphi(e)},
\qquad y=Z,\ w
$$

respectively. The $e$ cutoff was removed by the same Rankin estimate with $1/\varphi(e)$ in place of $1/e$, whose Euler factors are $1+p^{1/\log Z}/(p-1)$ and have product $L^{O(1)}$.

These expressions vanish simultaneously unless $r$ is squarefree and $(r,Y)=1$. Otherwise, as $r\le R_0<w$, the ratio of the two factors multiplying $B(Y)$ is

$$
\prod_{\substack{w<p\le Z\\p\nmid Y}}\left(1-\frac1{(p-1)^2}\right)
\prod_{\substack{w<p\le Z\\p\mid Y}}\frac{p}{p-1}
=1+O(L/w).
$$

The model coefficient has size $L^{O(1)}$, and $w$ exceeds every fixed power of $L$. Taking $H>A+2B+10$ after all factors are included absorbs $O(R_0^2)$ characters and $\sum_{Y\in I}|F_1(Y)|\ll XL$. This proves (2).

## 2. Using two independent sets of small prime factors

Take $A=20$ in (2). Put $d=\min(i,j)$ and $D=\max(i,j)$. Apply the comparison so that $n$ carries $d$ counted primes and $n+\nu$ carries $D$. More precisely, take

$$
(\nu,X)=
\begin{cases}
(2,3N)& i\le j,\\
(-2,3N+1)&i>j.
\end{cases}
$$

For $n,n+\nu$ both coprime to $6$, this gives exactly the block under study. Indeed, for $\nu=2$ one must have $n=6k-1$, and $3N<6k-1\le6N$ is equivalent for integer $k$ to $N/2<k\le N$. For $\nu=-2$ one must have $n=6k+1$, and $3N+1<6k+1\le6N+2$ is equivalent to the same range. Use the larger of the two thresholds for $X$ in (2). The bilinear theorem allows the same $K$ for both fixed shifts.

Define

$$
\mathcal S=\{p:w<p\le\exp(L^{1-2\kappa})\}
  \setminus\bigcup_{i=1}^K\mathcal P_i,\qquad
l=D-K .
$$

For all sufficiently large $X$, $D\ge t/2>K$, the selected bands lie in the indicated prime range, and any product of at most $5\lambda$ primes from that range is $X^{o(1)}<E$. Let $b(s)$ indicate squarefree products of $d$ primes from $\mathcal S$, including $s=1$ if $d=0$. Let $\gamma(h)$ indicate $h=cq$ where $c$ is a squarefree product of $l$ primes from $\mathcal S$ and $q>\sqrt{x}$ is prime. In $Y=ah=acq\le 2X+2$ this prime is unique for all large $X$ since the other factors are $X^{o(1)}$ and $q=X^{1-o(1)}$ on $I$. The bands are disjoint, and $c$ has no band prime. Thus every contributing $Y$ has a unique factorization of the stipulated kind and $F(Y)\in\{0,1\}$ on $I$.

We evaluate the model side by the prime number theorem in progressions on average. For fixed $a,c$ write $u=ac$. Since $u=X^{o(1)}$, the interval

$$
(X+\nu)/u<q\le (2X+\nu)/u
$$

already ensures $q>\sqrt{x}$. The truncated model in (2) is therefore a sum over $a,c,s$ and $e\mid P_w$, $e\le E$, with multiplier $C_w\mu(e)$, of the number of primes in this interval satisfying $uq\equiv\nu\bmod se$ and $uq$ odd. Oddness is automatic. When $(u,s)>1$ the progression is empty. Otherwise $(u,se)=1$ and the class is reduced. For fixed $u$, every modulus $se$ determines $s,e$ uniquely since $s$ has all prime factors above $w$. The moduli are $\le E^2=X^{.02}$, well within the Bombieri–Vinogradov range at either endpoint. Consequently the aggregate error for fixed $u$, including $C_w$, is $O_H((X/u)L^{-H})$ for each fixed $H>0$. One can use [Wu, Lemma 2.3](https://arxiv.org/pdf/0705.1652#page=6) with the outer variable supported at $1$. The products $u$ are distinct, so $\sum 1/u\ll L$. Extending the main-term sum on $e$ back to all $e\mid P_w$ costs $O_H(X L^{-H})$ by the Rankin estimate above.

The main term is at least a positive constant times

$$
\frac{X}{L}\sum_{\substack{a,c,s\\(s,ac)=1}}\frac{1}{acs},
$$

because $\varphi(se)=\varphi(s)\varphi(e)$, the logarithmic integral over the interval is $\gg X/(uL)$ and

$$
C_w\sum_{e\mid P_w}\frac{\mu(e)}{\varphi(e)}
=2\prod_{2<p\le w}\left(1-\frac1{(p-1)^2}\right)\gg1 .
$$

Return via (2) to $\Lambda$. Terms with $m=p^b$, $b\ge2$, contribute $\ll E X^{1/2} L^2$ since $F\le1$. Each remaining $n=sp$ has $p>\sqrt{x}$ and a unique $s$. Both $n$ and $n+\nu$ are coprime to $6$, so they correspond to a position of the required block by the choice of $(\nu,X)$. Each of the $d+l+K=t$ small primes has square below $6k+1$ and the two large primes have squares above $x$. The counts are exactly $d$ on $n$ and $l+K=D$ on $n+\nu$. The two integers are coprime since both are odd. Thus dividing by $\log(2X)$ gives

$$
h_{ij}\gg \frac{X}{L^2}\sum_{\substack{a,c,s\\(s,ac)=1}}\frac{1}{acs}
-O(XL^{-20}).
\tag{3}
$$

## 3. Retaining the exponential scale

By Mertens' theorem, $\sum_{a\in\mathcal A}1/a=(\log 2+o(1))^K$ and

$$
S=\sum_{p\in\mathcal S}\frac1p=(1-2\kappa+o(1))\lambda/2.
$$

Draw $d+l$ primes independently from $\mathcal S$ with probabilities $1/(pS)$. The collision probability is at most $\binom{d+l}2\sum_{p>w}1/(pS)^2=o(1)$. Since the two groups of primes may be ordered in $d!l!$ ways, the sum in (3) is $\gg S^{t-K}/(d!l!)$. Since $D\ge v_0\lambda/2$, the ratio $D!/(D-K)!\gg_{v_0,K}\lambda^K$. Hence uniformly in the stated range,

$$
\log\left(\frac{S^{t-K}}{d!l!}\frac{i!j!}{(\lambda/2)^t}\right)
\ge 5\lambda\log(1-2\kappa)-o(\lambda).
$$

By Stirling, $(\lambda/2)^t/(i!j!)\ge(\lambda/2)^t/t!\ge\exp((5-5\log 10-o(1))\lambda)$ throughout this range. The error in (3) is therefore negligible for our choice of $\kappa$, since $-1+5-5\log 10+5\log(5/6)>-9$ and $L^{-20}=\exp((-10+o(1))\lambda)$. As $5\log(1-2\kappa)>-\varepsilon/2$, constants and remaining subexponential losses are absorbed by the slack in (1). This proves the proposition under the stated inputs.

## Appendix. Classical inputs for the two Type I estimates

For completeness we derive the special cases of Hughes' Lemmas 22 and 23 used above. They require the classical multiplicative large sieve and the prime number theorem with a classical error term. Here the only input specific to the preprint that is left unproved is Theorem 28.

### The conductor cutoff

Write $f=\exp(L^\kappa)$, $S(\chi)=\sum_{Y\in I}F_1(Y)\chi(Y)$ and let $R<r\le2R$ denote a dyadic range of primitive conductors. For $1\le R\le Q$,

$$
\sum_{y\le Q}\frac{1}{\varphi(y)}
\sum_{\substack{\chi\bmod y\\R<\mathrm{cond}(\chi)\le 2R}} |S(\chi)|
\ll XL^3 (R^{-1}+f^{-1/2}).
$$

Indeed set $y=ry'$ and write $\chi(Y)=\psi(Y)\mathbf1_{(Y,y')=1}$ for a primitive character $\psi\bmod r$. Since $\varphi(y)\ge\varphi(r)\varphi(y')$, fix $y'$ at cost $\sum_{y'\le Q}1/\varphi(y')\ll L$. The coprimality condition splits over $Y=ah$. Split $a$ into dyadic ranges of scale $M$, at cost $O(L)$, where $f/2\le M\le X^{o(1)}$ and $h\le4X/M$. Separate $ah\in I$ by Perron inversion at half-integer endpoints with real part $1/L$ and height $X^3$, costing $O(L)$ in kernel norm and bounded coefficient factors. The $O(X^{-2})$ error per product is negligible even on summing over $y\le Q$. Cauchy–Schwarz and the multiplicative large sieve on the two factors give, per range and twist,

$$
\ll \frac1R\sqrt{(R^2+M)M (R^2+X/M)(X/M)}
\ll X(R^{-1}+f^{-1/2}),
$$

using $R\le X^{9/20}$.

For odd $y$, write $\Delta_R(y)$ for the terms of these conductors in the character expansion of the progression $Y\equiv\nu\bmod y$, including the factor $1/\varphi(y)$. The trivial bound is $|\Delta_R(y)|\ll XR\tau(y)/\varphi(y)$ by counting characters and using $\sum |F_1|\ll X$. Set $T=f^{1/10}$. For $R\le T$, Hölder gives

$$
\sum_{y\le Q,\ y\ \mathrm{odd}}\tau_4(y)|\Delta_R(y)|
\ll (X R L^{O(1)})^{1/3}(XL^3/R)^{2/3}
\ll XL^{O(1)}R^{-1/3}.
$$

Here the first factor uses $\sum_{y\le Q}\tau_4(y)^3\tau(y)/\varphi(y)\ll L^{O(1)}$, by the fixed divisor moment bound and partial summation. Treat $r>T$ as a single tail. Its absolute sum over $y$ is $\ll XL^4/T$ by the large sieve bound. Pointwise this tail is $\ll XT\tau(y)/\varphi(y)$ by subtracting all low conductors from the whole progression. Indeed the progression itself is bounded by $\sum_{a\in\mathcal A}(X/(ay)+1)\ll X/y$, since $a$ and $y$ must be coprime. The same Hölder argument applies. Summing proves the needed cutoff error $O(XL^{C_2} R_0^{-1/3})$, including the allowed $L^4$ weight. Regrouping the low conductors gives exactly $V_r(Y)$ above by character orthogonality.

### The two rough sums

For $D(Y)$ and $J(Y)$ put $a(d)=\mu(d)R(d)\mathbf1_{(d,Y)=1}/\varphi(d)$. Then $a=(n\mapsto\mu(n)/n)*u$ by Euler factors, where $u$ is multiplicative with

$$
u(p^j)=
\begin{cases}
p^{-j}&p\le Z\text{ or }p\mid Y,\\
-p^{-j}/(p-1)&\text{otherwise}
\end{cases}
\qquad(j\ge1).
$$

For $\sigma=1/(2\log Z)$, $\sum |u(v)|v^\sigma\ll L^{O(1)}$ by Mertens' estimate, since the extra primes $p>Z$ dividing $Y$ are $O(L)$ in number. Terms $v>\sqrt U$ thus cost $L^{O(1)}U^{-\sigma/2}$ in both truncated convolutions, allowing logarithmic weights. For smaller $v$ use

$$
\sum_{n\le U/v}\frac{\mu(n)}{n}=O_H(L^{-H}),\qquad
\sum_{n\le U/v}\frac{\mu(n)\log n}{n}=-1+O_H(L^{-H})
$$

for arbitrary fixed $H$ by the prime number theorem in its classical Möbius form and partial summation. The limiting constants are the value and negative derivative of $1/\zeta(s)$ at $1$. Hence $D(Y)$ and $J(Y)-\sum_v u(v)$ are negligible to all logarithmic orders. The Euler product for $\sum_v u(v)$ is $C_Z(1+O(L/Z))$ by the same local factors as in the comparison of $Z$ and $w$. This proves both estimates.
