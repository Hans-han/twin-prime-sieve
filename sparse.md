# Sparse joint factor counts at distance two

**Hans Han · Conditional research draft · 15 December 2026**

Let $X$ tend to infinity through integers, $L=\log X$, $\theta=\log L$, and set

$$
C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right),\qquad
M_{ij}=\frac{X}{L^2}\frac{\theta^{i+j}}{i!\,j!}.
$$

Write $A_-(n),A_+(n)$ for the counts of distinct prime divisors of $n,n+2$, respectively, whose squares do not exceed $n+2$. Use odd integers $X<n\le2X$ throughout. Let $\omega$ count distinct prime divisors and $\Omega$ count with multiplicity.

**Conditional theorem.** Assume [Hughes, arXiv:2612.15815v1, Theorem 28](https://arxiv.org/pdf/2612.15815v1#page=28). Uniformly for nonnegative integers $i,j$ with $t=i+j\to\infty$ and $t=o(\theta)$,

$$
\begin{aligned}
\#\{n:(A_-(n),A_+(n))=(i,j)\}&\sim 2C_2 M_{ij},\\
\#\{n:(f(n),g(n+2))=(i+1,j+1)\}&\sim 2C_2 M_{ij},
\end{aligned}
\tag{1}
$$

where $f,g$ can independently be either $\omega$ or $\Omega$. The formulas remain valid upon imposing coprimality of both integers to $6$, or requiring both integers to be squarefree, or both restrictions. Uniformity means along every sequence satisfying these conditions on $t$. The proof gives relative error $O(t/\theta+e^{-\delta t})$ for a fixed $\delta>0$.

For the [joint table](lift.md) choose $X=3N$ and require coprimality to $6$. Then $n=6k-1$ with $N/2<k\le N$. The first line gives, for $x=6N+1$,

$$
h_{ij}\sim \frac{6C_2N}{\log^2 x}
\frac{(\log\log x)^{i+j}}{i!\,j!}.
$$

The prefactor uses the interval length $3N$ and the local factor $2C_2$. The change from $X$ to $x$ in the logarithms has relative effect $1+O(1/L)$ here. Summing on a diagonal of fixed total $t$ in the same range gives $h_t\sim6C_2N(2\log\log x)^t/(t!\log^2 x)$.

**Prime-axis corollary.** For $k\to\infty$, $k=o(\theta)$ and $g\in\{\omega,\Omega\}$,

$$
\#\{X<p\le2X:\ p\ {\rm prime},\ g(p+2)=k\}
\sim 2C_2\frac{X}{L^2}\frac{\theta^{k-1}}{(k-1)!}. \tag{2}
$$

For this corollary alone it is enough to assume [Hughes v1, Theorem 12](https://arxiv.org/pdf/2612.15815v1#page=5). In (1) use $f=\Omega$, $i=0$, $j=k-1$. The distinction between $\omega$ and $\Omega$ is essential when using the condition $f(n)=1$ to express primality exactly.

**Comparison and limitations.** [Hughes v1, Corollary 11](https://arxiv.org/pdf/2612.15815v1#page=4) gives a shifted-prime asymptotic with multiplicity for $(k-1)/\log\log X$ in compact subsets of $(0,3)$. Its analytic factor at zero is $2C_2$. Its stated asymptotic range does not reach the sparse limit in (2). The remark following Theorem 12 already explains how to count prime cofactors on fixed products of bands. We use that input, a rule for picking the first occupied bands, and an upper bound on all discarded positions. See also [Ford's Hardy–Ramanujan type upper bound](https://www.ford126.web.illinois.edu/wwwpapers/HR_shift.pdf) for shifted primes. No claim of priority is made. The recent bilinear input has not been independently proved here. None of the asymptotics covers fixed $t$, in particular $t=0$ or $k=1$.

## 1. A typical set of factorizations

Write $d=\min(i,j)$ and $D=\max(i,j)$. Use the orientation $n,n+\nu$ with $\nu=2$ for $i\le j$ and $\nu=-2$ otherwise, so that the first coordinate has target $d$. For the negative shift use $X<n\le2X$ again, displacing the desired interval by two integers at each end at a cost $O(1)$. In either orientation take the common square cutoff at the larger member.

Set $\kappa=1/20$, $Z=\exp(L^{1-\kappa})$, $w=\exp((\log L)^2)$, $E'=X^{1/200}$, $E=(E')^2$ and $V=X^{10^{-6}}$. Use all bands $\mathcal P_b=(\exp(w_b),\exp(2w_b)]\cap\mathbb P$ of [the split comparison](split.md), with $w_b=16^{b-1}L^\kappa$ and $2w_b\le L^{1/4}$. There are $\asymp\theta$ bands, each of reciprocal prime mass $\log2+o(1)$ uniformly. All lie in $(3,V]$ eventually. Take the fixed integer $K$ for exponent $24$ in the comparison, enlarging the threshold on $X$ so that $D\ge K$.

Consider factorizations

$$
n=s_1s_2 p=sp,\qquad n+\nu=acq=uq
\tag{3}
$$

with primes $p,q>\sqrt{3X}$ and the following conditions.

* The products $s,u$ are squarefree with exactly $d,D$ prime factors respectively, all in $(3,V]$.
* The first $K$ occupied bands of $u$ in increasing order each contain just one prime of $u$. Their product is $a$, and $c=u/a$. There is no restriction on occupation after the last selected band.
* The $Z$-smooth and $Z$-rough parts $s_1,s_2$ of $s$ and the factor $c$ are each at most $E'$.

These factorizations are unique, satisfy $(s,u)=1$, and give both sets of statistics in (1). Conversely the conditions on factor size in (3) are automatic if both products of counted primes are at most $V$, the integers are squarefree, all counted primes exceed $3$, and the first $K$ occupied bands on the larger-count side satisfy the stated rule. In fact the uncounted part on each side must then be a single prime of size $\gg X/V$. We next show that these conditions discard little mass.

## 2. An upper sieve for the exceptions

Let $a_1,a_2$ be the actual two counts of eligible distinct prime factors in the chosen orientation. For now assume $a_1+a_2\le t+2$. Use $Y=3X$ and the longest prefix of the eligible primes in increasing order with product $b\le\sqrt Y$. Write $l_1,l_2$ for the numbers from the two sides in this prefix and $m_i=a_i-l_i$ for the deficits in this section. The sides are coprime since they are odd. If there is a next prime $p\le Y^{1/4}$ set $r=\lfloor\log Y/\log p\rfloor$, $y=Y^{1/r}$. Otherwise take $r=3$, $y=Y$. Then $m_1+m_2\le 2(r+1)$, and $r\ge4$ implies $b>Y^{1/4}$.

The [prefix sieve](resolution.md) applies unchanged with odd $n$ and primes starting at $3$. For clarity, for a prescribed prefix and prescribed assignment to the sides there is one class modulo $2b$. Every odd prime outside $b$ below $Y^{1/(16(r+1))}$ must avoid the two roots. Group these primes in successive square-root intervals as in that proof and use the even Bonferroni degrees $2+2h$ for group $h\ge0$. Their expanded moduli are at most $Y^{1/8}$, the total counting error is $O(Y^{1/8}\log Y)$ per class, and the product of the group bounds is at most a constant times the product of local avoidance probabilities. This gives

$$
\ll \frac{X}{L^2}(r+1)^2\prod_{p\mid b}\frac1{p-2}.
\tag{4}
$$

If a specified prefix prime $p$ must occur squared on its assigned side, the same estimate gains $1/p$ provided $p\le L^{10}$. Indeed the class is now modulo $2bp$, still leaving $\gg\sqrt X/L^{10}$ candidates, which absorbs the same counting error. Repeated primes above $L^{10}$ over the entire interval cost $O(X/L^{10}+\sqrt X)$ by summing over square divisors.

For $r\ge4$ multiply (4) by $(b/Y^{1/4})^{64/\log y}\ge1$. For $r=3$ use no multiplier. Define $E_3=1$, $E_r=e^{-16r}$ for $r\ge4$, and weights $v_p=p^{64/\log y}/(p-2)$ for $r\ge4$, $v_p=1/(p-2)$ otherwise. These have

$$
\sum_{3\le p\le y}v_p\le\theta+O(1),\quad
\sum_{3\le p\le y}v_p\frac{\log p}{L}\ll1,\quad
\sum_{3\le p\le y}v_p/p\ll1 .
$$

The first follows by $p^{64/\log y}-1\ll\log p/\log y$ and Mertens' estimates. Summing over assignments by ordered draws, then dividing by $l_1!l_2!$, bounds a specified prefix size at this scale by

$$
\ll \frac X{L^2}(r+1)^2 E_r
\frac{\theta^{l_1+l_2}}{l_1!l_2!}.
\tag{5}
$$

Forcing a specified side's prefix to have $\sum_{p}\log p/L$ bounded below by a fixed positive constant gains a factor $O(l_i/\theta)$ by the second sum. Forcing the sum of products $(\log p/L)(\log q/L)$ over ordered distinct primes on that side to be bounded below gains $O(l_i(l_i-1)/\theta^2)$. Both gains apply simultaneously on different sides. These assertions follow by expanding the nonnegative sums before dropping the distinctness condition in the ordered draws.

### Exceptions for the eligible counts

Take $(a_1,a_2)=(d,D)$. If a prefix is incomplete, (5) relative to $M_{ij}$ costs $\ll (r+1)^2 E_r(t/\theta)^{m_1+m_2}$. Summing gives $O(t/\theta)$ since the number of possible deficits is polynomial in $r$ and $t/\theta<1/2$ eventually. Full prefixes have $r=3$. The product exceeding $V$ on either side, an occurrence of $3$, and a repeated small prime each cost $O(t/\theta)$ in relative units, by (4), the three weight estimates, and the preceding gains. For repeated primes above $L^{10}$ the raw bound is negligible since $M_{ij}\ge X/L^2$ eventually.

For the band rule use $D$ independent draws on odd primes up to $Y$ with weights $1/(p-2)$ normalized by their sum $\theta+O(1)$. Partition the ordered bands into $K$ groups of nearly equal size. Each group has draw probability bounded below by a fixed positive constant, so the probability of fewer than $K$ occupied bands is $O(e^{-\delta t})$ for some fixed $\delta>0$. A multiple hit among the first $K$ occupied bands has probability $O_K(D/\theta)$. Indeed delete one draw from such a multiple hit. Its band is still among the first $K$ occupied bands of the remaining draws. Conditionally on the others, the probability that a specified draw lands in those bands is $O_K(1/\theta)$. Sum over the deleted index. The same estimates bound the weighted exceptional sums in (5) by the ordered-draw argument. Thus the eligible count differs from the number in (3) by at most

$$
O\big(M_{ij}(t/\theta+e^{-\delta t})\big).
\tag{6}
$$

### Exceptions for ordinary factor counts

An integer $m$ in the range with $m/\operatorname{rad}(m)>X^{1/10}$ is divisible by a square $a^2$ with $a>X^{1/20}$, since $2\lfloor e/2\rfloor\ge e-1$ for each prime exponent $e$. These integers cost $O(X^{19/20}+\sqrt X)$ and may be removed.

Let $k_1=d+1,k_2=D+1$ be the required ordinary counts, and put $b_i=k_i-1$. For each side let $\epsilon_i=1$ if there is no prime above the eligibility cutoff, and zero otherwise. If the required ordinary statistic is $\Omega$, let $z_i$ be its excess over the number of distinct factors. For $\omega$ set $z_i=0$. Thus

$$
a_i=b_i+\epsilon_i-z_i .
$$

On a side with $\epsilon_i=1$, the sum of $\log p/L$ over eligible primes is at least $.89$ for large $X$, and each term is at most $.51$. If no primes are omitted from the prefix on this side, the sum of ordered distinct two-factor products is at least $.89(.89-.51)$. If one is omitted, the prefix sum is at least $.38$. Hence (5) gains a factor $O(((b_i+1)/\theta)^{(2-m_i)_+})$ on this side, where $(v)_+=\max(v,0)$.

For $\rho_i=(b_i+1)/\theta<1/2$ the factorial cost relative to the target on each side is

$$
\frac{\theta^{l_i}/l_i!}{\theta^{b_i}/b_i!}\le
\rho_i^{z_i+m_i-\epsilon_i}.
$$

This holds also for $l_i=b_i+1$, with equality then. Combining with the preceding gains gives exponent $z_i+\max(1,m_i-1)$ when $\epsilon_i=1$, and $z_i+m_i$ otherwise. Summing the resulting geometric bounds over all nonnegative deficits and excesses and over both indicators costs $O((t+1)/\theta)$ once the all-zero case is omitted. The factor $(r+1)^2 E_r$ is summable. The all-zero case has the required eligible counts, so (6) handles its exceptions. This proves the same reduction to (3) for all four ordinary count choices. The upper sieve arguments in this section use only classical estimates.

## 3. Counting the typical set

Use [the split comparison](split.md) with [the extension allowing odd small factors](constant.md) and exponent $24$. For every $K$-subset $T$ of the bands take $\mathcal A_T$ to be products selecting one prime per band of $T$. In the coefficient on $h=cq$ require $q>\sqrt{3X}$ prime, $c\le E'$ squarefree with $D-K$ factors from $(3,V]$ and no factor in any band of index $\le\max T$. The band condition makes $T$ exactly the set of the first $K$ occupied bands. For $s$ sum over the split of its $d$ prime factors between its $Z$-smooth and $Z$-rough parts, imposing the restrictions of (3) independently on each. The resulting coefficients satisfy the cited comparison. The $O(\theta^{K+1})$ comparisons have total error $O(XL^{-22})$ eventually.

Thus the sum of $\log p$ over (3) equals the model with $\Lambda_w$ replacing $\Lambda$, to this error. Indeed $sp\in(X,2X]$ implies $p>\sqrt{3X}$ automatically. Terms in the von Mangoldt weight from higher powers cost $\ll E\sqrt X L^2$ by counting those powers, and the choice of $T,a,c,q$ is unique when it exists. If $d=0$, this step follows directly from [Hughes v1, Theorem 12](https://arxiv.org/pdf/2612.15815v1#page=5) with $\xi=1$ and the indicator on $h=cq$, taking its own fixed $K$ for exponent $24$. Its range of $w$ includes our choice for large $X$.

For each fixed $u=ac\le X^{1/200+o(1)}$, the prime $q$ ranges over $((X+\nu)/u,(2X+\nu)/u]$, already above $\sqrt{3X}$. Each $u$ occurs at most once in the combined sum. Expanding the odd-prime model on the other side gives the congruence $uq\equiv\nu\bmod se$ with $e\mid P_w=\prod_{2<p\le w}p$. It is empty unless $(se,u)=1$. Truncate at $e\le E$ as in [the Type I argument](single_cell.md) and apply Bombieri–Vinogradov over all moduli $se\le X^{.02}$, retaining nonsquarefree moduli as in [the constant-scale calculation](constant.md). For clarity the total weight per modulus is bounded by $C_w\tau(se)$ at fixed $u$. Cauchy–Schwarz and the trivial progression bound absorb the divisor weight at a fixed log-power cost. Both the tail removed at the start and that restored in the main term cost $O_H(XL^{-H})$ for arbitrary fixed $H$ by the Rankin bound in that argument, using $\sum_{u}1/u\ll L$.

The logarithmic integral on the $q$ interval equals

$$
\frac X{uL}\left(1+O\left(\frac{1+\log u}{L}\right)\right).
$$

For $(s,u)=1$ the remaining model factor is exactly

$$
C_w\sum_{\substack{e\mid P_w\\(e,u)=1}}\frac{\mu(e)}{\varphi(se)}
=\frac{2 C_2(w)}{s}
\prod_{\substack{p\mid su\\p\le w}}\frac{p-1}{p-2}
\prod_{\substack{p\mid s\\p>w}}\frac{p}{p-1},
\tag{7}
$$

where $C_2(w)$ is the defining product for $C_2$ up to $w$. At an odd prime $p\le w$ the factor from summing over $e$ is $1$ when $p\mid u$, $1-1/p$ when $p\mid s$, and $1-1/(p-1)$ otherwise. The prime 2 contributes the displayed factor 2. In particular $C_2(w)=C_2(1+O(1/w))$.

To evaluate the sum, draw $d$ and $D$ primes from $(3,V]$ independently with individual weights $1/p$ or those weights multiplied by the local factors on the right of (7) for the corresponding side. Either total mass is $\theta+O(1)$. The cost of a repetition among all $t$ picks is $O(t^2/\theta^2)$ by summability of $1/p^2$. The expected total of $\log p/L$ over the picks is $O(t/\theta)$ by Mertens' theorem. Consequently the probability of exceeding any of the cutoffs on $s_1,s_2,c$ is $O(t/\theta)$. The band-rule exception has probability $O(t/\theta+e^{-\delta t})$ as before, decreasing $\delta$ if needed. Every valid pair $s,u$ is obtained by exactly $d!D!$ orderings. The total weight with the local factors is therefore

$$
\frac{\theta^t}{d!\,D!}\left(1+O(t/\theta+e^{-\delta t})\right).
$$

The logarithmic integral's relative error contributes only $O((1+t)/\theta)$ on this scale, by the same expected logarithm bound. The same calculation bounds weighted model sums with an extra factor $(1+\log s)/L$ by $O((1+t)/\theta)$ times the main scale. To justify this last comparison on the actual side multiply the smooth and rough coefficients separately by $\log s_1/L$ and $\log s_2/L$ and add the two comparisons, including the unweighted $1/L$ term. These are bounded coefficients and all errors above still apply. For $d=0$ no extra comparison is needed. Since on (3) one has $\log p\asymp L$ and $|\log p-L|\ll 1+\log s$, this permits division by $L$ with relative error $O((1+t)/\theta)$ in the aggregate. Thus (3) contributes $2 C_2 M_{ij}$ with the stated error. Combining with (6) and the ordinary-count reduction proves (1) and (2).

The term $e^{-\delta t}$ comes from configurations with too few occupied bands for this argument. It does not vanish when $t$ is fixed. In particular, formally inserting $t=0$ in the leading term has no predictive force in the proof.

## 4. Extending the stated range of the shifted-prime formula

The prime-axis argument above used only Theorem 12 of Hughes v1 in addition to classical results. The reduction from (2) to a cumulative formula in the same sparse regime gives

$$
\#\{p\le x:g(p+2)=k\}\sim
2C_2\frac{x}{(\log x)^2}\frac{(\log\log x)^{k-1}}{(k-1)!}
\qquad(k\to\infty,\ k=o(\log\log x)).
\tag{8}
$$

Here $p$ always denotes a prime. Indeed apply (2) with $X=\lfloor x/2^l\rfloor$, $l\ge1$, down to $X\ge\sqrt{x}$. Up to $O(\log x)$ endpoint discrepancies this omits $O(\sqrt x)$ possible primes, negligible against $x/\log^2 x$. The same $k$ satisfies the sparse conditions uniformly over these blocks. After division by the proposed main term each fixed block contributes $2^{-l}+o(1)$, and every block is bounded by a constant times $2^{-l}$ since $\log X\ge(\log x)/2$ and $\log\log X\le\log\log x$. Summing proves (8).

Assume additionally [Hughes v1, Corollary 11](https://arxiv.org/pdf/2612.15815v1#page=4). Write $y=\log\log x$, $\alpha=(k-1)/y$, and let $G$ be the Euler product defined there. For any fixed $0<\varepsilon<3$, the formula

$$
\#\{p\le x:\Omega(p+2)=k\}
\sim \frac{\pi(x)}{\log x}
\frac{y^{k-1}}{(k-1)!}\frac{G(\alpha)}{\Gamma(1+\alpha)}
\tag{9}
$$

then holds uniformly along every sequence with $k\to\infty$ and $k\le(3-\varepsilon)y$. For if the ratio failed to tend to one, a bad subsequence would contain a further subsequence on which $\alpha\to a\in[0,3-\varepsilon]$. For $a>0$ the cited corollary applies. For $a=0$ use (8), the prime number theorem, and continuity of $G$ at zero with $G(0)=2C_2$. This continuity follows also from local uniform convergence of its Euler product near zero, since the first-order terms in $1/p$ cancel. The last argument pertains to $\Omega$ only.

## Finite checks

The [test module](test_sparse.py) verifies the local identity (7) over all $3^6$ placements of six small primes, including primes common to $s$ and $e$. It also checks the first-occupied-band decomposition by exhaustive enumeration, the deletion argument for a nonuniform product law, and the factorial exponents in the ordinary-count upper bound. These tests concern the finite identities. The prime estimates and limiting arguments need the proof above.

~~~sh
python3 -m unittest -v test_sparse
~~~
