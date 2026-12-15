# A sparse integer set with a gap of 168 and the expected statistics at every longer range

**Hans Han · Research draft**

## What the construction tests

Can one deduce a gap of at most 166 from strong distribution in reduced residue classes, the correct small-prime exclusions and the predicted frequency of pairs at distance 168? Here is an obstruction. A single set of integers can satisfy all these tests and avoid *every* positive distance up to 166. In fact the same set can realize the Hardy–Littlewood main terms for all tuples whose shifts are mutually more than 166 apart. The comparison does not impose the full arithmetic conditions on the selected integers that hold for primes.

Use natural logarithms. For integer $D\ge1$ fixed, call a set of shifts $B$ separated if $|b-b'|>D$ for every two distinct members. Put $r=|B|$ and $\nu_p(B)=|B\bmod p|$. For $d\ge1$ write

$$
\mathfrak S_d(B)=
\prod_{p\mid d}(1-1/p)^{-r}
\prod_{p\nmid d}\frac{1-\nu_p(B)/p}{(1-1/p)^r}.
$$

At $d=1$ this is the [Hardy–Littlewood singular series](https://www.pnas.org/content/pnas/113/31/E4446.full.pdf#page=3). The product converges, possibly to zero, since for fixed $B$ all sufficiently large primes have $\nu_p(B)=r$.

## Theorem

There is a fixed set $\mathcal A\subset\{2,3,\ldots\}$ with distinct elements at distance greater than $D$. On every sufficiently large dyadic block $[X,2X)$ each element of $\mathcal A$ is coprime to every prime at most

$$
z_X=\exp((\log X)^{1/3}).
$$

Write $Y(m)=\mathbf1_{\{m\in\mathcal A\}}$ and $w(m)=Y(m)\log m$. For every $A>0$, as $X$ tends to infinity through powers of two,

$$
\sum_{\substack{n\in I\\ n\equiv a\bmod d}}
 \prod_{b\in B} w(n+b)
=\frac{|I|}{d}\mathfrak S_d(B)
+O_{A,D}\!\left(\frac{X}{d(\log X)^A}\right).\tag{1}
$$

This holds simultaneously for all integer subintervals $I\subset [X,2X)$, where $|I|$ counts integers, and all

$$
1\le d\le X\exp(-\sqrt{\log X}),\qquad
B\subset[0,X]\cap\mathbb Z,\qquad 1\le r\le\log\log X,
$$

provided $B$ is separated and $\gcd(a+b,d)=1$ for every $b\in B$. For nonseparated $B$ the left side vanishes identically. The error in (1) is absolute in the stated normalization.

For $B=\{0\}$ the main term is $|I|/\varphi(d)$. For $D=166$, all sufficiently large members are odd, so consecutive distances are at least 168. At $d=1$, $B=\{0,168\}$ the series is

$$
2C_2\prod_{\substack{p\mid168\\ p>2}}\frac{p-1}{p-2}
=\frac{24}{5}C_2,\qquad C_2=\prod_{p>2}\left(1-\frac1{(p-1)^2}\right).
$$

Indeed the odd prime divisors are 3 and 7. Consequently $\#(\mathcal A\cap[X,2X))\sim X/\log X$, and the number of pairs at distance 168 starting there is asymptotic to $(24/5)C_2 X/\log^2 X$. The logarithmic weights may be removed in these two examples since each log equals $\log X+O(1)$. Every such pair is consecutive in $\mathcal A$. The liminf of its successive gaps is exactly 168.

## 1. One process on the entire integer axis

At each integer $m$ place independent variables $S_m$ and $U_m$, with $S_m$ Bernoulli of mean $1/(D+1)$ and $U_m$ uniform on $[0,1]$. All variables at different integers are independent. First retain a point if

$$
J_m=S_m\prod_{j=1}^D(1-S_{m-j})=1,\qquad
\rho=\mathbb E J_m=\frac{1}{D+1}\left(\frac D{D+1}\right)^D.
$$

Two retained points cannot lie within $D$. For separated point sets, all the corresponding tests are independent because their seed intervals are disjoint. The same seeds run across block boundaries.

Let $X_m$ be the dyadic left endpoint with $X_m\le m<2X_m$ for $m\ge2$. Define $V_X=\prod_{p\le z_X}(1-1/p)$. By [Mertens' estimates](https://math.mit.edu/classes/18.785/2021fa/ProblemSet9.pdf#page=2), $V_X\asymp(\log X)^{-1/3}$. For all sufficiently large blocks set

$$
Y(m)=J_m\,
\mathbf1_{\{p\nmid m\ \text{for all primes }p\le z_{X_m}\}}\,
\mathbf1_{\{U_m\le 1/(\rho V_{X_m}\log m)\}}.
$$

The last threshold tends to zero. Set $Y=0$ in the finitely many earlier blocks. Thus $\mathbb Ew(m)$ is precisely $V_{X_m}^{-1}$ at a surviving position of the deterministic small-prime sieve, zero otherwise. For separated $B$, the expectation of the product in (1) factors.

## 2. Counting the deterministic exclusions

Put $L=\log\log X$. Split $I$ at each point $2X-b$ with $b\in B$. Each of the at most $r+1$ resulting intervals $I'$ has a constant choice $X_b\in\{X,2X\}$ for the dyadic block of each $n+b$. On this interval put

$$
B_p=\{b\in B:p\le z_{X_b}\},\qquad
u_p=|B_p\bmod p|,\qquad
R=\prod_{b\in B}V_{X_b}^{-1}=\exp(O(L^2)).
$$

When $p\mid d$ no exclusion applies by the reduced residue assumption. For each $p\nmid d$ up to $z_{2X}$ the forbidden set for $n$ is $-B_p\bmod p$. For a group of such primes $T$, the Chinese remainder theorem counts simultaneous forbidden events in the progression as

$$
\frac{|I'|}{d}\prod_{p\in T}\frac{u_p}{p}
+O\!\left(\prod_{p\in T}u_p\right).
$$

Apply the adjacent Bonferroni truncations of orders $K-1,K$ with $K=2\lceil L^3\rceil$. In the model product, the gap is bounded by

$$
\frac{1}{K!}\left(\sum_{p\le z_{2X}}\frac{u_p}{p}\right)^K
\le \left(\frac{O(L^2)}{K}\right)^K,
$$

by Mertens and $r\le L$. Even multiplied by $R$ this is smaller than $(\log X)^{-A}$ for every fixed $A$. Total residue counting error before normalization is at most $(1+r z_{2X})^{K+1}=\exp(o(\sqrt{\log X}))$. This remains negligible after multiplication by $R$ and summation over pieces, since $X/d\ge\exp(\sqrt{\log X})$. Thus the expectation has main coefficient

$$
R\prod_{\substack{p\le z_{2X}\\p\nmid d}}(1-u_p/p).
$$

For $p\le z_X$ these are the exact local factors in $\mathfrak S_d(B)$. For larger $p$ compare both products to 1 in their tails. An exceptional prime divides $d\prod_{b<b'}(b'-b)$, so at most $O((1+r^2)\log X)$ primes are exceptional. For $p>z_X$ the log of either local factor is $O(r/p)$ at exceptional primes and $O(r^2/p^2)$ otherwise, including when only a subset $B_p$ is active. Indeed at a nonexceptional prime $u_p=|B_p|$, canceling the linear term. Both log tails are therefore $O((1+r^3)\log X/z_X)$. The common initial product is bounded above by $R$, so the absolute coefficient error beats every inverse log power, including when that initial product vanishes. Summing over $I'$ proves (1) in expectation.

## 3. Simultaneous realization

For fixed $B$ the random summand indexed by $n$ uses variables at the sites in $\bigcup_{b\in B}[n+b-D,n+b]$. Two indices whose site sets are disjoint have independent summands. Overlap forces a difference of indices of the form $b-b'+j$ with $|j|\le D$. A greedy coloring therefore uses at most $C=1+(2D+1)r^2$ colors, and within each color the summands are mutually independent. Each lies in $[0,M]$, $M=(\log(3X))^r=\exp(O(L^2))$.

The progression contains at most $2X/d$ terms. By [Hoeffding's inequality](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf), using threshold $X/(Cd(\log X)^A)$ in each color and taking a union bound, the probability of total deviation above $X/(d(\log X)^A)$ is at most

$$
2C\exp\!\left(-\frac{X/d}{C^2 M^2(\log X)^{2A}}\right).
$$

For large $X$ the magnitude of the negative exponent is at least $\exp(\tfrac12\sqrt{\log X})$. There are at most $\exp(O((L+1)\log X))$ choices of all data combined, including intervals, progressions and sets of shifts. The total failure probability is summable over dyadic blocks. Borel–Cantelli and the countable intersection over positive integer $A$ give a single realization satisfying (1). No independence between blocks is needed.

## 4. What fails in the prime sieve

For example let $q$ be any prime with $z_X<q\le X\exp(-\sqrt{\log X})$. The class $a=0\bmod q$ for $B=\{0\}$ was excluded by the reduced residue hypothesis. In fact the same proof gives

$$
\sum_{\substack{X\le n<2X\\q\mid n}}w(n)
=\frac Xq+O_{A,D}\!\left(\frac{X}{q(\log X)^A}\right)
$$

simultaneously for all such $q$. No sieving prime for this block divides $q$, so all local sieve factors cancel. Include these extra tests in the same union bound. Every integer on the left is composite, and true primes contribute zero. This discrepancy occurs at moduli of size $X^{o(1)}$, for example a prime between $z_X$ and $2z_X$.

The construction respects the actual small divisors of selected positions through $z_X$. It does not remove every large divisor from a selected position. In a Selberg sieve square, the implication that a prime target has trivial divisor coordinates below the support bound is essential. The model fails that implication. Moreover (1) concerns unweighted progression sampling apart from the displayed log factors. It does not assert the first-moment scores of a particular 37-shift sieve or bound its normalized endpoint cost. Thus the obstruction is to an inference from these specific distribution tests alone, and leaves genuine prime estimates open.
