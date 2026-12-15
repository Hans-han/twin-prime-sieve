# Simultaneously matching many 37-shift scores with no gap below 168

**Hans Han · Research draft**

The single-window marginal example in [the geometric check](gaps.md) admits a global extension. One can use **one fixed set of integers** for overlapping translates, different admissible tuples, and many different nonnegative weighting schemes. At width 168 its endpoint cost achieves the smallest value compatible with the score and the absence of short gaps, up to errors smaller than any fixed inverse log power.

## 1. Statement

Let $U$ be any fixed subset of the positive integers coprime to the product of the primes up to 37. Additional deterministic exclusions are allowed. Fix

$$
0\le\delta\le1/36,\qquad P=1+\delta,\qquad u=P/37.
$$

For each sufficiently large dyadic $X$, prescribe at most $X^C$ tests, with fixed $C$. A test consists of a 37-element set $\mathcal H\subset[0,X]\cap\mathbb Z$ and a probability mass function $\pi$ on the integers in $[X,2X)$, supported on translates $n+\mathcal H\subset U$. Assume the weights are diffuse in the explicit sense

$$
\sum_n\pi(n)^2\le X^{-\eta}
$$

for some fixed $\eta>0$. The tests and $U$ are chosen before the construction. Write $\langle f\rangle_\pi=\sum_n\pi(n)f(n)$.

**Theorem.** There is a single set $\mathcal B\subseteq U$ with every positive gap at least 168 such that, writing $I_h(n)=\mathbf1_{\{n+h\in\mathcal B\}}$ and $Z=\sum_{h\in\mathcal H}I_h$, simultaneously for all prescribed tests and every fixed $A>0$,

$$
\langle I_h\rangle_\pi=u+O((\log X)^{-A}),\qquad
\langle Z\rangle_\pi=P+O((\log X)^{-A}).
$$

For a test of diameter 168 let $L,R$ be its extreme shifts. Then also

$$
\langle I_L I_R\rangle_\pi=\delta+O((\log X)^{-A}),\qquad
\langle\mathbf1_{\{Z=0\}}\rangle_\pi=O((\log X)^{-A}).
$$

Constants and the starting scale may depend on the fixed parameters and the chosen realization. The same $P$ is used for every test. The theorem can therefore match several *lower* score requirements by choosing a common $P$ strictly exceeding all of them when their maximum is below $37/36$.

The pointwise identity for a diameter-168 test in this model is $Z=1+I_LI_R-\mathbf1_{\{Z=0\}}$. Thus $\delta$ is the least limiting cost possible at this score under the no-short-gap constraint. The result concerns these particular weighted statistics. It does not simultaneously impose the progression estimates of a different model, the true prime density, or every divisor restriction on genuine primes.

## 2. Arithmetic slots and a random periodic rule

Every interval of diameter at most 166 contains at most 36 members of $U$. Otherwise any 37 of them would miss zero modulo each prime up to 37 and automatically miss a residue at every larger prime, contradicting the [exhaustive width check](tuples.py). Elements of $U$ are odd, so the same holds for diameter 167. An interval of diameter 168 contains at most 37 members by deleting its last integer. A supported translate of diameter 168 therefore consists of exactly 37 consecutive elements of $U$ in their natural order.

Let $j(m)=\#\{a\in U:a\le m\}$. As a preliminary experiment, choose a period $M$ equal to 36 with probability $36\delta$ and 37 otherwise. Choose a uniform residue $c\bmod M$ and retain the elements of $U$ with $j(m)\equiv c\bmod M$. Two members within 166 have a positive rank difference at most 35, so both cannot be retained. The marginal is

$$
\frac{36\delta}{36}+\frac{1-36\delta}{37}=\frac{1+\delta}{37}.
$$

In a supported diameter-168 translate the ranks of the endpoints differ by 36. The endpoints are both kept with probability $36\delta/36=\delta$, and at least one of the 37 sites is kept. To obtain a single realization that works for all diffuse tests, we now localize this rule.

## 3. A common local choice for nearby sites

Independently at every positive integer $k$ draw a continuous uniform priority, and a pair $(M_k,c_k)$ with the preceding law independent of the priorities. For all sufficiently large $m$ put

$$
b_m=\lceil\exp(\sqrt{\log m})\rceil,\qquad W_m=[m-b_m+1,m]\cap\mathbb Z.
$$

Denote the site of highest priority in $W_m$ by $a(m)$. Call $m$ active if $a(m)$ lies outside the first and last 170 positions of $W_m$. Discard the finitely many early sites. Include an active $m\in U$ in $\mathcal B$ precisely when $j(m)\equiv c_{a(m)}\bmod M_{a(m)}$.

For large $m,m'$ at distance at most 168 we have $|b_m-b_{m'}|\le1$, by the derivative of $\exp(\sqrt{\log t})$ tending to zero. Their window boundaries differ by at most 169. If both sites are active, each winning priority belongs to the other window as well. The winners must coincide, almost surely. Hence close active sites use the same period and residue, and distances below 168 are impossible.

Each site fails to be active with probability $340/b_m$ by uniformity of the maximum. Conditional on the priorities the winning pairs still have the specified distribution. A single site in $U$ thus has inclusion probability $u+O(1/b_m)$. Two endpoints of a supported diameter-168 translate have joint probability $\delta+O(1/b_n)$, by the common winner when both are active. The probability of an empty translate is $O(1/b_n)$ by the pointwise identity. This controls the expectations of all the displayed weighted statistics.

## 4. Concentration

For $m\in[X,3X]$, let $b_*=\lceil\exp(\sqrt{\log(3X)})\rceil$. For each translate $n$ the statistics use random inputs only in the union of 37 windows of length at most $b_*$. The dependency graph of the translate summands has maximum degree at most $37^2(2b_*+1)$, since two windows can meet only at one of those bounded differences from a pair of shifts. A greedy coloring gives $K\le1+37^2(2b_*+1)=X^{o(1)}$ classes of mutually independent summands. This does not require all the shifts to be close.

For any of the displayed averages each weighted summand is in $[0,37\pi(n)]$. Applying [Hoeffding's inequality](https://www.cs.rpi.edu/academics/courses/spring06/random/hoefding.pdf) within each class at threshold $1/(K(\log X)^A)$, the probability of a total deviation exceeding $(\log X)^{-A}$ is at most

$$
2K\exp\left(-\frac{2}{37^2K^2(\log X)^{2A}\sum_n\pi(n)^2}\right).
$$

This is summable over dyadic $X$ even after the union bound over the tests. The expectation errors $O(1/b_X)$ are smaller than any fixed inverse log power. Borel–Cantelli and the countable intersection over positive integer $A$ finish the construction. No independence between dyadic blocks is required.

**Implication.** Combining one-site score bounds for many equally targeted, preassigned diffuse weights need not yield a shorter gap, even when the underlying hits are required to agree across overlapping translates. The construction respects the specified preliminary exclusions only. Genuine prime weights can impose much more than these tests. No assertion that any particular preprint meets the hypotheses of this theorem is required.
