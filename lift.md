# Mixed moments and the central square of orders

**Hans Han · Conditional research draft · 15 December 2026**

Use $N/2<k\le N$, $x=6N+1$, $\lambda=2\log\log x$, $\theta=\lambda/2$ and $B=N e^{-\lambda}$. As in [the set matching problem](rearrangement.md), record the sets of primes dividing $6k-1$ and $6k+1$ with square at most $6k+1$. Let $h_{ij}$ count positions with left and right set sizes $i,j$. The twin count is $h_{00}$. Define

$$
M_{uv}=\sum_{i,j}h_{ij}\binom iu\binom jv .
$$

Let $H$ be the highest occupied total $i+j$. Width is the range length of the origin count among nonnegative integer tables with the given observations and $i+j\le H$. We ask for width at most $B/\lambda$. A set of orders is downward closed if it contains the full rectangle below each of its elements.

## Statement

* **Upper bound, using classical inputs.** It suffices to retain the square $0\le u,v\le\lambda+C\sqrt{\lambda\log\lambda}$, for an absolute constant $C$.
* **Lower bound, conditional on [Hughes v1, Theorem 28](https://arxiv.org/pdf/2612.15815v1#page=28).** For every fixed $P\ge0$ there is $C_P$ such that even retaining every order with **either** $u\le R$ **or** $v\le R$, where $R=\lfloor\lambda-C_P\sqrt{\lambda\log\lambda}\rfloor$, permits every integer origin count from $0$ to $\lfloor B\lambda^P\rfloor$ for sufficiently large $N$.

The lower examples also preserve the complete left list and complete right list of sets, disjointness of the two sets at each position, eligibility by prime size, and the joint labels at each position for primes $\le\exp((\log\log(3N))^2)$. They need not correspond to actual divisibility by the reassigned primes. The changes can be made entirely in one stratum of the fixed labels.

Consequently, among **downward closed** mixed-moment designs, the side length of the largest square starting at zero controls the threshold up to $O(\sqrt{\lambda\log\lambda})$. Indeed, missing $(R+1,R+1)$ excludes every order above it in both coordinates. In this class the minimum number of mixed binomial moments is $(1+o(1))\lambda^2$. This cardinality statement does not concern arbitrary linear measurements.

For total degree, every order $u+v\le2R+1$ belongs to the two strips. The total-count moments are sums of mixed moments by Vandermonde's identity. Along with [the one-dimensional upper bound](resolution.md), this gives the same conditional threshold for total degree, and for the original one-dimensional data alone,

$$
r_* = 2\lambda+O(\sqrt{\lambda\log\lambda})
=4\log\log x+O\!\left(\sqrt{\log\log x\,\log\log\log x}\right).
$$

For count tables without fixed prime labels the [constant-scale refinement](constant.md) improves the conditional lower bound to $2\lambda-O(\sqrt\lambda)$ for one-dimensional orders and total degree. A [finite calculation](strips.md) determines exact endpoints for the two-strip model on the largest stored block. This is a resolution threshold. Positivity of the actual count remains open. Without the new bilinear input our [two-cell argument](equilibrium.md) still gives the lower coefficient $3.36573748937\ldots$ for one-dimensional data.

## 1. A product majorant and minorant

We first sharpen the elementary prefix estimate in [resolution, §1](resolution.md) to

$$
h_{ij}\ll B\frac{\theta^i}{i!}\frac{\theta^j}{j!}\quad(i+j\le32\lambda).
\tag{1}
$$

In the longest prefix with product $\le\sqrt x$, suppose there are $l$ left and $m$ right primes. At fixed prefix product the number of congruence classes is $\binom{l+m}{l}$ instead of $2^{l+m}$. The avoided residues on the remaining small primes are still two per prime. With the same scale index $j'$ as in that proof, the prefix sum including the power weight is therefore

$$
\ll B(j'+1)^2 E_{j'}\frac{(\theta+O(1))^{l+m}}{l!\,m!},
\qquad E_3=1,\quad E_{j'}=e^{-16j'}\quad(j'\ge4).
$$

Here each individual prime sum uses $1/(p-2)$ in place of $2/(p-2)$. The factorial ratio relative to (1) costs $O(64^{i+j-l-m})$, with $0\le i+j-l-m\le2(j'+1)$. The number of choices of the two deficits is $O((j'+1)^2)$, so summation proves (1).

Take the averaged Charlier polynomial $Q$ of [resolution, §2](resolution.md) with mean $\theta$, parameter $1+4\sqrt{\log\lambda}$ and degree $m=\lceil\theta+(1+4\sqrt{\log\lambda})\sqrt\theta\rceil$. For $Y$ Poisson of mean $\theta$ the proved estimates give

$$
Q(0)=1,\qquad |Q(i)|\le2^i,\qquad
\mathbb E[Y Q(Y)^2]\le4e^{-\theta}\lambda^{-4},\qquad
\mathbb E[Q(Y)^2]\le e^{-\theta}(1+4\lambda^{-4}).
$$

The polynomials $(1-i-j)Q(i)^2Q(j)^2$ and $Q(i)^2Q(j)^2$ bound the origin indicator from below and above. Each uses only orders in a square of side index $2m+1$. By (1) and two independent comparison variables, the gap summed up to total $32\lambda$ is $O(B\lambda^{-4})$. Beyond that range use $(i+j)4^{i+j}\le 2^{-32\lambda}16^{i+j}$ and the exponential bound in [resolution, §1](resolution.md). This tail is $o(B/\lambda)$, proving the upper assertion.

## 2. Conditional availability of cells

We use the [bilinear reduction](single_cell.md) with its [split into smooth and rough factors](split.md). The only recent preprint input needed there is the bilinear estimate itself. In a subtable $h'_{ij}$ with all counted primes above $\exp((\log\log(3N))^2)$ and below $\sqrt{3N}$, there are fixed constants $C_0,t_0$ such that

$$
h'_{ij}\gg B\frac{\theta^i}{i!}\frac{\theta^j}{j!}\lambda^{-C_0}
\qquad (t_0\le i+j\le5\lambda).
\tag{2}
$$

We can use the whole stratum of positions satisfying those prime restrictions. Every original empty pair belongs to it. The estimate includes the axes once their nonzero coordinate is sufficiently large. It gives no information at $(0,0)$.

## 3. Interpolation with a gap around zero

We need positive integer nodes $j\le4\theta$ with interpolation coefficients $\ell_j=\prod_{k\ne j}k/(k-j)$ at zero. For any fixed $A>0$, we will obtain

$$
\#\{\text{nodes}\}=2\theta-O_A(\sqrt{\theta\log\theta}),\qquad
\min j\to\infty,\qquad
|\ell_j|\le \theta^{-A}\frac{\theta^j}{j!}.
\tag{3}
$$

Here is a choice of density that permits a quantitative error. Put $s=1-K\sqrt{\log\theta/\theta}$, $a=(1-\sqrt s)^2$, $b=(1+\sqrt s)^2$, $C=1-s=\sqrt{ab}$ and $L=\log(1/\sqrt{s})$. On $[a,b]$ take the arcsine probability $\sigma$ of [equilibrium, §2](equilibrium.md). Define a signed measure and a node density by

$$
\mu=\delta_0+(1-C/t)\sigma,\qquad f(u)=\mu([u,b])\quad(u>0).
$$

The continuous part has total mass zero and switches sign from negative to positive at $C$. Thus $0\le f\le1$ and it vanishes off $[a,b]$. Its integral is $(a+b)/2-C=2s$. The calculation of the potential in [equilibrium, §2](equilibrium.md) applies to this signed measure by linearity. In detail, for

$$
D(v)=v-v\log v-\int f(u)\log\frac{u}{|u-v|}\,du
$$

the Cauchy transform gives $D''=0$ on $(a,b)$, $D'(b)=\log(4/(b-a))-L=0$, and $D(a)=\sqrt{ab}-2sL$. Therefore on the whole interval

$$
D(v)=1-s+s\log s\ \ge\ (1-s)^2/2 .
$$

This last inequality follows by integrating $-\log s\ge1-s$ from $s$ to $1$ with the integration variable in place of $s$.

Select $1\le j\le\lfloor b\theta\rfloor$ whenever $\lfloor\theta\int_0^{j/\theta} f\rfloor$ increases. The count differs from $2s\theta$ by $O(1)$ and every selected $j$ exceeds $a\theta\ge K^2\log\theta/4$. Interval discrepancy is bounded absolutely. By the truncation argument of [equilibrium, §3](equilibrium.md), uniform here because the cap is one and the support is in $[0,4]$,

$$
\log\frac{\theta^j}{j! |\ell_j|}\ge\theta D(j/\theta)-O(\log\theta)
\ge (K^2/2)\log\theta-O(\log\theta).
$$

Choose $K$ sufficiently large in terms of $A$. This proves (3).

## 4. A tensor change preserving entire rows of moments

Let $r$ be the number of nodes minus one, $V$ their positive Vandermonde product and

$$
F(z)=1-\sum_j\ell_j z^j .
$$

Interpolation says that $F$ vanishes to order at least $r+1$ at one, since its derivatives use falling factorials. Thus $F(z)F(w)$ has constant term one and its coefficient table annihilates every mixed moment with $u\le r$ or $v\le r$. In fact in every row separately all column moments through $r$ vanish, and conversely. No observation at the original positions beyond the specified fixed labels is asserted to be preserved.

Given an integer target between zero and $\lfloor B\lambda^P\rfloor$, write the required signed change as $M+u$ where $M$ is a multiple of $V^2$ taken toward the target and $|u|<V^2$. Add the coefficients of $MF(z)F(w)$ to the subtable. These are integers. By $h_{00}\ll B$ we have $|M|\ll B(1+\lambda^P)$. Away from zero each changed cell has at least one node coordinate. Taking $A>C_0+P+4$ in (3) shows that the change is $o(h'_{ij})$ there. The maximum total is at most $8\theta=4\lambda$.

For the exact remainder fix an integer $c>t_0$ and use

$$
G(z)=(1-z)^{r+1}\sum_{k=0}^{c-1}\binom{r+k}{k}z^k .
$$

It vanishes to the same order at one and is $1+O(z^c)$ at zero by the negative binomial series. Add the coefficients of $uG(z)G(w)$. Its nonconstant support has $c\le i+j\le2(r+c)<5\lambda$, and its coefficients after scaling are $N^{o(1)}$ since $\log V=O(\lambda^2\log\lambda)$. By (2) every such cell has $N^{1-o(1)}$ entries. All changes stay inside the original support cap $H$ since (2) forces occupancy out to $\lfloor5\lambda\rfloor$. The intermediate count at zero is between the original and target values, and the final count is exactly the target. Taking $C_P$ sufficiently large ensures $r\ge R$.

## 5. Returning to lists of prime sets

Leave all positions outside the subtable fixed. Within it, keep each left set in place. The row and column totals are unchanged, so one may allocate the right sets to positions according to the new table. Leave all rows $i>4\theta$ untouched, which is possible since the tensor changes have $i\le4\theta$ for large $N$. Each remaining row has size at least $h'_{i,\lfloor\theta\rfloor}\gg N/(\log x)^{C_1}$ for a fixed $C_1$, by (2) and Stirling.

A conflict is an intersecting pair of sets. Each prime in play occurs on either side at most $O(N/\exp((\log\log(3N))^2)+1)$ times by counting one residue class. Each set contains $O(\log x)$ primes. Given a conflicting position, exclude positions in the same row whose current right set meets its left set or whose left set meets its right set. The excluded count is $o(N/(\log x)^{C_1})$. Swapping right sets with a remaining position removes the conflict and creates none. Iterating finishes. Every movable prime has square below the minimum right endpoint in the block. The fixed small-prime labels at all changed positions are empty.

## 6. Finite checks

[The integer routines](lift.py) implement the tensor change and a second construction. The latter splits each coefficient at total $t$ according to $\binom ti2^{-t}$, which preserves moments through total degree $r$ by the binomial factorial-moment identity. For its signed table find the row and column sums and subtract each on a positive anchor column or row. The sums have zero moments through $r$ and total zero, so this preserves all required moments and restores both margins. The tensor construction above preserves the larger family of orders.

~~~sh
python3 lift.py
python3 -m unittest -v test_lift test_equilibrium
~~~

The [tests](test_lift.py) use synthetic finite inputs and exact integer arithmetic. They check the algebra, including signed remainders and simultaneous row and column preservation. They cannot certify the analytic input on primes.
