# Two adjacent rows preserve the full margins

**Hans Han · Research draft · 15 December 2026**

Use the [sets of eligible prime divisors](rearrangement.md) of $6k-1$ and $6k+1$ on $N/2<k\le N$. Write their sizes as $i,j$. A position counts as a twin if $i=j=0$. Put

$$
x=6N+1,\qquad B=\frac{N}{\log^2 x},\qquad
\theta=(1-\alpha)\log\log x,\quad z=\exp((\log x)^\alpha),
$$

with $0<\alpha<1$ fixed. Let $m=1.682868744686\ldots$ be the [two-cell constant](equilibrium.md).

**Theorem.** For fixed $P\ge0$ and all sufficiently large $N$, every integer from zero through $\lfloor B\theta^P\rfloor$ can be attained as the count of paired empty sets by permuting just the right list. One can preserve all of the following simultaneously.

1. Both complete one-sided lists of sets, disjointness of each pair, and eligibility by prime size.
2. The joint prime labels at each position for every prime outside $(z,x^{.4999}]$.
3. In each stratum of the fixed labels and each row $i$, the sums of $\binom jv$ for $0\le v\le r$, where
   $r=\lfloor m\theta-K_P\log\theta\rfloor$ for a sufficiently large constant $K_P$.
4. The original maximum of $i+j$ as a support cap.

Thus the observed moments can have **arbitrary left degree** with right degree through $r$. The assertion also applies with left and right interchanged. It gives one strip at a time. At $\alpha=1/2$ the leading coefficient in units of the earlier note's $\tfrac12\log\log N$ increases from $1/40$ to $m$, a factor above 67. The proof uses classical sieve inputs. It does not assume a recent bilinear estimate.

The paired sets need not come from the same integer $k$ after permutation. Therefore this theorem concerns compressed data and implies no lower or upper asymptotic for actual twins.

## 1. Both directions of the adjacent-cell estimate

Work entirely in the stratum where both sets have no element outside $(z,x^{.4999}]$. Let $h_{ij}$ be its original table and put $p_j=\theta^j/j!$. For nonnegative $i,j$ with $i+j\le5\theta$,

$$
\min(h_{ij}+h_{i,j+1},h_{ij}+h_{i+1,j})
\gg Bp_i p_j\theta^{-C_0}. \tag{1}
$$

Here and below the sufficiently large threshold may depend on $\alpha$. Also $h_{00}\ll B$ by [the elementary upper bound](resolution.md).

For the first sum repeat [the switching proof, §§1–3](width_switch.md), with $d$ forced to have $i$ prime factors and $c$ to have $j$, all in $(z,x^{10^{-7}}]$ and $dc\le x^{.0001}$. The sieve and progression estimates there hold for this subfamily because the coefficients are bounded by the same divisor multiplicities and $z>(\log x)^{20}$ eventually. On the right, the broad switched pair subtraction already removes the entire case $x^{.4998}\le p\le\sqrt x$ for two extra primes $p<q$. In the remaining two-prime case $p<x^{.4998}$ and $q>\sqrt x$ since $cpq>x/2$ and $c\le x^{.0001}$. A single extra prime is also above $\sqrt x$. Thus every counted prime in the lower bound lies in the stated window.

For the second sum instead use $6k+1=dP$ and $c\mid 6k-1$, with $d$ having $j$ and $c$ having $i$ forced factors. In the forward progression the residues of $dP$ modulo $6,ce$ are $1,2$, and in the switched progression those of $cmq$ modulo $6,de$ are $-1,-2$, respectively, using $q$ for the last prime here. The formulas are unchanged because all these classes are reduced after division by the fixed coprime multiplier. The intervals have length $3N$ and their endpoints differ by at most two from the original ones. The original inequalities on exponents have slack. In particular $6k-1>x/2$ throughout the block, and using $6k+1$ for the square test on both sides is harmless by the preceding strict cutoffs.

The reciprocal sum over the forcing pool is $\theta+O(1)$. Draw $i+j$ primes independently with reciprocal weights, assigning the first $i$ to the left and the rest to the right. Repetitions cost $o(1)$ by a union bound and the expected logarithm of the product is at most $(5\cdot10^{-7}+o(1))\log x$. Markov's inequality leaves more than $90\%$ of the weight under the product cap and free of collisions. Dividing by $i!j!$ yields a sum of $1/(dc)$ at least a constant times $p_i p_j$. Uniformly on this domain,

$$
p_i p_j\ge p_{i+j}\ge \exp((-3.1+o(1))\theta)
$$

by Stirling and $5(1-\log5)>-3.1$. Thus even the worst main term absorbs the original summed errors $O(x/\log^{20}x+\sqrt x)$ and $O_A(x/\log^{A-1}x)$ with $A$ large. This proves (1), in fact without the polynomial loss.

## 2. The change in row zero

Let the two auxiliary rows be $a=\lfloor\theta\rfloor$ and $a+1$. By (1), at every column $j\le3.9\theta$ the larger of the two anchor cells is at least

$$
B e^\theta p_j\theta^{-C_1}.
$$

Adjust $C_1$ to absorb constants. In either auxiliary row, each adjacent column pair starting at $1\le j\le3.9\theta$ also contains a cell at least $B e^\theta p_k\theta^{-C_1}$ at its own index $k$, by Stirling and the polynomial ratio of neighboring weights. We call these cells heavy in their respective comparisons. The row-zero estimate is the same without $e^\theta$.

Apply the construction of [equilibrium, §§2–4](equilibrium.md) to row zero, using $\theta$ in place of the mean parameter there and keeping $B$ as above. Only the two-cell lower bound, the upper bound at zero and $\log V=o(\log N)$ for the Vandermonde products are used. The argument gives a signed **integer** change $D_j$ of row zero with the desired origin count, preserving its moments through $r$ and retaining nonnegativity. The change is supported in $[0,3.75\theta]$. The main interpolation nodes reach at most $(3.68354+o(1))\theta$, and the extra reserve nodes reach at most $(2m+o(1))\theta$. Moreover,

$$
 |D_j|\le B p_j\theta^{C_2}\qquad\text{for every }j. \tag{2}
$$

Indeed the potential estimate in that proof applies to all the interpolation nodes, including recipients. The possible predecessor immediately below the trimming point has the same bound by moving the endpoint one unit, or by the extra $O(\log\theta)$ kernel error. All rounding and reserve terms cost $N^{o(1)}$, whereas $Bp_j=N^{1-o(1)}$ on the support. This proves (2).

At each column assign the opposite change $-D_j$ to whichever of the two auxiliary rows is heavier in that column. This preserves the column totals. Each assigned amount is negligible compared with its heavy cell. Row zero is now finished. The two auxiliary rows may have discrepancies in their row moments, but these discrepancies are exact negatives of each other.

## 3. A comparison grid for moving mass between the auxiliary rows

The following density of nodes leaves room for a free choice of one of two columns at each step,

$$
 f(u)=.27\,\mathbf1_{[0,3]}(u)+.23\,\mathbf1_{[0,3.8]}(u).
$$

Its mass is $1.684>m$ and its cap is $1/2$. Define $X(v)=v\log|v|$ with $X(0)=0$, and set

$$
 \mathcal D(v)=v-X(v)-\sum_{(q,c)=(3,.27),(3.8,.23)}
 c\,[X(q)-X(v)-X(q-v)] .
$$

On $[0,3.8]$ one has

$$
 -.79<\mathcal D(v)<.16. \tag{3}
$$

For a direct verification, $\mathcal D'(v)=-\log(v^{50}|3-v|^{27}|3.8-v|^{23})/100$ away from the endpoints and the break at 3. The logarithm is strictly concave on each of the two intervals, giving at most two roots on either. The [rational checks](test_anchors.py) bracket all four critical points in $(.3322,.3323),(2.8498,2.8499),(3.1757,3.1758),(3.7143,3.7144)$ and verify (3) at those intervals and the three breakpoints.

For any target column $t\in[0,3.75\theta]$, group the positive integers in consecutive blocks $(1,2),(3,4),\ldots$. At block end $l$ select the block when $\lfloor\theta\int_0^{l/\theta}f\rfloor$ increases over the previous block. Drop the block containing $t$ if present. Choose any one node from each selected block. There are $1.684\theta+O(1)>r+1$ nodes eventually. For the Lagrange coefficients

$$
 L_k(t)=\prod_{b\ne k}\frac{t-b}{k-b}
$$

on these nodes, we claim

$$
 p_t |L_k(t)|\le p_k e^{.96\theta}.\tag{4}
$$

Indeed the discrepancy in every interval is bounded by an absolute constant, for every choice of nodes. The two log sums for $\log|L_k(t)|$ differ from their density integrals by $O(\log\theta)$ after truncating the logarithms of the scaled distances below $1/\theta$, as in [equilibrium, §3](equilibrium.md). The discrete evaluation omits $k$ and avoids $t$. Stirling's formula now gives

$$
 \log(p_t |L_k(t)|/p_k)
 =\theta\,[\mathcal D(t/\theta)-\mathcal D(k/\theta)]+O(\log\theta).
$$

At most a bounded number of lattice steps can protrude past $3.8\theta$, which costs $O(\log\theta)$ by the explicit formula. Thus (3) proves (4). The saving against the available factor $e^\theta$ pays for all polynomial losses.

## 4. Exact restoration

Write $d_t$ for the initial signed change in row $a$ at column $t$. To compensate it, transfer $-d_t L_k(t)$ into row $a$ at each chosen node $k$, and the opposite into row $a+1$. The sign of $L_k(t)$ depends only on the ordering of the blocks relative to $t$. So we may choose $k$ in advance in the row to be debited, using a heavy cell there. Compute the magnitudes **after** choosing the nodes. Interpolation restores the moments through $r$. The same holds in the other auxiliary row since the two discrepancies sum to zero. By (2) and (4) the total debit at a node $k$ is at most $B p_k\theta^{C_2+2}e^{.96\theta}$, negligible relative to its heavy cell.

Here are the details ensuring integral transfers. Write $V$ for the Vandermonde product on $1,\ldots,\lfloor3.9\theta\rfloor$. Every interpolation denominator above divides $V$ and $\log V=O(\theta^2\log\theta)=o(\log N)$. Round each compensating transfer toward zero to an integer, transferring its opposite exactly in the other row. The remaining row-$a$ moment discrepancies are integers of magnitude $N^{o(1)}$ by the $O(\theta^2)$ transfers and the bound $2^{3.9\theta}$ for the binomial coefficients.

Before the final correction create at least $N^{1/3}$ units of reserve in each auxiliary row at each of columns $1,\ldots,r+1$. At a column needing extra mass the other auxiliary row is heavy there by (1) and the preceding negligible-debit estimates. From that row transfer $V\lceil N^{1/3}/V\rceil$ units. Compensate the row sums and moments by the same interpolation of a target column on selected blocks avoiding that column, choosing heavy donors by sign. These additional transfers are integral by the definition of $V$. Their total costs are $N^{1/3+o(1)}$ at any heavy donor since each absolute coefficient is at most $(4\theta)^{4\theta}$. They preserve every column total and every required row moment, so the rounding discrepancies are unchanged.

Finally solve for an integer correction of those discrepancies on $1,\ldots,r+1$ using the matrix $\binom{k}{v}$ with $0\le v\le r$, $1\le k\le r+1$. Its determinant is one by Vandermonde, and its inverse has entries $N^{o(1)}$ by the cofactor bound. This costs only $N^{o(1)}$ at each reserved cell. Transfer the opposite correction in the other auxiliary row. This leaves all counts nonnegative. The changes reach totals at most $4.9\theta+1$, below the support cap forced by (1) for large $N$.

## 5. Returning to prime sets

Keep left sets in place and permute right sets only among the three active rows in this stratum, using the new counts. This is possible because all three row totals and all column totals are unchanged. Each active row has size $\gg B e^\theta\theta^{-C_1}$ by (1) near column $\lfloor\theta\rfloor$. A prime in the stratum occurs in either list at most $O(N/z+1)$ times. Since each set contains $O(\log x)$ primes, there are only $O((N/z+1)\log x)$ positions forbidden when swapping the right set of a conflicting pair within its row. This is negligible compared with any active row. As in [the earlier matching argument](rearrangement.md), a swap avoiding the forbidden positions removes the conflict and creates none. All moved primes are eligible throughout the block. This finishes the proof.
