# Repricing the final outer layers of the 37-shift sieve

**Hans Han · Conditional numerical result · 15 December 2026**

## Result

Keep the 37 shifts, the full profile $F$, its restriction $G$ to the upper gates, the arithmetic square $A(n)^2$, the lower gates and the distribution ranges of [Li v1](https://hexagonmath.org/pdf/2612.01881v1) fixed. Change only the auxiliary integers used in §12 to price a signed lower bound. In particular the probability law on translates is unchanged.

The argument assumes the underlying diagonal limits, legal mixed-pair limits and analytic bounds in Li §§10–12, including the same fixed error bounds $B_k$, as well as the upper-gate integral caps described in [the first calculation](li_margin.md). We apply the square argument again with the new integers. The scalar conclusion (61) alone would not imply the improvement. This is an independent calculation in that conditional framework, with no assertion that the modified comparison has been formalized in Lean.

| Comparison | Original surplus | Our surplus with revised gate bounds | Relative improvement |
|---|---:|---:|---:|
| Li §13.5, 40 subcells | 0.000596362134 | 0.001152179235 | 93.20% |
| [Combined supplemental calculation](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_book.json), continuous offsets | 0.000926001041 | **0.001488475299** | **60.74%** |

The two rows use their respective original offset conventions. On the continuous row the previous estimate was 1,115,068,407 ticks in units of $10^{-12}$. The new small-fragment estimate adds 4,502,394 ticks. Repricing adds a further 368,904,498 ticks.

## 1. A free choice in the auxiliary square

Use the notation of [Li §§12.1–12.3](https://hexagonmath.org/pdf/2612.01881v1#page=38). Put $D_0=2^{28}$, $C_*=996/208+4/89$. Let $w_p$ be any positive nonincreasing integer sequence for $0\le p<1446$, continued by zero thereafter. Two outer layers $j=26249+2p$ and $j=26250+2p$ share a price integer. For an inner layer $0\le i\le26248$ define

$$
a_\ell(i)=\left\lfloor\frac{10^6 H_\ell-10i-262480}{20}\right\rfloor,\qquad
n_\ell(i)=w_{a_\ell(i)},\qquad
\Psi_i=\frac{1}{D_0}\sum_{\ell=0}^{17}(B_{\ell+1}-B_\ell)n_\ell(i).
$$

The integer indices are nonnegative for every inner layer and threshold in the fixed input. Write $r_i=(1+\Psi_i)^{-1}$. The resulting signed prices are

$$
\pi_i=r_i\quad(0\le i\le26248),\qquad
\pi_j=-C_*D_0/w_p\quad(26249\le j\le29140).
$$

They are nonincreasing because the $B_\ell$ increase, the $a_\ell(i)$ decrease in $i$, and the $w_p$ decrease weakly. The inner prices are in $(0,1]$.

Here is why the permissible arithmetic pairings are preserved. For each integer $0\le t<w_0$ put $k(i,t)=\#\{\ell:t<n_\ell(i)\}$, and on outer layer $j$ take $a_{jt}=D_0\mathbf1_{t<w_p}/w_p$. If $a_{jt}\ne0$ and $k=k(i,t)<18$, the increasing order of the $H_\ell$ gives $w_{a_k(i)}\le t<w_p$. Thus $a_k(i)>p$ and

$$
10^6 H_k\ge10i+262480+20(p+1)\ge10(i+j).
$$

This is exactly the required single-pair range. The case $k=18$ uses the terminal diagonal. No other arithmetic ranges depend on the $w_p$. Tied weights cause no exception to the strict index inequality. The sums over $t$, divided by $D_0$, of $a_{jt}$ and $a_{jt}^2$ are respectively $1$ and $D_0/w_p$. The corresponding sum of $B_{k(i,t)}$ divided by $D_0$ equals $\Psi_i$ by telescoping.

For clarity, in the auxiliary square in §12.2 take the same inner residual $E_{it}=P-(1-B_{k(i,t)})U_{k(i,t)}$ and outer vector $V$. The square uses $r_iE_{it}$ on inner layers and $a_{jt}V$ on outer layers. Distinct inner layers and distinct outer layers use the original diagonal limits. Cross terms involving an inner and an outer layer cancel the unsupported prime term using the first sum identity for $a_{jt}$ and $P\cdot V=\Pi$. The remaining mixed term is legal by the range just checked. With the original residual bound by $B_k$ and the outer diagonal factor $C_*$, the resulting inner coefficient is at least $2r_i-r_i^2-r_i^2\Psi_i=r_i$, and the outer coefficient is $-C_*D_0/w_p$. These are fixed finite sums, independent of the scale $x$.

## 2. Integer choice and retention of the gate charges

Use Li's original prices at $p<1180$. Beginning at 1180, cap the original integer by the piecewise linear interpolation, rounded down, of the following knot values at $p=1180,1190,\ldots,1380$. Hold the cap at 4 thereafter.

~~~text
12594860 11207203 9988473 8895747 7878701 6885079 5870846
4815978 3738479 2698368 1779525 1054369 552322 251792
98285 32275 8736 1901 322 41 4
~~~

These values were selected by numerical search and then fixed before interval verification. Reducing a price integer on a rarely used outer layer increases the negative cost there, but can decrease $\Psi_i$ and raise $r_i$ on more heavily occupied inner layers. To search for such trades one can linearize the convex functions $1/(1+\Psi_i)$ at a current trial. For fixed nonnegative layer masses the remaining objective separates into terms $-a w-b/w$ plus a constant. The maximizer for positive $a,b$ is $\sqrt{b/a}$. Grouping adjacent variables and interpolating a short table gives a candidate. No claim of optimality or numerical search accuracy is needed to check the displayed choice.

The first potentially changed **outer** layer is $26249+2\cdot1180=28609$. Every positive marked insertion has grid index at least 45, so the remaining 36 indices sum to at most $1421-45$. The retained layer there is at most

$$
20(1421-45+36)=28240<28609.
$$

Thus the negative prices on all marked insertions remain unchanged. In the [upper-gate estimate](li_margin.md) the $K_r$ integrands depend on the price only through $\max(1,(-\pi_j)_+^2)$ at marked insertions, and the residual square is charged only where an insertion has positive mark. The other loss on already rejected retained configurations uses only $\pi_j\le1$. The upper charges therefore remain valid. The [small-fragment estimate](lower37.md) uses only the fixed trial and $0<r_i\le1$ for the inner weights, so that cost is unchanged too.

## 3. Integer replay

Using the [independent profile contraction](profile37.md) with the new prices, the following are the lower integers of unit-width enclosures in $10^{-18}$ units for the two ungated signed lower sums.

| Offset convention | Lower integer |
|---|---:|
| 40 subcells | 1,001,405,806,984,721,732 |
| Continuous uniform offsets | 1,001,742,103,048,353,413 |

After rounding down the continuous lower sum to $10^{-12}$ units and deducting the denominator bound and revised costs, the resulting surplus is at least

$$
1001742103048-1000000000042-253078316-220831-328560
=1488475299.
$$

With the same probability law proportional to $A(n)^2$, it now suffices for $H_1\le166$ that

$$
\liminf_{x\to\infty}\Pr_x(n,\ n+168\text{ both prime})<
\frac{1488475299}{1000000000042}.
$$

This follows from the same one-exception argument as before. The required probability bound remains unproved.

Use [tail37.py](tail37.py) and [the tests](test_tail37.py) with the original hash-pinned JSON from [the replay instructions](profile37.md). The original data file is never modified.

~~~sh
python3 tail37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_tail37 test_lower37
~~~
