# A one-variable estimate of the fourth upper gate

**Hans Han · Research draft · 15 December 2026**

On the fixed 37-slot profile, the fourth upper gate tests the mass of fragments longer than 0.009. A geometric weight in that mass separates the slots and leaves a polynomial in the total cell index alone. The following caps replace the fourth input row of [the deletion calculation](li_margin.md), in units of $10^{-12}$.

| Fourth-gate bound | Previous | Here |
|---|---:|---:|
| Ordinary deleted mass $I_3$ | 1,616,979 | 219,676 |
| Retained failure $J_3$ | 258,039 | 31,846 |
| Restoring insertion factor $K_3$ | 6,106,125 | 1,429,668 |

Keeping the first three rows, we save 25,837,649 ticks on the signed comparison. With the hypotheses of [the projected tests](projected37.md) the resulting **conditional** surpluses are as follows.

| Offset calculation | Before | After |
|---|---:|---:|
| 40 subcells | 0.001441394358 | 0.001467232007 |
| Continuous offsets | 0.001775875616 | **0.001801713265** |

In particular $\liminf P_x\le0.00180171$ would suffice for a gap of 166 under those hypotheses, by division by the denominator cap $1.000000000042$. Using [the earlier bound](profile37.md) $Q(G)<0.000754882$, the sufficient factor can be raised to 2.386. The probability estimate required here is open. Section 4 gives a separate unconditional upper bound on the probability, leaving a substantial gap.

## 1. Exponential weight in one slot

Use the [physical measure](hybrid37.md) $\lambda_c$ with $c=0.1499$. In this section express all lengths in units of $h=1/5000$. Thus the fragment cutoff is $C=749.5$. A fragment is marked when its length exceeds $d$. On the fourth gate $d=45$ and the cutoff on their sum is $M=1177$. More generally take $M$ to be the floor of the physical cutoff in grid units. If the sum of marked lengths $s_i$ across slots exceeds the cutoff then for every $0<z<1$,
$$
 \mathbf1_{\mathrm{failure}}\le z^{M-y}\prod_i z^{j_i-s_i},
 \qquad y=\sum_i j_i.
$$
Here $j_i$ is the floor of the total length in slot $i$. Use $z=93/100$ for the fourth gate.

Split each Poisson process at $d$. The small totals have density $\rho(t/d)$ with respect to $dt$ after dividing $\lambda_c$ by $h$ and incorporating the probability of no marked points. The marked totals have the remaining convolution measure $\delta_0+f(s)\,ds$. More explicitly this second measure is the sum over $n\ge0$ of $1/n!$ times the $n$-fold convolution of $\mathbf1_{d<u\le C}\,du/u$. The small measure has mass $e^\gamma d$ and density bounded by $\min(1,d/t)$ by the density relation in [Section 4 of the pair proof](hybrid37.md).

Marking one point in the convolution series gives
$$
 sf(s)=\mathbf1_{d<s\le C}+\int_d^{\min(s,C)} f(s-u)\,du\quad(s>d).
$$
The density vanishes on $[0,d]$. For $\ell\ge d$ let
$$
 U_\ell=\frac{\mathbf1_{\ell\le749}+
 \sum_{i=\max(0,\ell-750)}^{\ell-d} U_i}{\ell},
 \qquad U_i=0\ \text{for }i<d.
$$
Induction gives $f(s)\le U_\ell$ almost everywhere on $[\ell,\ell+1)$. Indeed $s-u$ can only visit the cells in this sum, and each contributes an interval of length at most one. Enlarging the highest allowed fragment from 749.5 to the upper edge of its cell is harmless for this bound.

Write $m_j^+$ for the normalized integral of $z^{j-s}$ over total length in $[j,j+1)$ with positive marked length $s$. If $s=\ell+v$, $0\le v<1$, then $z^{j-s}$ is at most $z^{j-\ell-1}((1-v)z+v)$ by convexity. The allowed interval for the small length has size at most 1 for $\ell<j$ and $1-v$ for $\ell=j$. Integrating the two linear bounds gives
$$
 m_j^+\le \frac{1+z}{2}\sum_{\ell<j}z^{j-\ell-1}U_\ell
       +\frac{1+2z}{6z}U_j =: b_j.
$$
The integral without the positive-mark requirement is at most
$$
 \mu_j=b_j+z^j\frac{d}{\max(d,j)}.
$$
The algorithm rounds each operation in these scalar upper bounds upward at scale $10^{48}$. In the recurrence for $U_\ell$ the difference of prefix sums is an exact sum of the already rounded upper bounds. The multiplier $r_y=z^{M-y}$ is also rounded upward, starting from $r_M=1$ and working outwards.

## 2. The three contractions

Use $D=37h^{37}$ and [the ungated profile](profile37.md) $F$. For a grid profile $L$ on $k$ slots put
$$
 Z_k(L;y)=\frac1k\sum_{\sum j_i=y}L(\mathbf j)^2\prod_i\mu_{j_i}.
$$
Let $L=E_i F/h$ on 36 slots, evaluated **with the ordinary physical masses** before applying the exponential weights. All sums stop at index 1421. The definitions of $I,J,K$ are those of [Li §13.2](https://hexagonmath.org/pdf/2612.01881v1#page=42). Upper bounds for the full failure event also bound the disjoint first failures.

The three bounds, in real units, are
$$
\begin{aligned}
 I_3&\le\sum_y Z_{37}(F;y)r_y,\\
 J_3&\le36h\sum_y Z_{36}(L;y)r_y,\\
 K_3&\le36h^2\sum_y Z_{36}(L;y)\max(1,-\pi_{20(y+36)})^2
                      \sum_{j=0}^{1421-y} b_j r_{y+j}.
\end{aligned}
$$
For $J_3$ apply the failure bound to the 36 retained slots. For $K_3$ the inserted slot must have a positive mark. The compensation for its index is included in $r_{y+j}$. The retained price has layer at most $20(y+36)$ and is nonincreasing. The earlier and projected inner prices are between zero and one. The outer prices are unchanged by the projection, so their maximum negative magnitudes can be taken from [the terminal calculation](tail37.md). In the last two formulas, summing over the 37 choices cancels the factor 37 in $D$. The ordinary one-axis erasure contributes $h^2$ after squaring. Counting either 36 or 37 factors of physical cell mass gives the stated factors. All weights bound positive integrals of squares even though individual coefficients of $F$ can have either sign.

## 3. Net charge and hypotheses

For the full four-row bound retain the multiplicities $(4,6,12,27)$ and the negative-price bounds $\gamma_r$ from [the first-failure argument](li_margin.md). Each $m_r\bar K_r\ge\bar I_r$ still holds, so the credit remains valid by monotonicity on the whole mass interval. In ticks the two contributions are
$$
 \sum_r\left(\bar J_r+\left\lceil 2\sqrt{m_r\bar I_r\bar K_r}\right\rceil-\bar I_r\right)
 =227418627,\qquad
 \left(\sum_r\sqrt{\gamma_r m_r\bar I_r}\right)^2\le42871 .
$$
The previous charges were 253078316 and 220831. All other terms are unchanged. The conditional surpluses still rely on the analytic transfer, rough-label bounds and first three numerical rows specified in [the projected comparison](projected37.md). No new input about simultaneous primality is used.

For the same symmetric profile, retaining the first three imported mass caps and replacing only the fourth gives $A_0=0.000044792529$ in the [pair proof, §5](hybrid37.md). Recomputing the two successive insertion bounds there gives $e<0.000195299$. With the unrounded enclosure for $e$, the [rational check](gatemass37.py) gives a mixed charge below $0.012495552$ and probability upper limit below **1.2496112%**. These estimates require the first three mass caps and are independent of the signed comparison.

## 4. Independent upper bounds for the endpoint probability

For the probability estimate alone, the same calculation can supply **all four** mass bounds directly. Use the following parameters in the first contraction.

| $d$ | $M$ | $z$ | $I$ cap in ticks |
|---:|---:|---:|---:|
| 235 | 890 | 0.976 | 167,503,689 |
| 165 | 959 | 0.972 | 59,028,807 |
| 90 | 1064 | 0.960 | 7,624,031 |
| 45 | 1177 | 0.930 | 219,676 |

Their sum gives $A_0=0.000234376203$ in [Section 5 of the pair estimate](hybrid37.md). The first three bounds are looser than the corresponding imported caps. The advantage here is that the probability comparison can be replayed from the pinned profile without any imported gate estimates or single-site lower bounds.

| Arithmetic probability law | Charge below | Probability upper limit below |
|---|---:|---:|
| Original symmetric weight | 0.01277846 | 1.278146% |
| Bounded trial **gated** | 0.00857156 | 0.970464% |

The triangular charge for the first law exceeds 0.01323549. Thus the mixed majorant saves over 3.45% on that law even with these looser gate estimates. The modified trial uses the [same interval arithmetic assumptions](bands37.md) as the earlier band calculation.

## Reproduction

Use the [hash-pinned JSON](profile37.md). The first command checks the projected margin with the new fourth row. The optional executable enables Section 4. The [tests](test_gatemass37.py) compare the recurrences with direct sums, check all caps, and verify both margin calculations and both probability bounds.

~~~sh
python3 gatemass37.py /tmp/prime37-input.json
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 gatemass37.py /tmp/prime37-input.json /tmp/bands37
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_gatemass37
~~~
