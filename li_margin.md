# Reducing the gate costs for the 37-shift profile

> **Earlier checkpoint.** The [revised fixed-weight calculation](tail37.md) supersedes the numerical surplus and the probability threshold below. The [endpoint-band study](bands37.md) addresses a separate family of modified weights.

**Hans Han · Research draft · 15 December 2026**

This is a conditional refinement of Xinrui Li's numerical argument, with the same mother function, gates, prime weights and prices. It addresses the surplus available for an additional endpoint estimate. It gives no such endpoint estimate on its own.

## 1. Scope and input ledger

Use [Li, Hexagon v1](https://hexagonmath.org/pdf/2612.01881v1), especially §§3, 12 and 13. We assume the analytic comparison (60), its decomposition of the signed score into the physical erasures with the stated prices, the denominator asymptotic, and the indicated certified component bounds. The v1 assembly states seven analytic inputs and 60 fixed integral inequalities as hypotheses. The check below does not reprove those inputs or replay the full formal development. For reproducibility all supplemental paths below refer to [PrimeGaps168 at commit 8266961](https://github.com/Clrs17/PrimeGaps168/tree/8266961432afddb5f3d1d590947f21d868b82616/numerics/results).

Use units of $10^{-12}$, called ticks. Let $B$ be a lower bound on the signed base **before** upper-gate deletion. We report both Li's 40-subcell bound in §13.5 and the finer bound recorded in [rough_base_2](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_base_2.json). Both base bounds have been [independently reproduced](profile37.md) from the original witness here. The finer numerical base was already present in the supplement.

| Input ledger | $B$ in ticks | Previous surplus in ticks | Revised surplus in ticks |
|---|---:|---:|---:|
| Paper, equation (61) | 1,001,043,559,689 | 596,362,134 | **785,429,546** |
| Supplement, [rough_book](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_book.json), expanded charges | 1,001,373,198,550 | 926,000,995 | **1,115,068,407** |

The same-input increases are about 31.70% and 20.42%. The supplement also lists 926,001,041 ticks with combined rounding. The gain relative to that slightly stronger figure is likewise 20.42% to two decimals. Both use an upper bound $D_+=1.000000000042$ on the **ungated** physical denominator divided by $D$, as in §13.1. The improvement over the supplement uses its numerical inputs. No claim is made to improve the diameter 168.

Put $h=1/5000$, $J=1421$, $D=37h^{37}$, $c=0.1499$, $C_* = 996/208+4/89$. The one-axis fragment measure $\lambda_c$ from §3.1 has total-length density at most one on our support. Products of this measure are used throughout. Write $F$ for the original profile, constant on each cell of total-length indices $j_i=\lfloor t_i/h\rfloor$ with $T=\sum j_i\le J$. Here $t_i$ is the sum of the fragment lengths at axis $i$. Write $G$ for $F$ after the four upper gates. For $37$-axis functions let $E_i$ integrate out axis $i$. We denote the lower failure mass from Li's (9) divided by $D$ by $f$, to distinguish it from the profile.

In the units of Li's equation (61), the surplus is bounded below by

$$
 B - \frac{\int G^2}{D} - \text{upper deletion loss}
 - f - 2\sqrt{(U/\mathcal L)C_* f}.
$$

Here $B$ is converted from ticks to real units, $\mathcal L$ is Li's common positive normalizer and $U$ is from §12.3. The lower-gate restriction and the inner weights $0<r_j\le1$ give $U/\mathcal L\le D^{-1}\sum_i\int(E_i G)^2$. This follows layer by layer from the diagonal formula in that section.

## 2. A weighted insertion bound

Fix $a>1$. For fixed retained indices of sum $y=T-j_i$ put $N=1422-y$. On insertion cell $j_i$ put

$$
 w_i=h\big[N+(a-1)(j_i+1/2)\big]
     =h\big[1422-T+a j_i+(a-1)/2\big].
$$

The integral of $1/w_i$ on the available insertion interval is at most

$$
\sum_{j=0}^{N-1}\frac1{N+(a-1)(j+1/2)}
\le\int_0^N\frac{du}{N+(a-1)u}
=\frac{\log a}{a-1}.
$$

The first inequality on the integral uses the density bound. The midpoint comparison uses convexity on each unit interval. Thus Cauchy–Schwarz gives

$$
 (E_i G)^2\le \frac{\log a}{a-1} E_i(w_i G^2).
$$

For $a=37$ we have $\sum_i w_i=37h(1422+18)$ identically. Consequently

$$
 U/\mathcal L\le D_+\,37h\cdot1440\frac{\log37}{36}<1.068832.
$$

## 3. Lower-gate charge

Use the same exponential majorants, one-axis integrals $u_B(j)$ and three grouped contractions $D(B)$ as Li §13.3. In this section $B$ in a subscript or in $D(B)$ denotes a gate threshold. For a fixed vector of indices set $u_i=u_B(j_i)/h\in[1/14,1]$ and $z_i=1/(500u_i)$. The retained axes contribute at most $h u_i$ each after applying the exponential majorant, and the inserted axis contributes at most $h$ before weighting. The weights $w_i$ are constant on this vector of cells. Since $G^2\le F^2$ we can use Li's original contractions without any need for independence after gating.

For $a=15$ the ratio of the weighted bound on all insertions to the factor $500\prod_i(u_i+1/500)$ in these contractions is at most

$$
 \frac{\log 15}{14}\frac{\sum_i w_i z_i}{\prod_i(1+z_i)}.
$$

Indeed the unscaled sum of products is $\sum_i w_i\prod_{\ell\ne i}u_\ell$. The two factors $h^{37}$ and the exponential prefactor are common. On $0.002\le z_i\le0.028$ we have

$$
 \frac{\sum_i z_i}{\prod_i(1+z_i)}<0.373,\qquad
 \frac{\max_i z_i}{\prod_i(1+z_i)}<0.025348.
$$

For the first inequality the ratio is linear-fractional separately in each variable, so a maximum occurs at a vertex of the box. Symmetry leaves only 38 cases. For the second, take the largest variable at its upper endpoint and the others at their lower endpoints. Since $\sum_i j_i z_i\le T\max_i z_i$, the ratio with the weights is at most

$$
 h\,1429\frac{\log 15}{14}\max(0.373,15\cdot0.025348)<0.02102 .
$$

This replaces the factor $0.2916$ included in the three original integer caps in §13.3. Everything else, including the group multiplicities $1,1,43$, is unchanged. The resulting bounds are

$$
 f\le15667425\cdot10^{-18}\frac{0.02102}{0.2916},
 \qquad f+2\sqrt{(U/\mathcal L)C_*f}\le0.000004830954.
$$

## 4. Upper gates and denominator credit

Use the following upper caps $\bar I_r,\bar J_r,\bar K_r$ in ticks. Their meanings are those of [Li §13.2](https://hexagonmath.org/pdf/2612.01881v1#page=42). The inputs are the three entries of the field **rounded_1e12** in the four supplemental files named **target168_helmcert_rational_0.json** through **target168_helmcert_rational_3.json**.

| $r$ | $d_r$ | $m_r$ | $\bar I_r$ | $\bar J_r$ | $\bar K_r$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 235 | 4 | 30,783,605 | 9,901,023 | 44,924,221 |
| 1 | 165 | 6 | 11,010,848 | 3,066,722 | 19,812,909 |
| 2 | 90 | 12 | 2,778,400 | 600,084 | 7,524,462 |
| 3 | 45 | 27 | 1,616,979 | 258,039 | 6,106,125 |

In formulas below use common units for all masses and costs. Assign every rejected **full** configuration to its first failed gate $r$, and let $i_r$ be its assigned integral of $F^2$ divided by $D$. These disjoint masses satisfy $0\le i_r\le\bar I_r$ and

$$
 \frac{\int G^2}D=\frac{\int F^2}D-\sum_r i_r\le D_+-\sum_r i_r.
$$

If the retained configuration already fails a gate, every insertion fails, by monotonicity. The signed loss there is at most the sum of the $\bar J_r$, since the signed price $\pi$ is at most one. Otherwise write $\delta_{ir}$ for the integral of $F$ over insertions first failing at $r$. A positive mark at the inserted axis is required. For $e_i^0=E_iF$ the signed loss on these retained configurations is

$$
 \pi\left[2e_i^0\sum_r\delta_{ir}-\left(\sum_r\delta_{ir}\right)^2\right].
$$

In the linear term expand each insertion integral and apply Cauchy–Schwarz over the joint variables and the choice of axis. At a fixed full configuration the first failed gate is independent of which axis was inserted. Our $m_r$ counts only axes whose deletion restores passage of all gates. Each marked axis contributes more than $d_rh$ to the gate sum and has $j_i\ge d_r$. If any deletion restores passage, the **other** marked axes contribute at most $M_r$ in total. Thus the number of possible restoring axes is bounded by

$$
 m_r=\min\left(\left\lfloor J/d_r\right\rfloor,\ 1+\left\lfloor M_r/(d_r h)\right\rfloor\right).
$$

Using the four thresholds $M_r=(0.178,0.1919,0.2129,0.2354)_r$ in Li's (7) gives $4,6,12,27$ in place of the full-grid counts $6,8,15,31$. Thus the first squared norm after division by $D$ is at most $m_r i_r$. The second is at most $\bar K_r$ by the definition with a positive inserted mark and the factor $\max(1,(-\pi)_+^2)\ge\pi^2$. This bounds the linear loss by $2\sqrt{m_r i_r\bar K_r}$.

The denominator credit and linear loss must be handled **together**. The function $u\mapsto2\sqrt{m_r u\bar K_r}-u$ is nondecreasing for $0\le u\le\bar I_r$ because $\bar I_r\le m_r\bar K_r$ in all four rows. Substituting the caps in this combined expression is therefore valid, even though the masses alone are only bounded from above. The total cost so far, beyond $D_+$, is at most

$$
 \sum_r\left(\bar J_r+2\sqrt{m_r\bar I_r\bar K_r}-\bar I_r\right)
 \le 253078316\cdot10^{-12}.
$$

## 5. Negative prices and the remaining square

For a retained index sum $y$, the price layer $j$ is at most $j_*=20(y+36)$. The negative prices occur only at $j>26248$, hence $y\ge1277$. The available insertion length $L_y=(1422-y)h$ is then at most $0.029<c$. At a gate $r$ an inserted mark needs a fragment above $b=d_r h$. The measure of insertions with such a mark is at most

$$
 M_b(L_y)=
 \begin{cases}
 0 & L_y\le b,\\
 L_y\log(L_y/b)-L_y+b & L_y>b.
 \end{cases}
$$

Indeed majorize the mark indicator by the number of fragments larger than $b$. Under Li's scaled Poisson law the integral of this number with total length bounded by $L_y$ is $\int_b^{L_y}\lambda_c\{t\le L_y-u\}\,du/u$ when $L_y>b$. This follows by distinguishing one point in the finite Poisson process above $b$ and summing over the other points, independently of points below $b$. The measure scaling is unchanged. The density bound gives $\lambda_c\{t\le L_y-u\}\le L_y-u$ as required.

Write $w_p^{\rm price}$ for Li's frozen integers in §12.1, independent of our insertion weights. Monotonicity and the formula $\pi_j=-C_*2^{28}/w_{\lfloor(j-26249)/2\rfloor}^{\rm price}$ on the outer layers give

$$
 (-\pi_j)_+M_b(L_y)\le
 \max_{1277\le y\le1421}
 \frac{C_*2^{28} M_b(L_y)}
 {w_{\lfloor(20(y+36)-26249)/2\rfloor}^{\rm price}}
 \le \gamma_r .
$$

For the four rows the [exact checker](li_margin.py) verifies $\gamma=(0,0,0.000086171355,0.003970069132)$ using Li's [witness-2 JSON](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_witness_2.json). For each $r$ apply Cauchy–Schwarz inside the insertion integral to bound $(-\pi_j)_+\delta_{ir}^2$ by $\gamma_r$ times the inserted square integral on the first-failure set at $r$. Integrating and summing over $i$ counts each configuration at most $m_r$ times. The triangle inequality in the resulting weighted $L^2$ space bounds the entire negative-price cost by

$$
 \left(\sum_r\sqrt{\gamma_r m_r\bar I_r}\right)^2
 \le 220831\cdot10^{-12}.
$$

The positive-price quadratic term can only decrease the loss.

## 6. Endpoint budget

Subtracting the three revised costs from the base minus $D_+$ gives, in ticks,

$$
 10^{12}(B-D_+) -253078316-220831-4830954.
$$

Let $A(n)$ be the actual, upper-gated Li witness on the wheel and interval in §§2–3, and let $Z(n)$ count the prime entries. Use the probability law proportional to $A(n)^2$. If the assumed transfer and the corresponding base bound hold, the lower limit of its expectation of $Z-1$ is at least the surplus in ticks divided by $1{,}000{,}000{,}000{,}042$. This uses the denominator upper bound and the strictly positive surplus.

Only the pair of shifts $0,168$ is farther than 166 apart. The first row therefore permits the sufficient endpoint condition

$$
 \liminf_{x\to\infty}\mathbb P_x(n,\ n+168\text{ both prime})
 <\frac{785429546}{1000000000042}.
$$

With the finer base, the numerator may be replaced by $1115068407$. The probabilities must use exactly the same weights as the score. Under the condition and the other assumptions the weighted expectation of $Z-\mathbf1_{\{n,\ n+168\ \mathrm{prime}\}}$ exceeds one along an unbounded sequence of scales. This forces $H_1\le166$ by the [finite argument](gaps.md). The required endpoint inequality is **unproved**. Improved score estimates alone do not imply it.

To reproduce the revised costs, supply the raw witness-2 JSON to the verifier. It checks the file digest and uses rational upper bounds for the logarithms and integer square-root rounding. It treats the input components in Section 1 and the four published gate rows as hypotheses.

~~~sh
python3 li_margin.py target168_rough_witness_2.json
~~~
