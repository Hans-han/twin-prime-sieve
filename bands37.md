# Testing 361 endpoint multipliers on the 37-shift sieve

**Hans Han · Computational research draft · 15 December 2026**

## What changes and what still needs proof

Keep Li's 35 interior slots interchangeable. Give the two endpoints a joint multiplier that can depend arbitrarily on their two length bands. This is a finite implementation of the idea of treating the exceptional endpoints separately. [Allahyar and Yianni, v2 §§3.3, 3.6](https://hexagonmath.org/pdf/2612.00427v2#page=12) already use special endpoint factors in a different 39-shift calculation. We use [Li's 37-slot input](https://hexagonmath.org/pdf/2612.01881v1), the [revised auxiliary prices](tail37.md) and the continuous uniform-offset lower sum of [the integral calculation](profile37.md).

Two different conclusions result.

1. **Finite optimization.** Before the gates, for a specified signed lower sum and a triangular charge of radius $1/2$, the best net score divided by ordinary mass in this space is between **0.996749 and 0.996816**. The number 1 is the break-even point. All real multipliers, including negative values and unequal endpoint treatments, are covered. This rules out success for this particular numerical objective. The bound does not apply to the true prime count, other profiles, or the exact post-gate optimization.
2. **A sufficient estimate after the gates.** For one new trial, let $V$ denote the gated profile and $P_x(V)$ the actual probability of two endpoint primes under the corresponding arithmetic square. Write $q(V)=\|E_{ab}V\|^2/\|V\|^2$, where $E_{ab}$ integrates out both endpoints in physical units. Under the transfer assumptions below, the inequality
   $$\liminf_{x\to\infty}P_x(V)\le 2.317\,q(V)$$
   would suffice to give $H_1\le166$. The required probability estimate remains open. The integral $q(V)$ is not a probability of primality.

For comparison the original profile with [terminal repricing](tail37.md) permits the sufficient factor 1.971 by the earlier bound $Q(G)<0.000754882$ and $1.971\cdot0.000754882<0.001488475299$. The two probability laws differ. This ratio comparison has a fixed normalization and does not presume either law has the same endpoint probability as the other. For an **absolute** threshold, the original square still has the higher allowance of about 0.14885%. The new trial allows a probability below 0.1263%.

The second conclusion assumes the ordinary mass asymptotic and the single-site comparison, including legal mixed-pair limits, for the **modified** arithmetic trial, in addition to the component inputs in [the gate proof](li_margin.md). These inputs for the new trial are not implied by the scalar theorem for a fixed witness. The multiplier depends on two of the original grid indices and does not enlarge the support. A proof that all analytic estimates apply with this change is still required. We do not assume a triangular majorant theorem for the modified trial.

## 1. Forms and finite results

Take $h=1/5000$, $D=37h^{37}$. Put $j_i=\lfloor t_i/h\rfloor$ and keep $\sum j_i\le1421$. With the original ungated symmetric profile $F$, consider
$$
F_w=F\,w_{B(j_a),B(j_b)} .
$$
Here $a,b$ denote the endpoint slots. The 19 bands $B$ are the consecutive half-open integer intervals with boundaries
$$
0,1,3,5,8,11,16,22,30,40,54,72,95,125,165,220,290,390,520,1422 .
$$

Put $I=\|F_w\|^2/D$. Let $S$ be the sum over all 37 erasures of their squared integrals weighted by the mean signed price on each retained cell, divided by $D$. The mean uses independent uniform residuals in the 36 cells before evaluating the price. These residuals give a lower bound for the true signed integral by monotonicity of the density and the price, including for signed $F_w$. Define $Q=\|E_{ab}F_w\|^2/D$. For a retained 35-slot size $T$ put
$$
C=\frac1D\int\frac{2|E_{ab}F_w|^2}{(1/2-T)^2}\,d\lambda_c^{35}.
$$
Let $L,U$ use $yh,(y+35)h$ respectively in place of $T$, with $y$ the sum of the 35 retained indices. Then $L\le C\le U$. The [spectral tests](verify_bands37.py) give

| Comparison | Lower bound from one trial | Strict upper bound for all trials |
|---|---:|---:|
| $\max_{w\ne0}(S-C)/I$ | 0.996749 | 0.996816 |
| $\sup_{Q>0}(S-I)/Q$ | 3.010 | 3.012 |

The first row uses $U$ on the lower side and $L$ on the upper side. The second measures the maximum affordable constant for a hypothetical penalty proportional to $Q$. Before changing endpoint weights the first quotient is between 0.987734 and 0.988330. The improvements include the decline in single-site score. Only the second part of this note accounts for the four upper gates and the small-fragment loss. The two rows use different trials.

## 2. Building and checking the forms

[The coefficient file](trials37.json) stores integer numerators with denominator $10^9$. In the symmetric sector use row order $(0,0),(1,0),(1,1),(2,0),\ldots$ and reflect. Any ordered matrix splits as its symmetric and alternating parts. Every quadratic form above is invariant under exchange of the endpoints, so the mixed terms vanish. The alternating part has $Q=C=0$. Both sectors, of dimensions 190 and 171, are checked separately for each upper bound. See also the [operator argument](schur.md) for a different, abstract reduction.

Use $p_i$, $\theta_i$ and $\mu_j$ as in [the original calculation](profile37.md). Set $B=\sum_j\mu_jp_0(j)^2 z^j$, $A_i=\sum_j\mu_jp_i(j)p_0(j)z^j$, $A_{ij}=\sum_u\mu_u p_i(u)p_j(u)z^u$. The three moment arrays on $m$ interior axes represent no marked factor, one mark, or one mark from each of two copies of the profile. They are
$$
Z=B^m,\quad U_i=mA_iB^{m-1},\quad
V_{ij}=m A_{ij} B^{m-1}+m(m-1) A_i A_j B^{m-2}.
$$
In this section $U_i$ is a moment array, independent of the cost $U$. To append a retained band, restrict $B,A_i,A_{ij}$ to its cells, denoting those polynomials by primes. Update simultaneously by
$$
Z'=ZB',\quad U'_i=U_iB'+ZA'_i,\quad
V'_{ij}=V_{ij}B'+U_iA'_j+U_jA'_i+ZA'_{ij}.
$$
These rules enumerate whether a mark is in the appended slot. Truncate at degree 1421, then contract $[z^y]V_{ij}$ with the coefficient vectors at $y$ of the two profiles being paired. For erasure in one band, use the original coefficient-erasure rule restricted to that band.

- For $I$, append both endpoints to 35 interior slots and divide by 37.
- For the interior part of $S$, erase one interior slot, append both endpoints to 34 remaining interior slots and multiply the priced sum by $35h/37$.
- For one endpoint contribution, erase the endpoint separately in every possible band, append the other endpoint to 35 interior slots and take the priced Gram matrix, scaled by $h/37$. The two contributions agree within either exchange sector.
- For $Q,L,U$, erase both bands, use 35 interior slots and scale the Gram matrix by $h^2/37$, applying the appropriate layer multiplier. Equal traces under endpoint exchange allow combining the two ordered coefficients.

[The C++ contraction](bands37.cpp) propagates absolute errors. Input centers are round-trippable binary64 values, with [radii checked against rational inputs](bands37.py). For a product of balls $(x,r),(y,s)$ the propagated input error is $r(|y|+s)+|x|s$. For sums it is $r+s$. Add $2^{-51}$ times the absolute rounded center and $10^{-300}$ to cover rounding and underflow, then inflate the positive expression by $1+2^{-46}$. Under IEEE binary64 round-to-nearest each normal operation costs at most $2^{-53}$ in relative error. Fewer than 12 such operations affect any radius calculation, with absolute underflow error at most $2^{-1075}$ per operation. On these inputs no radius term is amplified after underflow within a single update. Overflow or nonfinite output invalidates the run. Use strict compilation as below.

[The integer verification](spectrum37.py) rounds matrix endpoints outward at scale $10^{19}$. To prove positive definiteness of $\alpha I+\beta L-S$ or $I+\beta Q-S$, clear denominators, double the matrix midpoint and subtract the row sums of the doubled error radii from the diagonal. This gives a lower bound in quadratic form order by $2|xy|\le x^2+y^2$. At a positive pivot $d$ subtract $\lfloor vv^\top/d\rfloor$ entrywise. Subtract the remaining dimension from each surviving diagonal to pay for all rounding errors by the same argument. Positive pivots at every step certify strict positivity. The lower bounds evaluate the stored trials directly with signs respected. Floating searches provide candidates only.

## 3. Restoring gates for the bounded trial

Use the symmetric trial named **gated** in the coefficient file, with entries in $[0,1]$. It was found by coordinate ascent on $S-I-2.32Q$ in this box. Write $V=G w$ with $G$ the original gated profile. The [lower-gate bound](lower37.md) uses only absolute section domination by $|F|$, and the insertion bound for the ordinary quadratic sum needs only $\|V\|^2/D\le1.000000000042$. Thus its full cost 328,560 ticks still applies.

For the four upper gates retain all notation and tick conventions of [the first-failure proof](li_margin.md), converting caps to actual units below. Assign disjoint first failures and write $i_r$ for their masses using $F_w^2/D$. Each is still at most $\bar I_r$. The denominator credit is exactly $\sum i_r$. The old negative square bound applies because $|F_w|\le |F|$, and [no marked insertion reaches the repriced outer tail](tail37.md).

For interior erasures the multiplier is fixed on the retained configuration. For an endpoint erasure at a retained opposite band $b$, write
$$
E_iF_w=t_b E_iF+R_i,\qquad R_i=E_i((w-t_b)F).
$$
The constants $0\le t_b\le1$ are stored as **anchor**. The terms using the first summand and the interior terms are bounded by the old $J,K$ caps, since their multipliers are at most one. In particular the linear term for gate $r$ still has main bound $2\sqrt{m_r i_r\bar K_r}$, using the modified mass on the inserted side. Together with the credit this gives the original cap. Only the following two residuals need to be added.

**Retained failures.** Write $A=\sum_r\bar I_r$, $J=\sum_r\bar J_r$, $e=\max_{a,b}|w_{ab}-t_b|$. If the retained axes fail a gate then every insertion fails. On such sections $R_i$ can be formed with $F-G$ in place of $F$. Its squared norm summed over the two endpoints and divided by $D$ is bounded by
$$
B_0=\frac2{37}\,1.068832\, A e^2.
$$
Indeed dominate by $e E_i|F-G|$, use symmetry of $|F-G|$ and apply the [weighted insertion inequality](li_margin.md) to this latter function. The reference retained-failure squared norm on these two axes is at most $2J/37$ by symmetry. The extra signed loss is at most $B_0+2\sqrt{2JB_0/37}<0.000001201$ because the price is at most one.

**Restoring insertions.** On passing retained axes the remaining linear cross term is bounded by Cauchy–Schwarz. The inserted squared norm, divided by $D$ and summed over both endpoints, is at most
$$
M=\frac2{37}\sum_r m_r\bar I_r.
$$
This uses domination by the symmetric original square on disjoint first failures with the restoring-axis condition. For the other factor every such insertion requires a fragment above $b_*=0.009$. On a retained slice $y$ of 36 indices let $\ell=(1422-y)h$. If $\ell\le b_*$ the insertion mass is zero. Otherwise a bound on the available marked mass times the squared price is
$$
d_y=\min\{\ell-b_*,\ell\log(\ell/b_*)-\ell+b_*\}
       \max(1,(-\pi_{20(y+36)})_+)^2 .
$$
The first term uses the length density bound, the second the marked-point integral in [Section 5 of the gate proof](li_margin.md), extending the upper integration limit to $\ell$ if it exceeds the fragment cap. Monotonicity bounds the squared price on the whole slice. Disjointness avoids a sum over gates in this factor. The additional loss is at most
$$
2\sqrt{M\, D^{-1}\sum_{i=a,b}\int d_y R_i^2}<0.000005620 .
$$
This last integral uses the one-endpoint Gram calculation replacing the signed price by an upper bound on $d_y$. Anchors were fitted by minimizing this positive quadratic expression with each retained band fixed.

## 4. Remaining comparison on actual primes

The [checker](verify_bands37.py) gives $S-I>0.001376698$, all costs together below $0.000260449$, and a directly rounded surplus lower bound $\Delta>0.00111625$. Also $I<0.8834781$. For $Q(V)=\|E_{ab}V\|^2/D$ we obtain
$$
\sqrt{Q(V)}\le\sqrt{Q(F_w)}+0.000200835,\qquad Q(V)<0.00048164.
$$
Indeed the difference of the double erasures is bounded pointwise by $E_{ab}|F-G|$, to which the symmetric two-erasure estimate in [the original check](profile37.md) applies. The checker compares unrounded rational bounds and obtains $\Delta>2.317Q(V)$.

Let $I_V=\|V\|^2/D$. It is positive since $I_V\ge I-A$ and the computed $I$ is above 0.88. With the arithmetic hypotheses stated above the lower limit of the expected number of primes minus one is at least $\Delta/I_V$. This proves the sufficient test at the beginning since $q(V)=Q(V)/I_V$. It does **not** prove the test. The signed finite score and the two-coordinate integral are computed from the profile alone. Nothing in the computation estimates the actual arithmetic joint probability from above.

## Reproduction

Use the pinned JSON from [the replay instructions](profile37.md). Python 3.9 or later and a C++17 compiler with strict IEEE binary64 arithmetic are sufficient. All generated matrices can be discarded and reconstructed from the pinned input.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 bands37.py /tmp/prime37-input.json /tmp/bands37 > /tmp/bands37.json
python3 verify_bands37.py /tmp/bands37.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v
~~~

The optional search runs with the same matrix file as the single argument to [spectrum37.py](spectrum37.py). The [tests](test_bands37.py) include a separate exact enumeration with 37 slots and three grid indices, testing both exchange sectors and the marked residual. The all-ones vector is checked against the independent integer contractions.
