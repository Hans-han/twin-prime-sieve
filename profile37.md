# The missing pair estimate for a gap of 166

> **Earlier checkpoint.** The [revised fixed-weight calculation](tail37.md) supersedes the numerical surplus and the probability threshold below. The [endpoint-band study](bands37.md) addresses a separate family of modified weights.

**Hans Han · 15 December 2026 · Computational research draft**

[Li's 37-shift preprint](https://hexagonmath.org/pdf/2612.01881v1) reports a gap of 168. The only two shifts in its tuple farther apart than 166 are 0 and 168. We recompute the ungated numerical integrals, give a conditional sufficient estimate for this one pair and test a natural class of upper bounds against it. All arithmetic conclusions about primes here assume the original prime comparison and the component estimates specified in [the revised calculation](li_margin.md).

## Main comparison

Let $P_x$ be the probability that $n$ and $n+168$ are both prime under the actual probability law proportional to the upper-gated sieve square on Li's wheel interval. With the refined base, the new sufficient condition is

$$
\liminf_{x\to\infty} P_x < \frac{1115068407}{1000000000042}.
$$

This follows because a translate containing no two primes at distance at most 166 has prime count at most one plus the indicator of the endpoint pair. A strict liminf inequality suffices along a subsequence since the prime-count lower bound holds in the lower limit over all scales.

For a geometric comparison write $F$ for the symmetric ungated profile in Li (6), $G$ for its restriction to the four upper gates, $h=1/5000$, $D=37h^{37}$ and $S=0.2916$. Write $E_{ab}$ for integration in the two endpoint coordinates under Li's physical fragment measure $\lambda_c$, $c=0.1499$. Define

$$
Q(V)=\frac{\|E_{ab}V\|^2}{D},\qquad
C_b(V)=\frac{1}{D}\int \frac{2\,|E_{ab}V|^2}{(b-T)^2}\,d\lambda_c^{35}.
$$

Here $T$ is the sum of the 35 retained physical lengths. The parameter $b$ in the subscript of $C$ is a support radius, independent of the endpoint names. Use the integrand only where $T<b$ and require the trace to vanish elsewhere.

| Quantity | Enclosure or lower bound |
|---|---:|
| Ungated $Q(F)$ | 0.000743886286955144 to 0.000743886286955145 |
| Gated $Q(G)$ | 0.000732971 to 0.000754882 |
| Gated $C_{1/2}(G)$ | greater than 0.013099 |
| New guaranteed surplus in the same reference unit | 0.001115068407 |

Thus $\liminf P_x\le 1.477 Q(G)$ **would suffice**, since $1.477\cdot0.000754882<1115068407/1000000000042$. We have no proof of such a comparison. The integral $Q$ has no prime indicator in it. Its value cannot be substituted for $P_x$.

On the other hand, a full-square charge of the form $C_{1/2}(G)$ already exceeds **11.74 times** the revised surplus. Even $C_1(G)\ge2Q(G)$ is too expensive. This rules out covering that particular charge from this guaranteed surplus. It does not rule out a better estimate of the true probability. A related triangular construction appears in [Allahyar and Yianni v2, §6.2](https://hexagonmath.org/pdf/2612.00427v2#page=25), with a different tuple and weights. [The general projection argument](projection.md) explains which auxiliary squares have this cost and gives bounds without reading the profile coefficients.

## 1. Independent computation of the integrals

[profile37.py](profile37.py) takes Li's [original witness file](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_witness_2.json) as its only external input. It verifies the SHA-256 given on page 41 of the preprint. The numbers below are from [the resulting integer intervals](profile37.json). Each row gives the lower endpoint in units of $10^{-18}$, and the upper endpoint is one unit larger.

| Ungated quantity | Lower integer |
|---|---:|
| $\int F^2/D$ | 1,000,000,000,041,929,046 |
| $\sum_i\int(E_i F)^2/D$ | 1,026,825,131,915,661,606 |
| 40-subcell signed lower sum | 1,001,043,559,689,173,758 |
| Continuous uniform-offset signed lower sum | 1,001,373,198,550,591,321 |
| $Q(F)$ | 743,886,286,955,144 |
| Lower grid estimate for $C_{1/2}(F)$ | 13,413,022,861,278,965 |
| Upper grid estimate for $C_{1/2}(F)$ | 14,007,381,022,202,311 |
| Lower grid estimate for the dual expression at 20 in Section 3 | 78,841,455,179,972,710 |

The 40-subcell and continuous-offset values reproduce, at the precision used there, the [paper's original comparison](https://hexagonmath.org/pdf/2612.01881v1#page=41) and the [supplementary calculation](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_base_2.json) respectively. The fine offset integration is credited to the supplement. The changes to the gate costs are given [separately](li_margin.md).

### Contraction rule

Write $j_i=\lfloor t_i/h\rfloor$, $y=\sum_i j_i$, and truncate all total indices at $J=1421$. Divide each physical cell mass by $h$ to obtain $\mu_j$. On the active range the length density is $1$ up to $c$, then $1-\log(t/c)$ because $(J+1)h<2c$. Thus use the primitive $t$ up to $c$, then $2t-c-t\log(t/c)$. The nine input profiles are $p_\ell$, with $p_0$ the unmarked profile. For $d$ coordinates consider

$$
V_d(\mathbf j)=\sum_{\ell=0}^8 v_\ell(y)
\sum_{a=1}^d p_\ell(j_a)\prod_{i\ne a}p_0(j_i).
$$

At $d=37$ use the witness coefficients for $v$. To integrate out one coordinate, with the factor $h$ removed, replace the coefficients by

$$
v'_\ell(y)=\sum_{j=0}^{J-y}\mu_j p_0(j)v_\ell(y+j)
+\frac{\mathbf1_{\ell=0}}{d-1}\sum_{s=0}^8\sum_{j=0}^{J-y}
\mu_j p_s(j)v_s(y+j).
$$

The second term covers the case in which the integrated slot was marked. The $d-1$ terms marking a remaining slot with $p_0$ are identical. Apply once and twice to get the 36- and 35-slot profiles.

Put $A_{ij}(z)=\sum_{u=0}^J \mu_u p_i(u)p_j(u)z^u$. For each $d$ and $y$ form

$$
R_d(y)=\sum_{\ell,s} v_\ell(y)v_s(y)
[z^y]\left(A_{\ell s}A_{00}+(d-1)A_{\ell0}A_{s0}\right)A_{00}^{d-2}.
$$

The coefficient is taken after multiplication by the final power. This is the squared integral on that slice in grid units divided by $d$, by separating equal and distinct marked positions. In particular the ordinary sum is $\sum R_{37}$, the single-coordinate sum is $36h\sum R_{36}$ and the pair integral is $(35h^2/37)\sum R_{35}$. The retained physical length on a 35-slot slice lies between $yh$ and $(y+35)h$. The integrands multiplying the pair slice sums for both cost and dual bounds are increasing in this length, so the two grid edges give valid bounds.

### Signed prices and the offsets

Use Li §12.1's nonincreasing signed prices at layer $\lceil 10^5 \sum t_i\rceil$ on the 36 retained axes. Inside each cell the true residual lengths are independently biased towards smaller values relative to uniforms, since the density is nonincreasing. The squared ungated erased profile is constant there. Using uniform residuals gives a lower bound including for negative prices. Rounding each uniform upwards to the nearest fortieth gives the coarser version.

For 36 independent unit uniforms, the probability their sum is at most $v/20$ is

$$
\frac{\sum_{i=0}^{\lfloor v/20\rfloor}(-1)^i\binom{36}i(v-20i)^{36}}{36!\,20^{36}} .
$$

This follows by subtracting translated simplexes outside the unit cube. First differences weight the 720 possible offset layers for each retained total $y$, starting at $20y+1$. In the coarser computation use integer coefficients of $(z+\cdots+z^{40})^{36}$ in pairs, divided by $40^{36}$.

### Certified arithmetic

A vector is stored as integer midpoints $a_i$ and one absolute error $e$, all divided by $10^{48}$. The scaled error numerator of a product before rescaling is at most $e_a\|b\|_\infty+e_b\|a\|_\infty+e_ae_b$. For convolution use the two $\ell^1$ norms and multiply the last term by the vector length. Round outward on rescaling. Logarithms use the first 55 odd terms of twice the inverse hyperbolic tangent with a geometric remainder. All other integrations here reduce to finite sums and products. Decimal arithmetic serves only to multiply packed integers, with both inexact and rounded operations trapped. Each signed coefficient has magnitude strictly below half the packing base, so adding half a unit per digit makes decoding exact. [Tests](test_profile37.py) compare this method with direct convolution and small marked-profile sums.

## 2. Passing to the gated profile

The four upper caps give $\|F-G\|^2/D\le A=0.000046189832$ by a union bound. For any symmetric $V$ in $d$ slots supported at total length at most $S$, the elementary bound

$$
\|E_iV\|^2 \le S\frac{\log d}{d-1}\|V\|^2
$$

follows by Cauchy–Schwarz along slot $i$ with weight $S-\sum_{j\ne i}t_j+(d-1)t_i$. The integral of the reciprocal is at most $\log d/(d-1)$ by the density bound, and summing the weights gives $dS$. The case of a zero-length slice has zero integral. Apply this twice to the symmetric difference $F-G$. Its first erasure is symmetric in the remaining coordinates. Hence

$$
\sqrt{Q(F-G)}\le S\sqrt{\frac{A\log37\log36}{36\cdot35}}<0.000200835 .
$$

The triangle inequality in either direction gives the two bounds on $Q(G)$. Likewise

$$
\sqrt{C_{1/2}(G)}
\ge \sqrt{C_{1/2}(F)}-\frac{\sqrt{2Q(F-G)}}{1/2-S}.
$$

Substitution proves the cost floor in the main comparison.

## 3. A necessary change in the weight

Keep the same reference unit $D$, radius $S$ and target charge $\delta=0.001115068407$. For any competing profile $V$, even without symmetry, supported on total length at most $S$ and with $C_{1/2}(V)\le\delta$,

$$
\frac{\|V-G\|}{\sqrt D}>0.2309.
$$

For fixed retained coordinates of total length $T$, Cauchy–Schwarz bounds the squared norm of the integral functional on the two free axes by $(S-T)^2/2$, the area of the available triangle. Completing the square along this functional gives for any $\tau>0$

$$
\frac{\|V-F\|^2}D+\tau C_{1/2}(V)
\ge \frac1D \int
\frac{2\tau |E_{ab}F|^2}
{(1/2-T)^2+\tau(S-T)^2}\,d\lambda_c^{35}.
$$

Indeed the fibre cost is bounded below by the minimum over real $u$ of $2|u-E_{ab}F|^2/(S-T)^2+2\tau u^2/(1/2-T)^2$. With $\tau=20$, the certified right side is greater than $0.0788414551799727$. Subtract $20\delta$, take the square root, and subtract $\sqrt A$ by the triangle inequality. This is a necessary displacement at a fixed cost target. It gives no assurance that a candidate at that distance will preserve the prime score.

## Reproduction

The scripts read fixed mathematical data and require Python 3.9 or later. They do not execute downloaded code. From the project directory the following reproduces the bounds with the pinned external data.

~~~sh
curl -fLsS https://raw.githubusercontent.com/Clrs17/PrimeGaps168/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_witness_2.json -o /tmp/prime37-input.json
python3 profile37.py /tmp/prime37-input.json > /tmp/prime37-replay.json
diff profile37.json /tmp/prime37-replay.json
python3 li_margin.py /tmp/prime37-input.json
python3 endpoint37.py
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v
~~~

The replay does not compile the source project's Lean formalization or recertify the 60 integral inputs, the 12 upper-gate readouts, the grouped failure caps or the analytic distribution statements.
