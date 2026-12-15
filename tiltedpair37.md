# Bounding the two-axis erasure error on the failed gates

**Hans Han · Conditional research draft · 15 December 2026**

We improve the weighted pair bound by evaluating the first-order error only where a deleted insertion can actually change the score. For the original symmetric 37-slot arithmetic weight the results are

| Arithmetic input | Earlier probability upper limit | Revised upper limit | Revised charge below |
|---|---:|---:|---:|
| [Bombieri–Vinogradov](hybrid37.md) with [updated masses](gatemass37.md) | 1.2496112% | **1.2302109%** | 0.012301558 |
| [Li's inner prime estimate](innerpair37.md) | 1.0481791% | **1.0313941%** | 0.010313479 |

Both rows take the first three numerical mass caps from [the original ledger](li_margin.md) and the fourth from [the tilt calculation](gatemass37.md). The second also requires the prime case of [Li's (52)](https://hexagonmath.org/pdf/2612.01881v1#page=34). Compared with the starting figure in the first row the last bound is 17.46% smaller, using the additional hypothesis. It remains above the sufficient threshold for a gap of 166.

## 1. Expansion of the lost trace

Use the [inner pair notation](innerpair37.md). Let $F$ be the original symmetric profile before the four upper gates, $G$ its restriction after the gates and $w$ any multiplier of absolute value at most one on the two endpoint indices. At 35 retained slots $z$ put

$$
g=E_{ab}(Fw),\qquad
\delta=E_{ab}((F-G)w),\qquad d\mu=d\lambda_c^{35}/D .
$$

The trace after deletion is $g-\delta$. All prices below are restricted to total length $T\le .2916$. Let $k$ be the full price in the specified comparison with mixture $q$, either $107/250$ for the first row or $9/50$ for the second. In each case take $k_0$ as the price before losses in the one-axis auxiliary test. Thus $k_0=k$ in the first row. We have

$$
0\le k_0\le k\le v_*=\frac2{q(.5-.2916)^2},\qquad
\|\delta\|_{L^2(\mu)}\le e
$$

by the [two ordinary insertions](gatemass37.md), using the unrounded square-root bound for $e$. Denote by $E$ the event that the 35 retained slots already pass all four upper gates. Outside $E$ the post-deletion trace is zero. Consequently
$$
\int k(g-\delta)^2\,d\mu
\le T_1+v_*e^2
    +2\left|\int_E k_0 g\delta\,d\mu\right|
    +2e\sqrt{R_2}.
$$
Here $T_1$ is the earlier upper bound for $\int kg^2\,d\mu$. In the first comparison $R_2=0$. In the second it is the sum of the upper-gate correction for the second integral and the lower failure bound times $v_*^2$ from [the inner calculation, §3](innerpair37.md). Indeed $(k-k_0)^2\le k^2-k_0^2$, and that calculation majorizes the integral of the latter against $g^2\,d\mu$. The proof permits either sign of $g$.

## 2. Counting restoring pairs

Split the last remaining integral by the **first** failed gate $r$ of the full 37-slot configuration. Apply Cauchy–Schwarz for each $r$ before performing either insertion. In the first factor bound $|Fw|^2\le F^2$. On $E$ the deleted pair must touch at least one slot marked at gate $r$. The total number of marked slots on a full configuration that can be restored by some deletion of two slots is at most

$$
m'_r=\min\left(\left\lfloor1421/d_r\right\rfloor,\
 2+\left\lfloor(M_r+1)/d_r\right\rfloor\right),
$$

where $d_r$ and $M_r$ are in grid units as in [gatemass37, §4](gatemass37.md), using the floor of the threshold for $M_r$. Each marked slot has index at least $d_r$ and contributes strictly more than $d_r$ marked length. The 35 retained slots contribute less than $M_r+1$. This gives $m'_r=5,7,13,28$ in order.

Since $F^2$ and the first-failure event are symmetric in the 37 positions, the bound on the first squared norm, after division by $D$, is

$$
I'_r=\left(1-\frac{(37-m'_r)(36-m'_r)}{37\cdot36}\right)\bar I_r .
$$

Indeed one may average the choice of the erased pair over all ordered distinct pairs after dropping the multiplier. Configurations that admit no restoring deletion contribute zero. The $\bar I_r$ are the four supplied caps in ordinary units.

## 3. A second tilted contraction

The other squared norm has integrand $k_0(T)^2g(z)^2$ on the full failure with a positive mark on at least one erased slot. Dropping the earlier pass requirements and all other restrictions apart from grid support enlarges this integral. Use the tilt $\mu_j^{(r)}$, positive-mark bound $b_j^{(r)}$ and compensation $r_n$ of [gatemass37, §§1–2](gatemass37.md). For retained index sum $y$ use the insertion factor

$$
2h^2\sum_{i+j\le1421-y}\mu_i^{(r)} b_j^{(r)} r_{y+i+j}.
$$

The factor two permits either slot to have the positive mark. The 35 retained slot weights are $h\mu_j^{(r)}$ and $g$ is computed with the original physical cell weights before tilting. Since $k_0$ is increasing, use $k_0((y+35)h)^2$. Let $B_r$ be the resulting integrated bound, divided by $D$. The two convolutions above and the usual 35-slot squared Gram sum give this value with outward rounding. Thus

$$
\left|\int_E k_0 g\delta\,d\mu\right|\le\sum_r\sqrt{I'_r B_r}.
$$

[The verifier](tiltedpair37.py) replaces the old cross bound $2e\sqrt{T_2}$ by the smaller of that bound and $2(\sum_r\sqrt{I'_r B_r}+e\sqrt{R_2})$. All other terms are unchanged. The two prices use different comparisons of the same original law. The same correction applies to a bounded modified multiplier with its own erased profile, charge and mass. It gives no transfer theorem for a modified single-site score.

## Reproduction

The [tests](test_tiltedpair37.py) include the marked pair counts, baseline prices and replay from the [pinned witness](profile37.md).

~~~sh
python3 tiltedpair37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_tiltedpair37
~~~
