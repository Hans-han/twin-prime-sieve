# Using the inner prime comparison for the endpoint pair

**Hans Han · Conditional research draft · 15 December 2026**

For the **original** 37-shift arithmetic square let $P_x$ be the probability that the shifts 0 and 168 are both prime. We obtain

$$
\limsup_{x\to\infty} P_x < 0.010481791 .
$$

This upper limit of **1.0481791%** improves on [1.2496112%](gatemass37.md) by about 16.12%. It uses a stronger analytic hypothesis. We assume [Xinrui Li v1, (52), §§4.4, 6.1 and 10](https://hexagonmath.org/pdf/2612.01881v1#page=34) for the prime test on the original inner layers, and keep the imported first three deleted mass bounds. The fourth mass bound is from [the tilted gate calculation](gatemass37.md). We do not certify the proof of (52). The new bound remains about 5.82 times the sufficient threshold of 0.1801713% from the signed comparison, so it does not settle the gap of 166.

## 1. A support certificate

Use $a,b$ for the two endpoints, $a$ for the prime-detecting position, and the [notation of the mixed pair estimate](hybrid37.md) including $B,M,D,H_i$ and the wheel $W$. Here $c=.1499$, $h=1/5000$ and $\alpha=.26247$.

Consider a 36-slot test omitting $a$, with arbitrary uniformly bounded coefficients, subject to the following restrictions on each leg.

* Squarefree product prime to $W$, all fragments at most $c$, total length at most $\alpha$.
* Pass all four upper gates and the 45 lower gates of [Li §3.3](https://hexagonmath.org/pdf/2612.01881v1#page=8) on these 36 slots.

The sum of the slot indices is then at most 1312. We claim that the prime-weighted diagonal estimate in [hybrid37, §3](hybrid37.md) applies to this test under just the stated distribution hypothesis.

Take a compatible pair of legs and a set of active primes as in the congruence expansion there. Write $Q$ for $W$ times their product. For $Q\le x^{.49998}$ use the classical Bombieri–Vinogradov argument already given, with the sum of errors restricted to this range. Now let $Q>x^{.49998}$. Since $W<x^{.00001}$ eventually and each leg has length at most $.26247$, each must have length greater than $.23750$.

The delicate point is that (52) uses the moduli from the original **nonzero** coefficients. To see that $Q$ belongs to this family, put every prime on each leg into one common retained slot, leaving the other 35 empty. This keeps both total layers and every gate test unchanged. For the collapsed slot let $j$ be the grid index. It lies between 1186 and 1312 (the slightly wider lower range is harmless). For an erased axis of index $i$ with $i+j\le1421$, the original mother profile has the sign of

$$
\sum_k \theta_k(i+j)
\left(35\,\frac{p_k(0)}{p_0(0)}
 +\frac{p_k(j)}{p_0(j)}+\frac{p_k(i)}{p_0(i)}\right).
$$

The $p_k$ are the nine basis arrays in the pinned input. All $p_0$ are positive. [The checker](innerpair37.py) clears the positive denominators and verifies strict negativity for all **21,971** such pairs. Thus every nonzero contribution to the erased coefficient has one sign. The divisor 1 in the erased position contributes strictly, since the 36 positions already pass the four upper gates. The lower gates still pass after erasure. Both collapsed legs therefore have nonzero original coefficients.

The same active primes can be selected on these legs, choosing hits on the same leg or legs as before. They are compatible since the owner is common. This places $Q$ in the original modulus family. The colouring is independent of that witness for membership. [Li (19)–(21)](https://hexagonmath.org/pdf/2612.01881v1#page=11) allow every colouring by the 36 retained slots. In the inner test $(0,0)$ the label is the genuine prime indicator, with layer sum within the $.524960$ threshold.

For clarity, with $L=\log x$, (52) bounds by $O(xL^{-39})$ the sum over the original modulus family of $\tau(Q)^7$ times the absolute prime discrepancy for any one coherent colouring. The centre is the unit average on the shifted interval. For an active prime the owner assignment can be averaged over random colourings, multiplying by 36 to restore the selected colour. With that owner fixed there are three hit patterns. A single hit on one leg contributes $p/(p-1)$ and the other leg has constant mass $1+36/(p-1)$. A double hit contributes $(p/(p-1))^2$. Thus the total is at most $3(p/(p-1))^{72}$, using $1+36/(p-1)\le (p/(p-1))^{36}$. The nonhit primes also cost at most $(p/(p-1))^{72}$ each. Consequently the fibre cost is at most a constant times

$$
108^{\omega(Q/W)}\prod_{p\le x,\ p\nmid W}(1+1/(p-1))^{72}
\ll \tau(Q)^7 B^{72}.
$$

Only the two-leg amplitude bound enters this estimate. Summing over the fixed finite layer pairs, the normalized error is $O(B^{-72}B^{72}xL^{-39}/M)=o(1)$. In the centre, $Q<x^{.525}$ and the shifted prime exceeds every factor of $Q$, so the unit count is the full prime count in the interval. The main-term calculation of [hybrid37, §3](hybrid37.md) now gives the asserted diagonal estimate.

## 2. The inserted axis

Keep the ordinary two-axis extension of [hybrid37, §2](hybrid37.md) at radius $\beta$ tending to $1/2$ from below. For the one-axis extension take the retained 35 positions $z$ of total length $T$, and insert one root on slot $b$ of total length at most $c$ such that the resulting 36 positions have length at most $\alpha$ and pass the gates of §1. Write $R(z)$ for the physical mass of these insertions. The corresponding finite harmonic sum uses precisely these restrictions and coprimality, with the same normalization as before. On an actual prime pair the two extensions still sum exactly to the original arithmetic test, because the denominator for their coefficient uses this restricted insertion volume as well.

With $q=.18$, put

$$
k(z)=\frac1{q(1/2-T)^2/2+(1-q)R(z)} .
$$

If $V=G w$ denotes the original upper-gated profile times an arbitrary endpoint multiplier $|w|\le1$ (here $w=1$ for the reported bound), we have

$$
\limsup_{x\to\infty}\frac{\sum_n\Pi_a\Pi_b A(n)^2}{MD}
\le\frac1D\int k(z)|E_{ab}V(z)|^2\,d\lambda_c^{35}(z) .
$$

Indeed weighted Cauchy–Schwarz splits the two extensions at finite $x$. The two diagonal estimates apply by construction. Their coefficients are bounded because the ordinary volume has weight $q>0$ and contains the support of the two erased roots. For the limit use the replicated-root moment argument of [hybrid37, §4](hybrid37.md) with the extra gate tests. Lower-gate boundaries have measure zero since the sum of lengths below a fixed positive threshold has a density. Upper-gate thresholds are positive, so the atom of the marked sum at zero causes no discontinuity of positive measure. On $T\le .2916$ the ordinary limiting volume is bounded away from zero uniformly for $\beta$ close to $1/2$.

## 3. Accounting for missed insertions

Set $H=Fw$ with $F$ the ungated profile, $g=E_{ab}H$, and use $d\mu=d\lambda_c^{35}/D$. Write

$$
R_0(T)=\min(c,(\alpha-T)_+),\quad
v(T)=2/(q(1/2-T)^2),\qquad
k_0(T)=1/(1/v(T)+(1-q)R_0(T)).
$$

The insertion without the gates has mass $R_0$ because the total-length density is one up to $c$. For $\ell=R_0-R$ we have

$$
k\le k_0+(1-q)k_0v\,\ell,\qquad
k^2\le k_0^2+(1-q)k_0v(k_0+v)\ell .
$$

These follow by taking the difference of the reciprocals, using $k\le v$. Both coefficients of $\ell$ are increasing in $T$.

For $k_0,k_0^2$ use the exact convolution of 35 uniform residuals with the same $1/40$ upward grid rounding as in [hybrid37, §5](hybrid37.md). For missing length at upper gate $r$ use its exponential tilt from [gatemass37, §§1–2](gatemass37.md), including the parameters in its table in §4. If the retained cell indices sum to $y$ and the inserted slot index is $j$, then

$$
j\le\lfloor c/h\rfloor=749,\qquad y+j\le\lfloor\alpha/h\rfloor=1312 .
$$

With $\mu^{(r)}_i$ the normalized tilted upper masses in that calculation and $r_n$ the corresponding exponential compensation, replace the 35 slot masses by $h\mu^{(r)}_i$. Multiply the resulting sum of $g^2$ on layer $y$ by

$$
h\sum_{j\le\min(749,1312-y)}\mu^{(r)}_j r_{y+j}.
$$

This bounds the integral of $g^2$ times missing insertion length due to this upper gate. The factor $g$ itself is always computed with **ordinary** erasures. Apply each of the two increasing loss coefficients at $T=(y+35)h$ and sum over the gates.

A lower gate can fail only if it already fails on the 35 retained slots. Bound the integral of $g^2$ on those failures by the exponential masses of [lower37](lower37.md) on the 35 slots, with the same multiplicities $1,1,1,1,41$. The density bounds there concern a single slot and the total threshold for failure remains unchanged. Charge these failures at the full price $v(.2916)$ or its square. This gives upper bounds $T_1,T_2$ for the respective integrals of $kg^2$ and $k^2g^2$.

| Source | First integral below | Second integral below |
|---|---:|---:|
| Full insertion before gates | 0.010261953 | 0.249717 |
| Upper-gate loss | 0.000013692 | 0.001874 |
| Total, including lower gates | 0.010275645 | 0.251591 |

The lower-gate failure mass in this calculation is below $3.3\cdot10^{-17}$. The checker uses unrounded enclosures internally.

## 4. Final probability

The deleted mass bound $A_0=0.000044792529$ gives $\|E_{ab}(V-H)\|_{L^2(\mu)}\le e<0.000195299$ by [the revised insertion estimate](gatemass37.md). This includes every bounded endpoint multiplier since $|E_{ab}(V-H)|\le E_{ab}|G-F|$. By Cauchy–Schwarz the pair charge is at most

$$
T_1 + 2 e\sqrt{T_2}+v(.2916)e^2 .
$$

For $w=1$ this is below $0.010481321$ and the gated mass is above $0.9999552075$. Dividing the unrounded bounds gives the stated probability. For any changed multiplier the ordinary erased profile, all contractions and the denominator must be recomputed. The argument does not assert a single-site lower bound for a changed weight.

## Reproduction

Use the [pinned input](profile37.md). The [tests](test_innerpair37.py) include the support sign checks, endpoint inequalities, offset rounding and numerical replay.

~~~sh
python3 innerpair37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_innerpair37
~~~
