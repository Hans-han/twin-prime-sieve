# Optimizing the ratio of endpoint cost to available surplus

**Hans Han · Conditional research draft · 15 December 2026**

Take the [19 bands on each endpoint](bands37.md), the [adaptive single-site prices](adaptive37.md), the [revised fourth gate](gatemass37.md) and the [first-failure bound for the cross term](tiltedpair37.md). Optimize the fraction of the mixed pair charge that can be paid from the surplus. We give a trial and an obstruction for each of two one-prime insertion regions. The obstruction allows **every** mixture weight $0<q\le1$ and all 361 real endpoint multipliers of absolute value at most one.

| One-prime insertion | Trial $q$ | Affordable fraction above | Universal cap below | Sufficient probability cut above | Probability upper limit below | Ratio below |
|---|---:|---:|---:|---:|---:|---:|
| [Bombieri–Vinogradov](hybrid37.md) | 0.476 | 17.336% | 17.508% | 0.154505% | 0.891255% | 5.76842 |
| [Inner comparison](innerpair37.md) | 0.210 | 20.508% | 20.794% | 0.155674% | 0.759102% | 4.87621 |

The last column divides the upper estimate of the probability by the sufficient threshold using unrounded enclosures. In particular neither calculation proves $H_1\le166$. A sufficient cut applies to the lower limit of the pair probability. The true probability is unknown. The two probability laws and the original symmetric law differ.

The optimization bounds concern a **numerical method** for bounding this probability. For the arithmetic conclusions, the upper estimates use the first three external gate mass bounds. The inner comparison additionally assumes [Li v1 (52)](https://hexagonmath.org/pdf/2612.01881v1#page=34) over the original family of moduli as explained in the [inner proof](innerpair37.md). The signed lower estimates in both rows further assume the analytical comparisons for the modified weight described below. The finite comparison over all multipliers requires no assertion about simultaneous primality.

## 1. Surplus and compatibility of the tests

Use the notation $S,I,Q$ of [the band model](bands37.md) for a profile $H=Fw$ before applying the upper gates, with $V=Gw$ afterwards. Throughout, $S$ uses the adaptive prices and uniform offsets. The coefficient table $w$ depends on two endpoint indices. For the trials it is symmetric and takes values in $[0,1]$. With $D=37h^{37}$, the physical mass of $V$ divided by $D$ lies between $I-A$ and $I$, where $A=0.000044792529$.

Take the three original gate rows and the new fourth row, all in real units. The fixed deduction and computed surplus are
$$
C=(227418627+42871+328560)\cdot10^{-12},\qquad
\Delta=S-I-C-J_{\rm extra}-K_{\rm extra}.
$$
The two extra costs are exactly the nonnegative terms of [the band proof, §3](bands37.md), with the updated $A,J,M$ and the stored anchors. To see why the change of prices is legal, the endpoint multiplier leaves all root and label support restrictions in place. The active prefix, terminal projection and ordinary pairings in [the adaptive argument](adaptive37.md) depend on the layer indices or on boundedness of the amplitudes, and the identities on rough labels are pointwise. The inner prices remain at most one and nonincreasing, and the negative prices are unchanged. This preserves the bounds on the lower-gate loss, the residual norm, and the fourth gate's restoring insertion factor. The ordinary erased profile in the anchored term is still that of $F$ multiplied by an anchor, so its square is bounded by the original square. The remaining error terms use $|H|\le |F|$ and the integrated anchored residual. We **assume** the single-site distribution and mixed nonterminal comparisons of [the band proof](bands37.md) for the modified arithmetic square. The [support reduction](support37.md) derives these comparisons from the more detailed original modulus estimates and physical inputs under its hypotheses. The fixed-witness scalar inequality alone does not establish them.

## 2. Pair calculation for the two trials

Let $g=E_{ab}H$ and write $d\mu=d\lambda_c^{35}/D$. To compute $g$, for each band $b$ integrate the first endpoint with its cell masses multiplied by $w_{B(i),b}$ at index $i$. Integrate the second using the original masses restricted to band $b$ and sum the resulting 19 profiles. This is an exact decomposition before gates. The [integer routine](ratio37.py) uses the same two coefficient transforms as the original erasures, with the factors $h^2$ applied later in the norm. The ordinary unpriced norm is independently checked against its matrix enclosure for the first trial.

The charge $P$ uses the [ordinary](hybrid37.md) or [inner](innerpair37.md) formula with its own $g$, followed by the [first-failure correction](tiltedpair37.md). The correction applies because on deleted configurations $|Fw|\le|F|$, and the new $g$ is used for every weighted integral. Both upper estimates remain valid for a changed multiplier of magnitude at most one. The bracket for the affordable fraction is on $\Delta/P$. The sufficient test for a gap of at most 166 is $\liminf P_x(V)<\Delta/I$. Independently, $\limsup P_x(V)\le P/(I-A)$. The checker uses an upper enclosure for $I$ in the sufficient test and a lower one in the last inequality.

| Trial | Lower surplus | Pair charge below | Mass after gates between |
|---|---:|---:|---:|
| Ordinary | 0.0013184517 | 0.007604977 | 0.8532891 and 0.8533341 |
| Inner | 0.0013302808 | 0.006486382 | 0.8544817 and 0.8545266 |

Before the cross-term improvement the last-column ratios in the opening table were bounded above by 5.8852 and 4.9792 respectively, on these same trials. All coefficients in the [stored vectors](ratio37.json) use denominator $10^9$. Coordinate maximization of quadratic surrogates suggested the entries. The verification relies solely on substitution.

## 3. An affine lower bound for all mixtures

For retained length $T$, put
$$
a(T)=\min(c_*,(\alpha-T)_+),\qquad b(T)=(1/2-T)^2/2,\qquad
k_q(T)=\frac1{(1-q)a(T)+qb(T)} .
$$
The pairs $(\alpha,c_*)$ are $(.25,.25)$ and $(.26247,.1499)$. In both calculations the price $P$ used by this method is at least $L_q=\int k_q g^2\,d\mu$. The base price has only been increased by upward integration bounds and nonnegative losses. The first-failure replacement changes the cross-term allowance to another nonnegative bound. This inequality is about the computed charge. It does not lower-bound an actual prime probability.

Condition on the 35 retained cell indices with sum $y$. Write $T'=h(y+U)$ where $U$ is the sum of 35 independent uniform variables on $[0,1]$. By [the one-cell drift estimate](radius37.md), we can couple $T\le T'$ with $\mathbb E(T'-T)\le .0004h$. At most one residual has a nonconstant density. Since the Lipschitz constants for the two volumes are at most one and one half, use
$$
a_y=\min(c_*,h[\mathbb E(\alpha/h-y-U)_+ +.0004]),\qquad
b_y=\tfrac12h^2[(2500-y-17.5)^2+35/12]+.0002h .
$$
These upper-bound their corresponding conditional mean volumes. The truncated expectation at $t=\alpha/h-y$ equals
$\sum_{j=0}^{35}(-1)^j\binom{35}j(t-j)_+^{36}/36!$ by repeated integration. Since $g$ is constant on each retained cell, Jensen gives a lower estimated slice price $1/[(1-q)a_y+qb_y]$. With $q_0=.4765$ or $.20$, put $v_y=(1-q_0)a_y+q_0 b_y$. The tangent lower bound is
$$
\ell_y(q)=1/v_y+(q-q_0)(a_y-b_y)/v_y^2 .
$$
It is valid on $0<q\le1$. Evaluate and round **down** at 0 and 1, forming slice matrices $L_0^*,L_1^*$. Even negative tangents are permitted. Affinity gives
$$
L_q\ \ge\ (1-q)w^\top L_0^*w+q w^\top L_1^*w .
$$
The endpoint $q=0$ is used solely to interpolate the affine function.

## 4. A box certificate

The exchange-antisymmetric component has zero double erasure and strictly negative $S-I$ on nonzero vectors by the [definiteness test](spectrum37.py). Symmetrizing preserves the box, so discarding the two nonnegative extra costs leaves a problem in 190 variables. For the two cases take $\beta$ as returned by the checker, strictly below $.17508$ and $.20794$. For each of the two tangent matrices, let $A_*=S-I-\beta L_j^*$ in matrix notation. The test proves $w^\top A_*w<C$ uniformly on $[-1,1]^{190}$.

In detail, for stored vector $x$ and interval midpoint $\widehat A_*$ put $u=\widehat A_* x$ and $\kappa=x^\top \widehat A_*x-8\cdot10^{-8}$. Verify
$$
\kappa>0,\qquad \frac{uu^\top}{\kappa}-A_*\succ0,\qquad
\|u\|_1^2/\kappa<C.
$$
The first two use the integer rank-one and Schur tests of [the radius calculation](radius37.md), including interval row errors. The last strict gap exceeds $5\cdot10^{-7}$ in all four tests. Hence $S-I-C<\beta L_q\le\beta P$ for all mixtures. A win with positive surplus cannot have a vanishing charge.

For comparison, the older charge with unmodified cross-term allowance is at least $L_q+2e\sqrt{\int k_q^2g^2\,d\mu}$, with the rounded norm bound $e$ used in that calculation. Since $Q=\int g^2\,d\mu\le Q_{\max}$, the sum of absolute matrix-entry enclosures, Cauchy–Schwarz gives a lower bound $(1+2e/\sqrt{Q_{\max}})L_q$. The checker chooses $\beta=\sigma(1+2e/P_{\max})$, where $P_{\max}$ is rounded up from $\sqrt{Q_{\max}}$ and $\sigma$ is $.1726$ or $.205$. The tighter caps $\sigma$ apply only to that older charge.

## Reproduction

Use the [pinned input](profile37.md#reproduction) and standard [interval contraction](bands37.cpp) with the compiler settings below.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 ratio37.py /tmp/prime37-input.json /tmp/bands37
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_ratio37
~~~
