# A lower bound on the cost of a two-coordinate sieve certificate

**Hans Han · 15 December 2026 · Research draft**

## What is being tested

For a tuple of 37 shifts of diameter 168, it would suffice to subtract the weighted count of the one pair farther apart than 166 and retain a positive surplus. This is an application of the long-pair criterion in [Allahyar and Yianni, v2, Proposition 2.2](https://hexagonmath.org/pdf/2612.00427v2#page=7). Their [Definition 3.13 and Proposition 4.3](https://hexagonmath.org/pdf/2612.00427v2#page=15) give an explicit upper-sieve cost for a 39-shift trial. We ask whether the **same form of cost**, transferred to two symmetric 37-shift profiles, could fit inside their reported margins.

The answer is negative given the numerical inputs specified below. The lower bounds here concern the **value of a proposed upper bound**. They place no lower bound on the actual probability of two prime hits. We neither need nor assume a transfer of the 39-shift arithmetic theorem to a larger support radius. The general inequalities below are proved directly. The numerical comparisons take the inputs of the two 168 preprints as hypotheses, without claiming their independent verification or priority for the inequalities.

## 1. Physical units and an abstract estimate

Let $k\ge 3$. Use a single-coordinate measure $\nu$ in physical units (logarithms to base $x$), with a size function $t\ge0$. On a common coordinate set supporting all sections of a real $F\in L^2(\nu^k)$ assume that the measure has mass at most $m$ and its size density is at most one. Restrict to this set. Denote integration in the coordinates of $S$ by $E_S$ and set

$$
I=\|F\|_2^2>0,\qquad J_r=\sum_{|S|=r}\|E_S F\|_2^2.
$$

Each squared norm uses the product measure on the coordinates left over. If the original coordinates use base $R=x^s$ with measure $\nu_R$, use $\nu=s\nu_R$ and $t=s|X|$ under the change of variables. Then $I=s^k I_R$ and $J_r=s^{k+r}J_{r,R}$. In particular $J_1/I=sJ_{1,R}/I_R$.

Write $T_{ij}=\sum_{\ell\ne i,j}t_\ell$ and assume $T_{ij}<1/2$ wherever $E_{ij}F$ is nonzero. Consider the relaxed cost

$$
C_{ij}=\int \frac{2|E_{ij}F|^2}{(1/2-T_{ij})^2}\,d\nu^{k-2}.
$$

The integrand is defined to be zero at a vanishing numerator. In $R$ units, $C_{ij}/I$ uses the factor $2s^2/(1/2-T_{ij})^2$ and denominator $I_R$. Replacing $1/2$ by $0.4999$ and $T_{ij}$ by an upper grid edge below $0.4999$ can only increase the cost. This is the direction of relaxation in the comparison with [Allahyar and Yianni, §3.6 and §S13.1](https://hexagonmath.org/pdf/2612.00427v2#page=72).

**Proposition.** Suppose $J_1\ge gD$, $I\le dD$ in a common reference unit $D>0$. Set $u=g/(md)$, $n=\lfloor u\rfloor$ and assume $3\le n<k$. For $r=2,3$ put

$$
b_r=\binom nr+(u-n)\binom n{r-1},\qquad
B=nm g-\binom{n+1}2 m^2d,\qquad R_3=b_3/b_2 .
$$

For any $\varepsilon>0$ and $L\ge\log(1+m/\varepsilon)$, set

$$
z=\max\!\left(0,\frac{3mR_3}{L}-(k-2)\varepsilon\right).
$$

Then $z<1/2$ and

$$
\frac{1}{\binom k2}\sum_{i<j}\frac{C_{ij}}D
\ \ge\ \frac{2B}{\binom k2(1/2-z)^2}.
$$

For permutation-invariant $F$, the bound holds for **each** pair. Without symmetry it is an average, allowing one distinguished pair to have a smaller cost.

### Proof by commuting projections

If necessary add a dummy point to bring the single-coordinate mass up to $m$, extending $F$ by zero whenever any coordinate is dummy. All $J_r$ and $I$ are unchanged. The operator $P_i$ which averages in coordinate $i$ with measure $\nu/m$ and regards the answer as constant in that coordinate is an orthogonal projection. The $P_i$ commute. Split $F$ into orthogonal components using the products of $P_i$ and $1-P_i$. Give each component probability equal to its squared norm divided by $I$. Let $X$ count the number of $P_i$ factors in the component. Since each product of $r$ projections has squared norm on $F$ equal to $m^{-r}\|E_S F\|^2$, we have

$$
J_r=I m^r\,\mathbb E\binom Xr,\qquad \mathbb E X\ge u.
$$

For any nonnegative integer $a$,

$$
\binom a2-na+\binom{n+1}2=\frac{(a-n)(a-n-1)}2\ge0.
$$

Taking expectations gives $J_2\ge nm J_1-\binom{n+1}2 m^2 I\ge BD$. In particular $B=m^2d b_2>0$. To obtain a ratio bound on $J_3$, put $v=\binom n2-nR_3$. Since $R_3$ is between $(n-2)/3$ and $(n-1)/3$, $v>0$. The identity

$$
\binom a3-R_3\binom a2-v(a-u)
=\frac{(a-n)(a-n-1)(a+2n-2-3R_3)}6\ge0
$$

follows by matching the leading and quadratic coefficients and the values at $n,n+1$. Taking expectations yields $J_3\ge m R_3 J_2$.

### Using the retained size

Work now on the original coordinate set, excluding the dummy. The size density bound and total mass bound imply

$$
\int\frac{d\nu}{\varepsilon+t}\le\int_0^m\frac{dt}{\varepsilon+t}\le L.
$$

Indeed shifting the mass above $m$ into the unused density below $m$ only raises this decreasing integral. For each $\ell\ne i,j$, Cauchy–Schwarz applied in slot $\ell$ gives

$$
\|E_{ij\ell}F\|^2
\le L\int(\varepsilon+t_\ell)|E_{ij}F|^2\,d\nu^{k-2}.
$$

Summing first over retained slots, then over pairs, counts each triple three times. Thus the average retained size under the mixture of pair measures with densities $|E_{ij}F|^2/J_2$ is at least

$$
\frac{3J_3}{LJ_2}-(k-2)\varepsilon\ge\frac{3mR_3}L-(k-2)\varepsilon .
$$

That average belongs to $[0,1/2)$, so it is at least $z$. Jensen's inequality for the increasing convex function $2/(1/2-t)^2$ proves the proposition.

## 2. Conditional numerical comparisons

If an active coordinate has physical size at most $s_0$ and its fragments are bounded by $c$ with $c<s_0<2c$, the Dickman density through $s_0$ is at most $1$ for $t\le c$ and $1-\log(t/c)$ for $c<t\le s_0$. An upper bound for the active mass is therefore

$$
2s_0-c-s_0\log(s_0/c).
$$

This follows from [Song and Yue, Lemma 2.2](https://hexagonmath.org/pdf/2612.01611v1#page=3) or [Li, §3.1](https://hexagonmath.org/pdf/2612.01881v1#page=6). Only the graded or gated profile used in the ordinary denominator is erased.

**Song and Yue.** [Definitions 3.392–3.394](https://hexagonmath.org/pdf/2612.01611v1#page=115) specify symmetric profiles at $s_0=s=0.296$ and maximum rescaled fragment $0.1705$. Rescaling rounds total size upward, so the same cap $c=0.1705$ bounds original fragments. We can take $m=0.25822$. With $D=I$, $d=1$, their full geometric score $G$ is $J_1/I$. Take the lower limits for $G$ from [Lemma 3.573](https://hexagonmath.org/pdf/2612.01611v1#page=215) for A and [Lemma 3.645](https://hexagonmath.org/pdf/2612.01611v1#page=258) for B′,

$$
g_A=1.02563314160039855,\qquad g_{B'}=1.02629533892624188 .
$$

The corresponding reported prime-score surpluses are from [the calculation following Lemma 3.703 and Lemma 4.1](https://hexagonmath.org/pdf/2612.01611v1#page=298). The first uses the conservative separately rounded sum.

**Li.** Work in the physical coordinates of [§§3.1–3.3](https://hexagonmath.org/pdf/2612.01881v1#page=6). The sum over marked sites in (6) and the four upper gates in (7) are symmetric. Use the gated mother $F^\flat$, with $s_0=(1421+1)0.0002=0.2844$ for a **single** slot and $c=0.1499$. Its total support radius across all slots is $0.2916$. We may take $m=0.23677$. Keep Li's physical $D$ and put $d=1.000000000042$. Neither a second factor $\rho_*$ nor division by the trial's ordinary mass is needed in $J_r/D$. In fact, in $R$ units both the physical cost and the denominator pick up the same factor $\rho_*^{-37}$ before conversion to the common comparison scale in (5).

By [§12.3, equations (60)–(61), and §13](https://hexagonmath.org/pdf/2612.01881v1#page=40), the signed score after gating is bounded below by the ungated finite base minus the upper-cut and lower-failure costs. The layer prices are at most one and lower gates only restrict the squared erasures. Thus that score is at most $J_1/D$ for $F^\flat$, giving the admissible input

$$
g=1.001043559689-0.000390029886-15667425\cdot10^{-18}.
$$

The extra Cauchy restoration loss is already allowed for in the reported surplus $0.000596362134$ of (61). It need not be subtracted again to bound the unsigned erasure mass.

**Results.** Take $\varepsilon=0.00035$, $L=6.605$ for the first two rows and $6.519$ for the third. Each lower bound in the table rounds down.

| Profile | $n$ | $z$ exceeds | Relaxed cost / $D$ exceeds | Reported surplus | Cost / surplus exceeds |
|---|---:|---:|---:|---:|---:|
| Song–Yue A | 3 | 0.06538 | 0.00627098 | 0.00001798563341895 | 348.66 |
| Song–Yue B′ | 3 | 0.06543 | 0.00628062 | 0.00043690624622275 | 14.37 |
| Li | 4 | 0.07229 | 0.00635450 | 0.000596362134 | 10.65 |

[The exact checker](projection.py) uses rational arithmetic and upper or lower series bounds for logarithms. These ratios compare a cost floor with **reported guaranteed surplus**, which can be smaller than the true surplus. They rule out paying this particular certificate from those figures. A better prime comparison, a different pair majorant, or an asymmetric profile may change the outcome.

## 3. How far must an asymmetric trial move?

Fix one symmetric starting profile $F$ in the table and use the same reference mass $D$. Keep the one-coordinate active set. For a competing $\widetilde F$ that achieves $C_{ij}(\widetilde F)\le \delta D$ on a distinguished pair, the unweighted bound $C_{ij}\ge 8\|E_{ij}\widetilde F\|^2$ gives

$$
\frac{\|\widetilde F-F\|}{\sqrt D}
\ge\frac{\sqrt{B/\binom k2}-\sqrt{\delta/8}}m .
$$

Indeed $\|E_{ij}\|_{\rm op}\le m$ by Cauchy–Schwarz, and symmetry of $F$ gives $\|E_{ij}F\|^2\ge BD/\binom k2$. At the reported $\delta$ this distance exceeds $0.06568$ for Song–Yue B′ and $0.06535$ for Li. This is a necessary displacement in an absolute normalization. A changed denominator or surplus requires recomputing the target. The result supplies no lower bound on the actual distance of consecutive primes.

## 4. A radius test for all trace-preserving auxiliary squares

This extension bounds a whole family of auxiliary squares. Compare the triangular construction in [Kapila, §8.1](https://hexagonmath.org/pdf/2610.00419v2#page=19) and [Allahyar and Yianni, §S13.1](https://hexagonmath.org/pdf/2612.00427v2#page=72). Here the argument is entirely in the function space.

For each retained configuration, suppose an auxiliary real function $K$ has integral $E_{ij}F$ over its two new axes. Assume that the two axes have independent size measures each of density at most one, and that their sizes $u,v$ satisfy $u+v+T_{ij}\le b$ on the support. At fixed retained configuration the available measure is at most $(b-T_{ij})_+^2/2$. Cauchy–Schwarz gives

$$
\|K\|^2\ge C_{ij}(b):=
\int\frac{2|E_{ij}F|^2}{(b-T_{ij})^2}\,d\nu^{k-2}.
$$

The integrand is zero when the trace vanishes. A nonzero trace requires $T_{ij}<b$. Equality on triangular fibres with full Lebesgue size measure is attained by a constant on each fibre. Consequently the lower bound applies to every such trace-preserving extension charged its full squared norm, even with a more flexible choice of angular dependence. The same proof works for vector-valued extensions whose integrated vector has length at least $|E_{ij}F|$.

For symmetric $F$ the proof of Section 1 with $b$ replacing $1/2$ gives $C_{ij}(b)/D\ge 2B/(\binom k2(b-z)^2)$. To bring such a charge below $\delta D$ requires

$$
b>z+\sqrt{\frac{2B}{\binom k2\delta}} .
$$

With the reported surplus as $\delta$, even $b=1$ would be insufficient. The right hand side exceeds **1.713** for Song–Yue B′ and **1.468** for Li. This hypothetical relaxation of the support is a geometric comparison only. It makes no claim that the usual arithmetic estimate of an auxiliary square holds at those radii.

## 5. A stronger displacement bound on fixed total support

Suppose both $F$ and $\widetilde F$ are supported at total physical size at most $S<1/2$. For $H$ on that support the available measure for the two erased sites is at most $(S-T_{ij})_+^2/2$. This time Cauchy–Schwarz bounds the operator from above,

$$
C_{ij}(H)\le
\sup_{0\le T\le S}\left(\frac{S-T}{1/2-T}\right)^2\|H\|^2
=4S^2\|H\|^2.
$$

Here $C_{ij}(H)$ denotes the relaxed quadratic cost at $b=1/2$. Its square root is a seminorm. For any competitor with cost at most $\delta D$, the reverse triangle inequality gives

$$
\frac{\|\widetilde F-F\|}{\sqrt D}
\ge \frac{\sqrt{C_{ij}(F)/D}-\sqrt\delta}{2S}.
$$

Using the table with $S=0.296$ for Song–Yue B′ and $S=0.2916$ for Li, the respective lower bounds exceed **0.09856** and **0.09481**. The one-coordinate measure and reference unit are kept fixed. No symmetry assumption is needed for the competitor.
