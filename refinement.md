# A second Buchstab step for the same two samples

Hans Han · 14 December 2026 · Research draft

Use the notation of [the first reduction](argument.md). This note improves **both ends for the same original statistic**, and improves the sufficient threshold for the second one. It uses [the marked distribution lemma](marked.md), derived there from [Pascadi, Proposition 4.4](https://arxiv.org/pdf/2505.00653#page=20). The distinction between a proved implication and its unproved hypothesis is essential. No prime-pair asymptotic is assumed.

## 1. Bounds

The arithmetic in [refine.py](refine.py) gives these outward inequalities.

| Sample | Strict sufficient bound on the lower limit | Bound on the upper limit | Lower bound for $\limsup\pi_2^*/X$ if the lower limit is at most 1.36 |
|---|---:|---:|---:|
| $K$ | 1.36268063 | 1.536140 | 0.00626554 |
| $K_{23}$ | 1.36215596 | — | 0.00433766 |

The older formulas are retained for comparison. [The probability note](probability.md) uses only the unmarked portion of the refinement for its fixed thresholds. Its moving thresholds require neither this note nor the marked distribution lemma.

## 2. The identity behind the gain

Put $D=4/7$ and, for $0\le t\le0.26$, define

$$
h(t)=\begin{cases} D & t\le1/7,\\
(1+t)/2 & 1/7<t\le1/4,\\
1-3t/2 & 1/4<t\le0.26 .
\end{cases}
$$

For $T=f_0,F_0$ put $L_T(r,y)=T(r/y)/r$. Denote the other function by $\bar T$. For $0<d<y$ and $r>2y$, the differential equations in the first note give the exact identity

$$
L_T(r,y)=L_T(r,d)-\int_d^y L_{\bar T}(r-u,u)\frac{du}{u}. \tag{1}
$$

In particular subtraction **interchanges** the two sieve functions. At a fixed level, Buchstab decomposition with the opposite sieve at the next step reproduces the original bound exactly. We gain only where the two tagged factors let us increase the level.

Let $R(y)$ count $n=p+2\le x$ with $p$ odd prime and $P^-(n)\ge x^y$. For primes $q,r$ define $S_q(y)$ and $S_{qr}(y)$ by requiring the displayed divisor of $n$ and roughness $x^y$ of the cofactor. Write $t=\log_x q$ and $u=\log_x r$. All sums below are over primes in the indicated exponent ranges. The following are exact least-prime-factor partitions, with $c=0.060$ and $d=0.040$.

$$
\begin{aligned}
R(a)&=R(c)-\sum_{c\le t<a}S_q(t),\\
S_q(y)&=S_q(d)-\sum_{d\le u<y} S_{qr}(u),\qquad d\le y\le t.
\end{aligned} \tag{2}
$$

The first identity is used only for $a=0.118,0.120,0.125$. All are below $1/7$, so the first tag has baseline level $D$. The second identity is applied with $y=t$ inside the first, and with $y=a$ for $a\le t<0.180$ in the marked count $A$. For $t\ge0.180$ keep the previous estimate. The count $\frac12\sum_{a\le t<b}S_q(a)$ equals $A$ up to $O(x^{1-a})$ from repeated primes. No repeated-tag correction is needed in (2) because $u<t$.

## 3. Available levels for the pair

In units of $X$, the baseline single-tag integrand for $S_q(y)$ is $2L_T(h(t)-t,y)\,dt/t$, understood after averaging on small exponent intervals. For $S_{qr}(u)$ the corresponding two-tag integrand is

$$
2L_T(h(t)-t-u,u)\,\frac{dt\,du}{tu}.
$$

In addition, if $v=t+u\le0.26$, we may replace $h(t)$ by $h(v)$. The argument uses fixed fine rectangles, leaving a fixed positive exponent loss, then passing to the limit as in [Section 3 of the first note](argument.md#3-shifted-sieve-bounds). Here are the details of the two choices.

- **Baseline.** For a rectangle with right endpoints $t_1,u_1$ use sieve level $Q=x^{h(t_1)-t_1-u_1-\epsilon}$. For $t_1\le1/7$ both prime indicators can be folded into the well-factorable weights by [Wu, Lemmas 2.1 and 2.7](https://arxiv.org/pdf/0705.1652). For $t_1>1/7$, fold just the $r$ interval into the weight, leaving $q$ as the marked factor of [the distribution lemma](marked.md). Indeed $u_1<h(t_1)-t_1-u_1-\epsilon$, since $t\le0.180$ and $u\le0.125$. The resulting level is $x^{h(t_1)-t_1-\epsilon}$.
- **Preserving order one in the latter case.** Freeze the inner sieve cutoff below or at the lower endpoint of the $r$ interval. Restrict the sieve weight and both factors in each split to primes below that cutoff by a completely multiplicative twist. In a split $AB=Qx^{u_1}$, $A\ge B$, we have $A\ge x^{u_1}$. Split the original weight at $(A/x^{u_1},B)$ and convolve the first part with the $r$ indicator. Its coefficients are 1-bounded since the tagged prime is uniquely recoverable as the only prime at or above the cutoff, counted with multiplicity. This proves order one for every split. If the sieve error requires a separate squarefree restriction on its modulus, first use the small-square twists from [the pair note](pairs.md) on that modulus alone. Each twist still permits this argument. For the discarded large squares the same elementary tail estimate there applies.
- **Product tag.** Instead give the sieve the residual exponent $h(t_1+u_1)-t_1-u_1-\epsilon$. The product $qr$ has a unique ordered representation with $r<q$ in each box. Its indicator is 1-bounded and supported up to $x^{t_1+u_1}$. Apply the marked lemma to this single indicator when $1/7\le t_1+u_1\le0.26$. Below $1/7$ there is no gain. No general distribution statement at $5/8$ for arbitrary moduli is used.

**Moving cutoffs.** Upper bounds freeze at the left endpoint. For a lower bound use the right endpoint and sieve the cofactor, omitting the primes in the $r$ interval from the sieve support. This again uses a sieve weight supported on smaller primes. To account for any omitted prime $s$ in that interval, upper-sieve $n=p+2$ with $qrs\mid n$ and the remaining cofactor rough at a small fixed exponent, say $0.01$. The total tag exponent is at most $0.180+2(0.125)+o(1)<0.44$. Take residual level $x^{0.03}$ and use ordinary Bombieri–Vinogradov on the full modulus below $x^{0.47}$. Each odd modulus has boundedly many representations since all three tags exceed $x^{0.039}$ and the sieve primes are smaller. Terms with repeated primes are negligible by the square-divisor estimate. The reciprocal mass is $O(\text{mesh})$ after summing, giving a negligible loss. For a moving single-tag cutoff use the same argument with two tags. This argument also handles partial rectangles by enclosing the boundary strips. All width limits are taken after the limit in $x$.

In these arguments the cofactor thresholds are always permitted. In the baseline inner term $h(t)-t-u\ge0.41-0.125>2(0.125)$, and in the product term $h(v)-v\ge0.35$. The local density for distinct tags is $1/((q-1)(r-1))$ before the additional sieve. Fixed endpoint margin losses tend to zero. Thus partial summation gives the stated integrands. Both choices can be made independently on each rectangle for either bound.

## 4. Integration and signs

Set $m_T(s)=T(s)/s$ and $s_0=(h(t)-t-u)/u$, $s_1=(h(t+u)-t-u)/u$. Use

$$
J_f=[m_{f_0}(s_1)-m_{f_0}(s_0)]_+,\qquad
J_F=[m_{F_0}(s_0)-m_{F_0}(s_1)]_+ .
$$

Set both to zero outside $t+u\le0.26$. For the first two rows in Section 1 define

$$
\begin{aligned}
(d_R,e_R)&=2\int_{0.060}^a\int_{0.040}^t
 (J_f,J_F)\frac{du\,dt}{t u^2},\\
(g_A,h_A)&=\int_a^{0.180}\int_{0.040}^a
 (J_f,J_F)\frac{du\,dt}{t u^2}.
\end{aligned}
$$

Use only the first integral at $a=0.125$. At $a=0.070$ we simply keep the old bounds since $2a<1/7$.

Substitute (2) in the unmarked and marked counts. In $R$ the inner pair has positive sign after two subtractions. In $A$ it has negative sign after one subtraction, and the factor $1/2$ cancels the 2. Identity (1) cancels every baseline integral against the previous sieve functions. Therefore, up to $o(1)$,

$$
S+d_R\le R/X\le H-e_R,\qquad
\widehat V+h_A\le A/X\le\widehat U-g_A .
$$

All gains are nonnegative. Inserting these inequalities in [the original deductions](argument.md#5-deductions) gives the thresholds of Section 1. For the upper bound on $K$, retain the old correction on the nonnegative excess term $g=w-W$. That correction concerns a separate sum and can be combined by addition of bounds without assuming independence.

## 5. Arithmetic certificate

The table in [refine.py](refine.py) encloses the two delayed functions by one-sided sums on a mesh of $1/12000$ at scale $10^{18}$. In the recurrence both delayed numerators are nondecreasing. Choose opposite endpoints for the denominator and round each increment outward. For a rectangle indexed by $i,j$ on an exponent mesh $1/n$, $n=8000$, $h(t)-t$ and $h(v)-v$ are nonincreasing. Thus $s_0$ has its maximum at the lower left and $s_1$ its minimum at the upper right. Round the former up and the latter down to the function mesh. By [monotonicity of the normalized functions](parity.md#6-comparison-with-the-sieve-inputs), this bounds both savings from below. Discard cells crossing the diagonal or the upper limit on $v$, and use zero whenever comparison is inconclusive. The area times the lower bound for $1/(tu^2)$ is $n/((i+1)(j+1)^2)$. The four printed gains are lower bounds. The other constants use the independent polynomial enclosures of [twin_cert.py](twin_cert.py).

Run `python3 refine.py` to reproduce [refined.txt](refined.txt). These calculations certify numerical inequalities, not the analytic reductions or the missing assertions on lower limits.
