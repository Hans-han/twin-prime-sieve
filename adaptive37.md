# Adapting the projection to active rows and to the terminal layer

**Hans Han · Conditional research draft · 15 December 2026**

We use the [projected Selberg tests](projected37.md), the original 37-shift arithmetic square and the [revised gate bounds](gatemass37.md). The ordinary and mixed analytic inputs and the rough-label integral bounds in [Li v1, §§10–12](https://hexagonmath.org/pdf/2612.01881v1#page=35) are hypotheses throughout. With the same gate charges as in that comparison, we get the following lower bounds.

| Calculation | Previous | Active rough rows only | Including terminal projection |
|---|---:|---:|---:|
| 40 subcells | 0.001467232007 | 0.001471163748 | **0.001480880675** |
| Continuous offsets | 0.001801713265 | 0.001805617253 | **0.001815272720** |

The last continuous value exceeds the [combined supplemental bound](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_book.json) by 96.03%. This figure measures the signed comparison surplus. It gives no direct bound on prime-pair probabilities. The actual trial and its sampling law are unchanged.

## 1. Which rough rows can occur together?

Let $J=26248$, $D_0=2^{28}$ and $0\le p<2892$ index the outer layer $j_p=J+1+p$. Use the [same negative prices](tail37.md) $-C_*D_0/w_{\lfloor p/2\rfloor}$. For each prefix ending at $u$ we will form a separate auxiliary square whose outer terms use just $0\le p\le u$. On inner layer $0\le i\le J$, set

$$
k(i,u)=\#\{\ell<18:10^{-5}(i+j_u)>H_\ell\},
\qquad K(u)=\min(17,k(J,u)).
$$

Thus if $k(i,u)<18$, then every outer layer in the prefix satisfies the legal single-pair range $10^{-5}(i+j_p)\le H_{k(i,u)}$. Also $1\le K(u)\le17$. The largest nonterminal row in use is bounded by $K(u)$, even on prefixes reaching the ordinary terminal test.

For $1\le k\le17$ put $b_k=1-2a_k-10^{-5}$, with $a_k$ as in [Li, Table 2](https://hexagonmath.org/pdf/2612.01881v1#page=5). This ranges from $.19129$ down to $.10283$. Every nonterminal label used in this prefix requires that its integer have no prime divisor $\le x^{b_{K(u)}}$. Indeed the nonprime support condition in Li §4.3 requires all exponents to be at least $1-2a_{k(i,u)}$. The prime-only row trivially has the required support.

Consequently in this square we can use the [two-arm projection of §2](projected37.md) with $b=b_{K(u)}$ on each active outer layer and radius $R_p=.499999-10^{-5}j_p$. Let $V_{p,u}$ denote that projected vector. Then $P\cdot V_{p,u}=\Pi$ and all nonterminal mixed inner–outer tests are unchanged pointwise. The price for an outer layer can depend on the active prefix.

## 2. A diagonal bound covering both uses

For a long arm of original radius $s$ and extended radius $R$ take $b<s<R<2.5b$ and $0<d=R-s<b$. With $D$ and $g_0$ from [the earlier projection, §4](projected37.md), put $z_*=\max(b,R-b)$. The same proof gives an upper bound on the projected diagonal of

$$
\begin{aligned}
 A(s,R,b)&=\frac1s-\frac{g_0+g_1+g_2}{s^2},\\
 g_0&=\frac{D(s)(D(R)-D(s))}{D(R)},\\
 g_1&=\frac{(b-d)d(1-\log(z_*/b))}{b-d+d(1-\log(z_*/b))}\log(z_*/b),\\
 g_2&=\frac dR\left(s\log\frac{s}{z_*}-d\log\frac{R-z_*}{d}\right).
\end{aligned}
$$

Indeed $D(v)=v$ up to $b$ and $D(v)=2v-b-v\log(v/b)$ above it. Its derivative is positive over this range. The interval of large-prime exponents giving $g_1$ is now $(b,z_*)$, possibly empty. The interval for $g_2$ is $[z_*,s]$ where both small-part cutoffs are at most $b$. Its integral is $d\int_{z_*}^s (s-z)/(z(R-z))\,dz$. These two lower bounds on savings also apply when $R\le2b$, which permits the larger values of $b$ used here.

For the outer vector, let $c_{p,u}$ be the rational upper enclosure of

$$
.996 A(.208,R_p,b)+.004/D(R_p),\qquad b=b_{K(u)}.
$$

The second term uses the short arm $.089<b$. All stated ranges hold, and the bounds are positive. The [program](adaptive37.py) uses the atanh series through power 39 with an explicit positive geometric tail after reducing ratios to $[1,2]$. The resulting rational upper costs are rounded up to a multiple of $10^{-14}$.

## 3. Weighted coefficients on the active prefixes

Give the square ending at $u$ a nonnegative weight $\tau_u$. On every outer layer set

$$
L_p=\sum_{u\ge p}\frac{\tau_u}{c_{p,u}},\qquad
\alpha_{p,u}=\frac{\mathbf1_{u\ge p}}{c_{p,u}L_p}
$$

with $\alpha=0$ on inactive terms. Then

$$
\sum_u\tau_u\alpha_{p,u}=1,\qquad
\sum_{u\ge p}\tau_u\alpha_{p,u}^2 c_{p,u}=1/L_p.
$$

The first sum preserves the unsupported prime cross term. The second is the least possible weighted diagonal at the given weights by Cauchy–Schwarz. Choose the $\tau_p$ in descending order of $p$ as the smallest nonnegative multiples of $2^{-60}$ satisfying

$$
L_p\ge w_{\lfloor p/2\rfloor}/(C_*D_0).
$$

Every such choice exists since $c_{p,p}>0$ and later steps do not affect previously processed layers. Thus the old absolute outer prices are still valid. The weights need not sum to one. All sums and coefficients are finite and fixed independently of the prime scale.

## 4. Extending the terminal on each inner layer

The original ordinary terminal is $v S_{.237}$. It can occur only on $24561\le i\le J$, since $10^{-5}(i+29140)>.537$ is required. For every such $i$ apply the same large-prime-part projection to this scalar arm, with $s=.237$, $b=b_{17}$, $R=.499999-10^{-5}i$. Call the resulting vector $T_i$. Here $.237<R\le.254389<2.5b$ and $0<R-s<b$.

On primes and on the support of every nonterminal label, $T_i$ agrees exactly with the original terminal. Thus the terminal mixed tests against $P$ and all nonterminal inner vectors are unchanged. All remaining tests involving a projected terminal arm and another ordinary arm use the [ordinary diagonal argument, §3](projected37.md). Each leg still uses total support $\le.499999$, with bounded arm coefficients before normalization. Distinct retained layers give zero in the diagonal limit. This covers terminal–terminal and terminal–outer products even when the two projections use different cutoffs.

Write $c_i^T$ for the rational upper enclosure of $A(.237,R,b_{17})$ and put $\rho_i=1/c_i^T$. If $J_i$ is the ordinary retained mass in the prime normalization of Li §12, the residual $P-\rho_i T_i$ on this layer costs at most

$$
J_i(1-2\rho_i+\rho_i^2 c_i^T)=J_i(1-\rho_i)
$$

in the upper limit. The prime coefficient remains one in the first term of the residual and the other mixed terms vanish. The code checks $.237<\rho_i<1-B_{17}$. Hence the terminal expense $B_{18}(i)=1-\rho_i$ is still above $B_{17}$ but smaller than $.763$. To recover the middle column of the table, use the original terminal and $\rho_i=.237$ instead.

## 5. Collecting the signed bound

In each square use the residuals of [the earlier argument](tail37.md) on nonterminal inner rows, $P-\rho_i T_i$ on terminal rows, and $\alpha_{p,u}V_{p,u}$ on active outer layers. Put $q_p=\sum_{u\ge p}\tau_u$ and continue it by zero. With $B_0=0$, summing inner expenses gives

$$
\Psi_i=\sum_u\tau_u B_{k(i,u)}(i)
=\sum_{\ell<18}(B_{\ell+1}(i)-B_\ell)\,q_{10^5H_\ell-J-i}.
$$

Here $B_k(i)=B_k$ for all nonterminal rows. The terminal term is zero if that row cannot occur. All indices are nonnegative since $10^5 H_0=2J$. The signed lower estimate on this inner layer is $2r_i-(1+\Psi_i)r_i^2\ge r_i$ whenever $0<r_i\le1/(1+\Psi_i)$. We round the terminal improvement down in the expense calculation and then round the reciprocal down on the profile's $10^{-48}$ grid. The integer test verifies price monotonicity, so the residual offset argument still applies.

All negative prices are unchanged. Since positive prices remain at most one, the [lower gate](lower37.md) and [four upper gate](gatemass37.md) charges remain valid. This also preserves the earlier laws used in the [pair-probability estimate](hybrid37.md).

The signed profile bounds before these charges lie between the following integers and their successors in units of $10^{-18}$.

| Offset convention | Lower integer |
|---|---:|
| 40 subcells | 1,001,708,670,775,604,529 |
| Continuous offsets | 1,002,043,062,820,179,754 |

In ticks of $10^{-12}$, the continuous calculation yields

$$
1002043062820-1000000000042-227418627-42871-328560=1815272720.
$$

Under the stated hypotheses it would therefore suffice to have $\liminf P_x<1815272720/1000000000042$ in the original probability law. This remains unproved.

## Replay

Use the [hash-pinned Li witness](profile37.md#reproduction). The [tests](test_adaptive37.py) verify rough cutoffs, prefix legality, the allocation identities on selected layers, and both complete contractions.

~~~sh
python3 adaptive37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_adaptive37
~~~
