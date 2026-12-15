# A sharper bound for the lower gates on the fixed 37-shift profile

**Hans Han · Computational research draft · 15 December 2026**

We use the definitions and analytic hypotheses from [the gate calculation](li_margin.md) and [Li v1, §§3.3, 12.3 and 13.3](https://hexagonmath.org/pdf/2612.01881v1). We recalculate the small-fragment failure bound from the original coefficients. The large-fragment cuts, the trial function and the signed prices are unchanged. The small-fragment charge falls from 4,830,954 to **328,560** units of $10^{-12}$. This change accounts for 4,502,394 extra units of surplus.

## 1. Cost and convention

Use $h=1/5000$, $c=0.1499$, $D=37h^{37}$, and the physical measure $\lambda_c$. Let $F$ be the ungated real profile, $G$ its restriction to the four upper gates, and $E_i$ integration in the inserted axis. On the other 36 axes let $A_b$ denote the event that the total length in fragments at most $b$ is less than $1.8b$. We need

$$
f=\frac1D\sum_i\int \mathbf1_{\bigcup_{\ell=0}^{44}A_{b_\ell}}(E_iG)^2\,d\lambda_c^{36},
\qquad b_\ell=0.009(5/6)^{\ell+1}.
$$

Here are outward upper bounds on the individual contributions, before taking their union. Each row is evaluated by [lower37.py](lower37.py) using the [same hash-pinned input](profile37.md) as the large-grid calculation.

| Gate indices | Bound per gate in $10^{-24}$ | Multiplicity |
|---|---:|---:|
| 0 | 5,028,212,276 | 1 |
| 1 | 90,232,008 | 1 |
| 2 | 1,532,411 | 1 |
| 3 | 25,485 | 1 |
| 4 through 44 | 2,537,042 | 41 |

The final row uses a weaker common density bound. The union bound gives $f\le 5224020902\cdot10^{-24}$. With $U/\mathcal L\le1.068832$ from [the weighted insertion argument](li_margin.md) and $C_*=996/208+4/89$,

$$
f+2\sqrt{(U/\mathcal L) C_* f}\le328560\cdot10^{-12}.
$$

The cost for these gates is paid once. This replaces the earlier estimate for that term. It supplies no upper bound on the actual weighted probability of two endpoint primes.

## 2. An envelope for the penalized length density

Let $s_b(X)$ be the sum of lengths at most $b$ in one configuration $X$. The failure indicator is bounded by $e^{25.2}\prod_{a\ne i} e^{-14s_b(X_a)/b}$. We need an upper bound on the total-length density under the measure $e^{-14s_b(X)/b}d\lambda_c(X)$.

As in Li §13.3, split the Poisson process at $b$. In physical length units the small part, with the zero-large-fragment factor, has density $\rho(t/b)\le1$. The large part has convolution measure $\delta_0+f_b(s)\,ds$. Its dimensionless density $g(v)=b f_b(bv)$ vanishes through $v=1$ and obeys

$$
 v g(v) = \mathbf1_{\{1<v\le c/b\}}+\int_{1}^{\min(v,c/b)} g(v-u)\,du
 \le 1+\int_1^{v-1}g(u)\,du\quad (v>1),
$$

with an empty integral taken as zero. Marking one large point in the Poisson series gives the identity. For $1<v\le2$ we have $g(v)\le1/v$. Put $q=0.568$. For $2\le v\le3$,

$$
vg(v)\le1+\log(v-1)\le qv.
$$

Indeed the tangent bound for the logarithm at $1/q$ gives the last inequality since $qe^q>1$. For $v\ge3$ induction on unit intervals gives $vg(v)\le1+\log 2+(v-3)q\le vq$.

Extend $g$ by zero on the negative axis. Use a majorant $m(v)=0$ through 1. For $v>1$ use $\max(q,100/\lfloor100v\rfloor)$. At physical length $t=bx$ the penalized density is bounded by

$$
H(x)=e^{-14x}+\int_0^x e^{-14r}m(x-r)\,dr.
$$

This upper bound retains the exact exponential suppression below $b$, and reduces the contribution of longer fragments. To integrate it define $\psi(y)=(1-e^{-14y_+})/14$, where $y_+=\max(y,0)$. If $\Delta_z$ are the signed jumps of $m$ at $z$, then

$$
\int_0^x H(v)\,dv =
\psi(x)+\sum_z\frac{\Delta_z}{14}\big((x-z)_+-\psi(x-z)\big).
$$

For $x\ge10$ use $H(x)\le q/14+2\cdot10^{-45}$, by splitting the integral at $r=x-2$ and using $e^{-110}<10^{-45}$.

For $\ell\ge4$ we group all $b\le B=b_4$. The bound $g\le1$ above 1 gives a density at most $\max(e^{-14t/B},1/14)$, as in Li. In detail, for $x=t/b\le1$ the density is at most $e^{-14x}$, and for $x>1$ it is at most $e^{-14x}+(1-e^{-14(x-1)})/14\le1/14$. We majorize the grouped maximum by $e^{-14t/B}$ up to $t/B=0.1885$ and by $0.07144$ afterwards. Both inequalities at the junction are checked by rational intervals.

## 3. Insertion by cells

For a fixed gate let $\mu_u$ be an upper bound on the penalized measure of cell $[uh,(u+1)h)$ divided by $h$, obtained by integrating the preceding density bound. Cap it at 1 using the ordinary density. For the inserted axis in cell $j$ define

$$
 L_j=\sum_{\mathbf u\in\mathbb Z_{\ge0}^{36}}
 F(j,\mathbf u)^2 \prod_{a=1}^{36}\mu_{u_a},
$$

where $F$ vanishes outside the total grid sum 1421. At any fixed retained configuration, the absolute value of the integral of $G$ in that single insertion cell is at most $h|F(j,\mathbf u)|$. This uses $|G|\le|F|$ and constancy of $F$ on each cell. The upper gates can correlate axes without changing this inequality.

The triangle inequality in the $L^2$ space on the 36 retained axes with the failure indicator, followed by the exponential majorant, now gives the bound for one gate

$$
\frac{1}{D}\sum_i\int\mathbf1_{A_b}(E_i G)^2\,d\lambda_c^{36}
\le\frac{37h^{38}}{37h^{37}}e^{25.2}
\left(\sum_j\sqrt{L_j}\right)^2.
$$

The square root is taken separately for each insertion cell. This avoids using one insertion-length allowance for all the mass.

## 4. Evaluation and checks

Write $p_r$ for the nine grid profiles and $\theta_r$ for their coefficient arrays. Put $A_{rs}(z)=\sum_u\mu_u p_r(u)p_s(u)z^u$, $B=A_{00}$ and $d=36$. The section array is

$$
L_j=\sum_{r,s}\sum_{y=0}^{1421-j}
\theta_r(j+y)\theta_s(j+y)[z^y]K_{rs,j}(z)
$$

with

$$
\begin{aligned}
K_{rs,j}={}&p_r(j)p_s(j)B^d\\
&+d\,p_0(j)\big(p_r(j)A_{s0}+p_s(j)A_{r0}\big)B^{d-1}\\
&+d\,p_0(j)^2\big(A_{rs}B+(d-1)A_{r0}A_{s0}\big)B^{d-2}.
\end{aligned}
$$

These terms distinguish both marks on the inserted axis, just one there, and both on retained axes. Convolving with a reversed coefficient product evaluates all $j$ together. The product enclosures use [the integer arithmetic from the original replay](profile37.py). Signed terms are combined before the nonnegative section masses are rounded upwards.

To enclose $e^{-x}$ for $0\le x\le110$, put $v=x/2^{80}$, use $1-v\le e^{-v}\le1/(1+v)$, then square 80 times with outward rounding at $10^{-60}$. Larger arguments use $[0,10^{-45}]$. Every section square root is rounded upwards using an integer square root. [The tests](test_lower37.py) compare the contraction against direct enumeration on a small signed example.

After downloading the input as in [the original replay instructions](profile37.md), run

~~~sh
python3 lower37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_lower37
~~~

These calculations replace the grouped small-fragment caps only. The original analytic comparison and the four upper-gate input rows remain hypotheses here.
