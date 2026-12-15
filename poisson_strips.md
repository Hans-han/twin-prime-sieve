# A half-order threshold from a Poisson weight and a Hermite bound

**Hans Han · Research draft · 15 December 2026**

We strengthen [the simultaneous permutation theorem](simultaneous.md). Let $0<\alpha<1$, $0<\epsilon<1/2$ and $P\ge0$ be fixed. Write $x=6N+1$, $B=N/\log^2x$ and $\theta=(1-\alpha)\log\log x$. For all sufficiently large $N$, **any** integer from 0 to $\lfloor B\theta^P\rfloor$ can be made the paired-empty count in the model of that theorem while preserving both strips through order

$$
r=\lfloor(1/2-\epsilon)\theta\rfloor.
$$

Specifically, permute only the right sets, preserving disjointness and size eligibility, all labels outside $(\exp((\log x)^\alpha),x^{.4999}]$ at every position, both full margins, the actual maximum total as a cap, and every mixed binomial moment with either order at most $r$ in every stratum of the fixed labels. The proof uses the sieve inputs of [the adjacent-cell estimate](anchors.md) and no recent bilinear hypothesis. The resulting permutations can violate divisibility at individual positions. **No assertion that real twins are present or absent follows.**

Let $m_\downarrow(N)$ be the minimum number of positive-positive mixed orders, given the full margins and the cap, needed for width at most $B/(2\log\log x)$ in [the integer table problem](lift.md), with the set of mixed orders downward closed among positive indices. Then

$$
\frac14\le\liminf\frac{m_\downarrow(N)}{(\log\log x)^2}
\le\limsup\frac{m_\downarrow(N)}{(\log\log x)^2}\le4 .
$$

Indeed missing $(r+1,r+1)$ leaves only the two strips, so at least $(r+1)^2$ mixed orders are required. Let $\epsilon,\alpha$ tend to zero **after** the limit in $N$. The last inequality is the product polynomial bound in the linked note.

## 1. A projection with the actual factorial weights

Keep the symmetric matrix $U=A'-C$ from [the finite correction](simultaneous.md). Its cyclic part kills frequencies $|t|\le\pi/3$. Put $n=6\lfloor4\theta/6\rfloor$, $m=n-1$, $w_j=\theta^j/j!$ for $0\le j\le m$. We use the Euclidean orthogonal projection $P_0$ onto the vectors $b_j=w_j p(j)$ of polynomial degree at most $r$. We prove

$$
\|UP_0\|_1=o(1) \tag{1}
$$

in maximum column sum. Unlike [the binomial projection](orthogonal.md), the infinite extension of a column now has a Gaussian weight after a change of variables.

### Endpoints and truncation

Let $\|b\|_2=1$. Extend $b_j$ by the same formula to all nonnegative indices. We give details of an interpolation bound also used in §3. Set $R=\lfloor\theta/2\rfloor$. Take one node in each pair starting at $\lceil.54\theta\rceil+2k$, $0\le k\le R$, allowing a bounded translation. At every node $d_k$ we have $w_{d_k}\ge e^{.872\theta}$ eventually by Stirling, since $v(1-\log v)>.872$ at both $.54$ and $1.54$ and is concave. Thus $|p(d_k)|\le e^{-.872\theta}$.

In the $k$th Lagrange coefficient, the absolute denominator is at least

$$
2^R k!(R-k)!\,\theta^{-O(1)} ,
$$

since the distances at rank separation $h$ are at least $2h-1$ and $\prod_{h\le R}(1-1/(2h))\gg (R+1)^{-1}$. At zero, the numerator is at most $(1.04\theta+O(1))^R$ by the arithmetic-geometric mean inequality on the other nodes. The sum of absolute coefficients is at most

$$
\theta^{O(1)}\frac{(1.04\theta+O(1))^R}{R!}\le e^{.867\theta}
$$

eventually, since $(1+\log 2.08)/2<.867$. This proves exponential smallness of $b_0$.

For $j\ge m$, replace the numerator by $j^R$. Then

$$
|b_j|\le \theta^{O(1)} e^{-.872\theta}\frac{\theta^j}{j!}\frac{j^R}{R!}.
$$

At $m$ the exponent per $\theta$ is at most $-.872+4(1-\log4)+(1+\log8)/2+o(1)<-.8$. The ratio of successive majorants is at most $\theta e^{R/j}/(j+1)<1/2$ eventually. Hence $|b_m|+\sum_{j>m}|b_j|$ is exponentially small.

### The continuous Fourier bound

Expanding $p$ in falling factorials gives

$$
F(z)=\sum_{j\ge0} b_j z^j=e^{\theta z}Q(z),\qquad\deg Q\le r.
$$

The squared mean of $|F|$ on the unit circle is $1+o(1)$ by the tail bound. Put $s=\sin(t/2)$ for $-\pi\le t\le\pi$. The frequencies of $e^{-irt/2}Q(e^{it})$ in $t/2$ are $2j-r$, $0\le j\le r$. Split the expression into its even and odd parts in $t$. By expanding powers of $\sqrt{1-s^2}+is$, one part has the form $A(s)$ and the other $\sqrt{1-s^2}D(s)$ with degrees at most $r$. When $r$ is odd the first part is odd. These two parts are orthogonal for the even weight $e^{2\theta\cos t}$. Absorb $e^\theta$ into both polynomials. As $dt=2\,ds/\sqrt{1-s^2}$, for either resulting polynomial $H$ we obtain for each fixed $0<c<1$

$$
\int_{-c}^{c} |e^{-2\theta s^2}H(s)|^2\,ds\ll_c 1 . \tag{2}
$$

We justify using this local bound to control the entire line. Under $u=2\sqrt\theta\,s$, the span of $e^{-u^2/2}$ times polynomials of degree at most $r$ has an orthonormal basis $Y_k$ satisfying

$$
-Y_k''+u^2Y_k=(2k+1)Y_k,\qquad 0\le k\le r .
$$

Indeed the conjugated polynomial operator is $-d^2/du^2+2u\,d/du+1$, symmetric for the Gaussian weight $e^{-u^2}$ and triangular with diagonal $2k+1$. Integration by parts gives $\|Y_k'\|_2^2\le2k+1$, hence $|Y_k|^2\le2\|Y_k'\|_2$ by integrating the derivative of the square.

Choose $\sqrt{1-2\epsilon}/2<a<c<1/2$. On $|u|\ge2a\sqrt\theta$ we have $u^2-(2k+1)\ge d^2\theta$ for some fixed $d>0$ eventually. Comparison on each half-line with the decaying exponential gives

$$
|Y_k(u)|\ll \theta^{1/4}\exp[-d\sqrt\theta(|u|-2a\sqrt\theta)] .
$$

The majorant dominates at the endpoint and is a supersolution. Both functions vanish at infinity, so a positive maximum of either signed difference is impossible. By Cauchy–Schwarz over the $r+1$ basis vectors, every unit vector in the scaled space in $ds$ has exponentially small supremum and squared integral on $|s|\ge c$. The change of normalization contributes only $(2\sqrt\theta)^{1/2}$. Thus its norm on $[-c,c]$ is at least $1/2$ for large $\theta$. Applying (2) after normalization shows the full-line norm is bounded and each weighted polynomial is exponentially small on $|s|\ge1/2$.

It follows that $|F(e^{it})|$ is exponentially small on $|t|\ge\pi/3$. The truncated transform differs by an exponentially small tail. As in [the orthogonal argument](orthogonal.md), the cyclic part of $U$ has multiplier bounded by two and the boundary error uses just $b_0,b_m$. Inverse discrete transformation now gives $\|Ub\|_{\ell^1}\ll n e^{-c'\theta}$ for some $c'>0$. Apply this to each normalized nonzero column of $P_0$, whose original norm is at most one, to prove (1).

## 2. The table and the square correction

Use the empty-outside-label stratum in [the two-row argument](anchors.md). Its adjacent-cell estimate (1) holds through total $8\theta$. Indeed with the same pool the expected log of the forced product is at most $(8\cdot10^{-7}+o(1))\log x$. The minimum factorial weight is at least $\exp((-8.64+o(1))\theta)$ since $8(1-\log8)>-8.64$. Even after the $B$ factor the summed $O(x/\log^{20}x+\sqrt x)$ errors and arbitrary-log-saving errors are negligible. No other step there uses the smaller total.

Take $J=\{1,\ldots,n\}$ and put $W_0=1$, $W_i=w_{i-1}$ for $i\in J$. The factorial weight at $i$ is $\theta W_i/i\ge W_i/4$. Call a cell other than zero heavy when

$$
h_{ij}\ge B W_i W_j\theta^{-K}
$$

for a sufficiently large fixed $K$. Neighboring weights differ by at most a polynomial factor, so each adjacent pair on either axis and in each row or column of the square contains a heavy cell. On $J^2$ let $L$ mark the nonheavy cells. Use (1) in [the finite correction, §1](simultaneous.md) with weights $W_i$ and the translation by one. We obtain a real matrix $Y$ with zero row and column moments through $r$, supported on the square, with $|Y_{ij}|<7W_iW_j$ and $Y_{ij}>.01W_iW_j$ at nonheavy cells. In particular $W_i$ may be small near the top end, but $\min W_i\ge e^{-2\theta}$ for large $\theta$.

## 3. Interpolation, reserves and integrality

In each axis choose one heavy node per pair as in §1. Write $F_s$ for the unit mass at $s$ minus its interpolation on these left nodes, $G_s$ for the right analogue. We need these only for $s=0$ and for nonheavy axis cells, so $s$ is never an interpolation node. Both vectors annihilate all polynomials through $R$. At every selected node $i$ the coefficient for $s=0$ is bounded by $W_i e^{-.004\theta}$ by §1. For arbitrary $s\le n$ the crude bound $(4\theta+1)^{R+1}$ suffices.

For a prescribed count $H_0$ use $D=H_0-h_{00}=O(B(1+\theta^P))$. Apply the real change

$$
D F_0G_0^T+
N^{1/3}\sum_{(s,0)\ \mathrm{nonheavy},\,s\in J} F_sG_0^T+
N^{1/3}\sum_{(0,t)\ \mathrm{nonheavy},\,t\in J} F_0G_t^T+
B\theta^{-K-2}Y .
$$

The second and third terms give every nonheavy axis cell exactly $N^{1/3}$ additional units, with all other costs $N^{1/3+o(1)}$. The first term at any cell away from zero costs $O(B(1+\theta^P)e^{-.004\theta}W_iW_j)$, negligible compared with both a heavy cell and the positive correction at a nonheavy interior cell. The last term costs a vanishing fraction of any heavy cell. All nonorigin cells now have at least $N^{1/3}$ units eventually because $B\theta^{-K-2}\min W_i^2=N^{1-o(1)}$.

Round using $r+1$ consecutive positive nodes as in [the integral basis argument, §4](simultaneous.md). The entrywise error is at most $(n+1)^2(4\theta+1)^{2r}=N^{o(1)}$, the origin is unchanged and both strips are preserved. The original support cap is at least $2n$ by the adjacent estimate starting at $(n,n)$. Every changed row has size at least $B e^{-2\theta}\theta^{-K-O(1)}$ by $W_i\ge e^{-2\theta}$ and a heavy member near column $\lfloor\theta\rfloor$. This suffices for the [conflict-removing swaps](anchors.md) because $z=\exp((\log x)^\alpha)$ dominates every fixed power of $\log x$. All changed prime labels are eligible throughout the block. This completes the construction.

[Finite checks](test_poisson_strips.py) cover the slack in the exponential inequalities, the polynomial transform, the oscillator equation and the parity split. They do not test the underlying asymptotic estimates.
