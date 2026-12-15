# Two simultaneous strips of linear order from classical sieves

**Hans Han · Research draft · 15 December 2026**

The [adjacent-cell estimates](anchors.md) leave open which member of each pair contains enough observations. We give a finite matrix correction which makes this sufficient to preserve **both** strips of mixed moments at an order proportional to $\log\log x$. This proof does not use the bilinear hypothesis of [the higher-order conditional theorem](lift.md).

## Statement

Put $x=6N+1$, $B=N/\log^2 x$, $z=\exp((\log x)^\alpha)$ and $\theta=(1-\alpha)\log\log x$ for fixed $0<\alpha<1$. In the lists of eligible prime sets of $6k-1$ and $6k+1$ on $N/2<k\le N$, write $i,j$ for the two set sizes. For any fixed $P\ge0$ and sufficiently large $N$, one may prescribe the number of positions with two empty sets to be any integer from zero through $\lfloor B\theta^P\rfloor$ by permuting just the right list, preserving

* the two one-sided lists of sets, disjointness at each position and the square eligibility test,
* the joint prime labels at every position for each prime outside $(z,x^{.4999}]$,
* the original maximum of $i+j$ as a support cap,
* in each stratum of the fixed labels, all sums of $\binom iu\binom jv$ with **either** $u\le r$ **or** $v\le r$, where $r=\lfloor.045\theta\rfloor$.

This is an asymptotic result. The [orthogonal projection](orthogonal.md) improves the coefficient to $.19$ and the [Poisson projection](poisson_strips.md) allows any fixed coefficient below $1/2$. A moved prime need not divide the integer at its new position. It gives no estimate of the actual number of twins.

**Consequence for measurement counts.** For ordinary count tables, consider any downward closed family of mixed binomial moments as in [the conditional threshold result](lift.md). If it misses $(r+1,r+1)$, all observed orders belong to the two strips. The uncertainty at zero is then at least $\lfloor B\rfloor$. Thus for width at most $B/(2\log\log x)$ the family must contain at least $(r+2)^2$ moments. Since $\alpha$ may be arbitrarily small and the [product majorant](lift.md) gives the upper bound by classical inputs, the minimum number is unconditionally of order $(\log\log x)^2$. More precisely its ratio to $(\log\log x)^2$ has lower limit at least $.045^2$ and upper limit at most $4$.

## 1. A finite positive correction on a square

Take a sufficiently large multiple $n$ of six and put $m=n-1$. Let $0\le r\le .038m$ and $w_j=\binom mj$ on $0\le j<n$. Let $L$ be a matrix of zeros and ones on this square, with no two ones horizontally or vertically adjacent. Then there is a real matrix $Y$ such that every row and column separately has zero moments through order $r$,

$$
 |Y_{ij}|<7w_iw_j\quad\text{everywhere},\qquad
 Y_{ij}>.01w_iw_j\quad\text{if }L_{ij}=1 .
 \tag{1}
$$

### A kernel with controlled signs

Let $A$ take a sequence on the cyclic grid to its value minus the average of its two nearest neighbors. Let $A'$ have the two wraparound entries removed, without changing the diagonal. The multiplier of $A$ is $1-\cos t$ at frequencies $t=2\pi j/n$ represented in $[-\pi,\pi]$. Let $C$ be cyclic convolution with multiplier $\Phi$ obtained by extending $1-\cos t$ on $[-\pi/3,\pi/3]$ periodically, with period $2\pi/3$.

The Fourier series for $\Phi$ has constant coefficient $1-e_*$, $e_*=3\sqrt3/(2\pi)$, and coefficient $e_*(-1)^k/(9k^2-1)$ at $3k\ne0$, by integrating cosine on the central interval. All others vanish. The series converges absolutely. On the grid, coefficients with indices congruent modulo $n$ are added. Because $6\mid n$, all the summands at a fixed index have the same sign. The full absolute sum is $\Phi(\pi/3)=1/2$ and the signed sum is $\Phi(0)=0$. Consequently $C$ has total positive and negative mass $1/4$ each in every row, with the negative mass counted in magnitude. Its entries vanish at displacements $\pm1$. If $1-e$ is its diagonal then $e\to e_*$, so $.82<e<.83$ for large $n$.

Write $U=A'-C$. Each row has diagonal $e$, other positive mass $1/4$, negative mass at most one on adjacent positions, and remaining negative mass $e-3/4$. For $L_{ij}=1$ the negative adjacent positions in the two single-coordinate directions multiply zeros. Bounding every other unfavorable product by its absolute value and keeping just the favorable product of the two diagonals gives

$$
 (ULU^T)_{ij}
 \ge e^2-2e(e-3/4)-2(1/4)(1+e-3/4)
 =e-e^2-1/8>.016 .
$$

The maximum absolute row sum of $U$ is at most $5/2$.

### Killing the unwanted polynomial moments

For $0\le k\le r$ define two column vectors by

$$
 u_k(j)=2^{-m}[z^j](1-z)^k(1+z)^{m-k},
 \qquad v_k(j)=[z^k](1-z)^j(1+z)^{m-j}.
$$

These are the elementary Krawtchouk coefficient formulas. We have $v_l^T u_k=\mathbf1_{l=k}$ since

$$
 \sum_j u_k(j)(1-z)^j(1+z)^{m-j}=z^k.
$$

By expanding both products, $2^m\binom mk u_k(j)=w_j v_k(j)$. Also $v_k(j)$ has degree at most $k$ in $j$ by the binomial formula, and $|v_k(j)|\le\binom mk$. Hence $P_0=\sum_{k=0}^r u_k v_k^T$ is a projection onto the space of vectors $w_j p(j)$ with $p$ a polynomial of degree at most $r$.

Let $\|\cdot\|_1$ and $\|\cdot\|_\infty$ denote respectively maximum absolute column sum and row sum. We claim

$$
 \|UP_0\|_1=o(1).
 \tag{2}
$$

Indeed the unnormalized discrete Fourier transform of $u_k$ has modulus $|\sin(t/2)|^k|\cos(t/2)|^{m-k}$. The multiplier of $A-C$ vanishes for $|t|\le\pi/3$ and has magnitude at most two everywhere. For $|t|>\pi/3$ the displayed modulus is bounded by $2^{-k}(\sqrt3/2)^{m-k}$ since $k/m<1/4$. Inverting the Fourier transform and adding the endpoint cost from $A'-A$ gives

$$
 \|Uu_k\|_{\ell^1}\le 2n\,2^{-k}(\sqrt3/2)^{m-k}+2^{-m}.
$$

The last term is valid since both endpoints of $u_k$ have magnitude $2^{-m}$. Multiply by $\binom mk$ and sum over $k\le r$. Put $H(t)=-t\log t-(1-t)\log(1-t)$, with $0\log0=0$. By the binomial theorem $\binom mk\le e^{mH(k/m)}$. For $0\le t\le.038$,

$$
 H(t)-t\log2+(1-t)\log(\sqrt3/2)<-.003,\qquad
 H(t)-\log2<-.5 .
$$

Both expressions increase on this interval and the endpoint bounds follow by [rational logarithm checks](test_simultaneous.py). This proves (2).

Now let $T=(I-P_0^T)U$ and $W=\operatorname{diag}(w_0,\ldots,w_m)$. Since $U$ is symmetric, (2) gives $\|T-U\|_\infty=o(1)$. Consequently the entries of $TLT^T$ differ from those of $ULU^T$ uniformly by $o(1)$, using the absolute row sum bound and $|L_{ij}|\le1$. Set $Y=WTLT^TW$. The annihilation of moments follows because $T^T$ kills the weighted polynomials. This proves (1).

## 2. The central square in the actual table

Work in the stratum with no counted prime outside $(z,x^{.4999}]$. Denote its table by $h$ and put

$$
 n=6\lfloor\theta/5\rfloor,\quad m=n-1,\quad
 l=\lfloor\theta-m/2\rfloor,\qquad
 J=\{l,\ldots,l+m\}.
$$

We have $r\le.038m$ eventually. Write $w'_i=\binom{m}{i-l}$ for $i\in J$. Uniformly,

$$
 \frac{\theta^i}{i!}\ \ge\ w'_i e^{.16\theta}.
 \tag{3}
$$

Indeed put $v=i/\theta$ and $q=(i-l)/m$. Then $v(1-\log v)\ge1-(v-1)^2$ by $\log v\le v-1$, and $H(q)\le\log2-2(q-1/2)^2$ by the second derivative. Since $v-1=(m/\theta)(q-1/2)+O(1/\theta)$ and $m/\theta\to1.2<2$, Stirling gives

$$
 \log\left(\frac{\theta^i}{i!\,w'_i}\right)
 \ge \theta-m\log2-O(\log\theta)>.16\theta.
$$

Define heavy cells on $(\{0\}\cup J)^2$ away from the origin by the following lower cutoffs,

$$
 h_{i0}\ge B w'_i e^{.15\theta},\qquad
 h_{0j}\ge B w'_j e^{.15\theta},\qquad
 h_{ij}\ge B w'_i w'_j e^{.30\theta}
 \quad(i,j\in J).
$$

By [the two adjacent-cell estimates (1)](anchors.md), each consecutive pair in an axis or in a row or column of the square contains a heavy cell. In making this inference use (3) at both indices and the fact that neighboring factorial weights differ by at most a polynomial. Their total index is at most $3.2\theta+O(1)$, within the estimate. Let $L$ be the indicator of nonheavy cells on the central square. Apply §1 to get $Y$ on this square, translating indices by $l$ and extending by zero elsewhere. Translation preserves all the required moment identities.

## 3. Achieving the target with positive reserves

Along each axis take $r+2$ disjoint pairs starting at $l+25k$, $0\le k\le r+1$, possible since $25(.045)<1.2$. Select one heavy cell per pair. For any $s\in J\cup\{0\}$ select $r+1$ of the resulting left indices avoiding $s$. Interpolate evaluation at $s$ on these nodes $b_0<\cdots<b_r$, and subtract the representation from the point mass to obtain

$$
 F_s=\delta_s-\sum_{k=0}^r\left(\prod_{h\ne k}\frac{s-b_h}{b_k-b_h}\right)\delta_{b_k}.
$$

Construct $G_t$ on the right axis in the same way. The sums of all polynomials up to degree $r$ against each vector vanish. Because distinct ordered nodes satisfy $|b_k-b_h|\ge24|k-h|$ and $|s-b_h|\le1.61\theta$ eventually, the absolute sum of interpolation coefficients is at most

$$
 \left(\frac{1.61\theta}{24}\right)^r\frac{2^r}{r!}< e^{.10\theta}
$$

for large $\theta$. Indeed $.045\log(3.22e/(24\cdot.045))<.10$.

Let $H_0$ be the desired integer at zero and $D=H_0-h_{00}$, so $|D|\ll B(1+\theta^P)$ by the classical upper bound. Use the real perturbation

$$
 \begin{aligned}
 Z={}&D F_0G_0^T\\
 &+ B\sum_{\substack{s\in J\\(s,0)\text{ nonheavy}}} F_sG_0^T
 +B\sum_{\substack{t\in J\\(0,t)\text{ nonheavy}}}F_0G_t^T\\
 &+B e^{.24\theta}Y .
 \end{aligned}
$$

Every row and every column has moments through $r$ unchanged. The new origin count is $H_0$. Each nonheavy cell on the specified axes gains exactly $B$. The remaining axis costs are at most $B e^{(.10+o(1))\theta}$, negligible at heavy cells. The first three terms together have entries at most $B e^{(.20+o(1))\theta}$ in magnitude. Thus each nonheavy cell on the square gains at least $B$ eventually by (1). On a heavy interior cell the total cost is $o(Bw'_iw'_je^{.30\theta})$. Every cell in $(\{0\}\cup J)^2$ other than zero now has at least $B$ entries.

## 4. Integer correction and labels

Choose $r+1$ consecutive nodes $D_0\subset J$. For $u\in I=(\{0\}\cup J)\setminus D_0$ let $B_u$ be $\delta_u$ minus its interpolating representation on $D_0$. All its coefficients are integers because the binomial evaluation matrix through degree $r$ on consecutive nodes has determinant one. Its entries are at most $(3\theta)^r$ in absolute value. Then

$$
 Z=\sum_{u,v\in I}Z_{uv}B_uB_v^T .
$$

The right side agrees on $I^2$, then on the remaining entries of each row indexed by $I$ by the moment constraints, and finally on every column by the same argument.

Round just the coefficients $Z_{uv}$ in this expansion to nearest integers, leaving $Z_{00}=D$ unchanged. The entrywise change is at most $(n+1)^2(3\theta)^{2r}=N^{o(1)}=o(B)$. This gives a nonnegative integer table satisfying both strips. The largest altered total is at most $3.2\theta+O(1)$, within the original cap forced by the adjacent-cell bound out to $5\theta$.

All altered rows have size at least $B e^{.15\theta}$ since they have heavy cells. Permute the right sets among these rows and remove any conflicts by swaps within rows as in [the two-row proof, §5](anchors.md). The swaps preserve the full table and hence both strips. This proves the statement.
