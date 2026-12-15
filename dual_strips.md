# A Fourier obstruction for isolated cells

**Hans Han · Research draft · 15 December 2026**

The [Poisson strip theorem](poisson_strips.md) holds, with all its conclusions on prime labels and margins, up to

$$
 r=\lfloor(\gamma-\epsilon)\theta\rfloor,\qquad
 \gamma=1-\cos(2\pi/5)=\frac{5-\sqrt5}{4}=.690983\ldots,\qquad 0<\epsilon<\gamma .
$$

Thus the lower coefficient for the number of downward closed mixed observations there increases to $\gamma^2=(15-5\sqrt5)/8=.477457\ldots$ by taking $\epsilon,\alpha$ to zero after the large-$N$ limit. We replace the entrywise matrix bound with a separation argument. No new arithmetic estimate is needed.

## 1. Two consecutive directions force high frequencies

Fix $0<\beta<2\pi/5$. For a nonzero nonnegative array $M$ on a finite square, suppose no two positive cells are horizontally or vertically adjacent. Pad by zeros to twice the side length in both directions, take the unitary two-dimensional discrete Fourier transform, and normalize its squared magnitudes to a probability distribution. Write $X=\cos t$, $Y=\cos u$ for the two frequencies, represented in $[-\pi,\pi]$. Then

$$
 \mathbb E X=\mathbb E Y=0,\qquad
 \mathbb E[XY]\ge0,\qquad
 \mathbb E[(2X^2-1)(2Y^2-1)]\ge0 .
$$

Indeed cosine multipliers average the forward and backward shifts. The first two correlations vanish by isolation, including at the padded boundaries. The mixed ones are averages of nonnegative correlations at diagonal displacements.

Put $c=\cos(2\pi/5)=(\sqrt5-1)/4$, $d=\cos(4\pi/5)=-(\sqrt5+1)/4$ and $b=(1-2c)/(4d^2-c)$, so $0<b<.17$. Consider

$$
 f(X,Y)=X+Y-(2-b)XY-b(2X^2-1)(2Y^2-1).
$$

On $X\ge c$ and $Y\le0$ the derivative in $X$ is at least $1-4b>0$. At $X=c$ one has $f(c,Y)=-2bd(Y-d)^2$ by substitution. For $X\ge c$, $Y\ge0$, write the expression as $X(1-Y)+Y(1-X)+b[XY-(2X^2-1)(2Y^2-1)]$. The bracket is nonnegative unless both arguments are below $1/\sqrt2$, since $2s^2-1\le s$ on $[0,1]$. When both are below that cutoff the first two terms sum to at least $\min(X,1-X)\ge1-1/\sqrt2>b$. Thus on $\max(X,Y)\ge\cos\beta>c$ the polynomial is positive except at $(1,1)$ by symmetry.

Multiply both subtracted coefficients $2-b,b$ by $1-\delta$ for sufficiently small fixed $\delta>0$. The new polynomial is strictly positive on this compact region because the perturbation is positive near $(1,1)$ and the original minimum away from that neighborhood was positive. Its expectation is nonpositive. Consequently at least a fixed fraction $\eta_\beta>0$ of the squared Fourier norm lies where **both** $|t|,|u|>\beta$.

The cutoff is sharp for this uniform fraction argument. In the infinite periodic example $i+2j\equiv0\bmod5$ neighboring occupied cells are excluded. The indicator is a sum of five plane waves with frequency pairs $(2\pi k/5,4\pi k/5)$ modulo $2\pi$. Each has one absolute frequency at most $2\pi/5$. On growing squares padded as above the fraction beyond any strictly larger cutoff tends to zero. Indeed a truncated exponential has a bounded geometric sum away from its frequency, so its normalized one-dimensional Fourier energy there is $O(1/n)$ for side length $n$. Apply this to one factor of each wave and use Cauchy–Schwarz. This sharpness concerns the frequency argument alone.

## 2. Projection and the positive correction

Retain $n=6\lfloor4\theta/6\rfloor$, $m=n-1$, $w_j=\theta^j/j!$ and the orthogonal projection $P_0$ of [the Poisson proof](poisson_strips.md). Choose $\beta<2\pi/5$ close enough that $\gamma-\epsilon<2\sin^2(\beta/2)$. Let $H$ map a length-$n$ vector to its unitary Fourier transform after zero padding to $2n$, restricted to $|t|>\beta$. Then

$$
 \|HP_0\|_{2\to2}\ll e^{-a\theta}
$$

for some fixed $a>0$. Indeed in the Hermite proof take the two comparison constants strictly between $\sqrt{(\gamma-\epsilon)/2}$ and $\sin(\beta/2)$. That proof gives a uniform pointwise exponential estimate for the whole-circle Fourier series on this range. For truncation of $w_jp(j)$ with unit norm on the grid, use $R=\lfloor.70\theta\rfloor$ and interpolate the polynomial on one node per pair starting at $\lceil.54\theta\rceil+2k$, $0\le k\le R$. All nodal weights exceed $e^{.65\theta}$ eventually by Stirling on $[.54,1.94]$ in scaled units. The earlier endpoint proof now bounds the exponent at $m$ by

$$
 -.65+4(1-\log4)+.7(1+\log(4/.7))+o(1)<-.25 .
$$

The ratio of consecutive majorants is again below $1/2$. We need no estimate at zero because the argument uses no cyclic replacement at the boundary.

Write $R_0=I-P_0$ and use Frobenius norm for matrices. For every nonnegative $M$ supported on the nonheavy cells of the square, §1 yields $\|HMH^T\|_F\ge\sqrt{\eta_\beta}\|M\|_F$. Inserting $R_0$ on both sides of $M$ changes this transform by $O(e^{-a\theta})\|M\|_F$ by the operator norm bounds. Hence

$$
 \|R_0 M R_0\|_F\ge\tfrac12\sqrt{\eta_\beta}\|M\|_F .
$$

Minimize $\|R_0 M R_0\|_F^2$ over probability arrays supported on the nonheavy cells. For an empty support simply take the zero correction. Otherwise let $M$ be a minimizer and $Z=R_0 M R_0$. Differentiating toward a point mass at any nonheavy cell gives $Z_{ij}\ge\|Z\|_F^2\ge\eta_\beta/(4n^2)$ there, using orthogonality and $\|M\|_F\ge1/n$. Everywhere $|Z_{ij}|\le1$. Multiplying both sides by the diagonal weights produces a matrix with all required row and column moments zero. Its positive margin has lost only a polynomial factor, which the perturbation in the Poisson proof can absorb.

## 3. Axis interpolation

For the actual transfer put $R=\lfloor.70\theta\rfloor$ and use $R+1$ pairs indexed from zero through $R$ inclusive, starting at $\lceil.10\theta\rceil+2k$. Choose a heavy axis cell $d_k$ in each. For the Lagrange coefficient at zero write $y=k/R$, $v=.10+1.40y$ and $H_2(y)=-y\log y-(1-y)\log(1-y)$ with continuous endpoint conventions. The same denominator estimate and Stirling give uniformly

$$
 \theta^{-1}\log|\ell_k(0)|
 \le .7 H_2(y)+\tfrac12(1.5\log1.5-.1\log.1)-.7\log1.4+o(1).
$$

Indeed for the numerator sum $\log(d_j/\theta)$ over $j\ne k$ by a Riemann integral on $[.1,1.5]$ with density $1/2$, and use the lower denominator $2^R k!(R-k)!\theta^{-O(1)}$. The displayed main term is less than $v(1-\log v)-.05$ on the whole interval. One may check this on 100 equal subintervals by taking the smaller endpoint value of the concave factorial exponent and the maximum entropy nearest $1/2$. The [rational checks](test_dual_strips.py) give the details.

Thus each coefficient is below $w_{d_k-1} e^{-.04\theta}$ in magnitude for large $\theta$. All remaining estimates in [§§2–3 of the Poisson proof](poisson_strips.md) follow unchanged, since the positive correction at nonheavy square cells is at least a fixed multiple of $W_i W_j/n^2$ and the first term costs exponentially less there. Axis reserves, integral rounding and disjoint labels use the same arguments. This proves the strengthened result.
