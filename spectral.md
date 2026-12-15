# A finite second-order bound and its spectral scale

**Hans Han · Appendix to [Avoiding the all-ones string](critical.md) · Research draft**

Let $1/2\le p<1$, $q=1-p$, $\lambda=nq$, $b=p-q$, $C_p=1+\frac23 b$, $\sigma=\sqrt{\lambda p}$. Let $G$ be a standard normal random variable and define

$$
H(t)=\mathbb E\!\left[\sqrt{t^2+G^2}-\frac{1}{\sqrt{t^2+G^2}}\right]\quad(t>0).
$$

It has a unique positive root $\beta$. A [rational quadrature check](beta_cert.py) gives $0.62498<\beta<0.625$.

**Theorem.** For $Y\sim\mathrm{Bin}(n,q)$ and $0\le m<n$, the condition

$$
nq-m\ge C_p+\beta\sqrt{npq}\tag{1}
$$

implies $\mathbb E[(Y-1)P(Y)P(Y-1)]\ge0$ for every polynomial $P$ of degree at most $m$. In particular,

$$
n_c(2m+1,p)\le
\left\lceil\frac{m+C_p+\beta^2p/2+\beta\sqrt{p(m+C_p)+\beta^2p^2/4}}{q}\right\rceil .
$$

Thus $q n_c\le m+\beta\sqrt{mp}+O(1)$ uniformly. The coefficient $\beta$ is sharp for this sufficient positive-semidefiniteness test. Sharpness for the actual threshold of limited independence is open in this argument.

## Reduction to three diagonals

For completeness, a polynomial lower bound for the indicator of zero on $0,\ldots,n$ with value 1 at zero has to be nonpositive at $1,\ldots,n$. At a vertex of the degree-$2m+1$ feasible polyhedron, $2m+1$ distinct constraints are active, provided $n\ge2m+1$. Hence its zeros consist of 1 and $m$ adjacent pairs. The polynomial is proportional to $(1-y)P(y)P(y-1)$ with a positive normalizing constant. The polyhedron is pointed and the objective is bounded. Finite-dimensional moment duality therefore makes the quadratic-form test sufficient for a zero-free count law matching the first $2m+1$ binomial moments. Choosing a uniformly random set of that many zero bits produces a law of $k$-wise independent bits avoiding all ones. Condition (1) automatically implies $n>2m+1$.

Put $a=q/p$, $w_i=\binom ni a^i$, $w_{-1}=0$, and expand $P=\sum_{i=0}^m x_i B_i$ in the Krawtchouk basis $B_i(y)=[z^i]\,(1+az)^{n-y}(1-z)^y$. Let $y_i=\sum_{j=i}^m x_j$, $x_{m+1}=y_{m+1}=0$. Set $z_i=\lambda-i-b$. The form $Q=\mathbb E[(Y-1)P(Y)P(Y-1)]$ satisfies

$$
\begin{aligned}
2pQ={}&\sum_{i=0}^m w_i z_i(y_i-y_{i+1})^2
-\sum_{i=0}^m (w_i-w_{i-1})y_i^2\\
&+\sum_{i=0}^m w_i q b(n-i)(x_i-x_{i+1})^2. \tag{2}
\end{aligned}
$$

Indeed the generating kernel for $\mathbb E[(Y-1)B_i(Y)B_j(Y-1)]$ is

$$
nq(1-s)(1+at)(1+ast)^{n-1}-
(1+ast)^n\frac{1+at}{1-t}.
$$

The diagonal of $Q$ is $[q(n-2i)-1]w_i$, and the coefficient of $x_ix_j$ for $i<j$ is $-(1+a)w_i-\mathbf1_{\{j=i+1\}}q(1-a)(n-i)w_i$. Expanding the right side of (2) recovers these coefficients after division by $2p$.

The last sum in (2) is nonnegative. Denote the symmetric tridiagonal matrix of the first line by $M$. Under (1) all its off-diagonal entries are nonpositive. It suffices to exhibit a strictly positive vector $v$ with $Mv\ge0$. Conjugation by the diagonal matrix with entries $v_i$ then gives a symmetric diagonally dominant matrix with nonnegative diagonal.

## A positive test vector

For $s=\sqrt{r^2+G^2}$ normal integration by parts gives $\mathbb E[G^2/s]=r^2\mathbb E[s^{-3}]$. Differentiating yields

$$
H'(r)=\mathbb E[s]/r,\qquad
H''(r)=-\mathbb E[G^2/s]/r^2,\qquad
H'''(r)=\mathbb E\left[\frac{2G^2}{r^3s}+\frac{G^2}{rs^3}\right].
$$

Consequently $H$ increases from $-\infty$ to a positive value at 1, and

$$
(r-1/r)H'(r)-H''(r)-H(r)=0.
$$

Set $\rho=2/3$ and $\alpha=\rho b$. For $r\ge\beta$ the ratio

$$
-\frac{rH''(r)}{H'(r)}=\frac{\mathbb E[G^2/s]}{\mathbb E[s]}
$$

is decreasing, since its numerator decreases and denominator increases. At $\beta$ it equals $1-\beta^2<\rho$ by the differential equation. Thus $H\le rH'$, $0\le-H''\le\rho H'/r$, and $0<H'''\le 3\rho H'/r^2$ by the derivative formula above. Also $H'''$ is decreasing.

Write $h=1/\sigma$, $t=(\lambda-i)h$, $r=t-\alpha h$, and choose $v_i=H(r)$. Assumption (1) gives $r\ge\beta+h$ on $0\le i\le m$, so $v_i>0$, and its extension $v_{m+1}$ is nonnegative. For the last row, replacing the zero boundary by this extension can only lower the matrix-vector product. Scale row $i$ by $(1+qth+qh^2)/(h w_i)$. Using $w_{i-1}/w_i=(1-pth)/(1+qth+qh^2)$, the result is bounded below by

$$
\frac{U[H(r)-H(r-h)]-W[H(r+h)-H(r)]}{h}-(t+qh)H(r),
$$

where $U=(1+qth+qh^2)(t/h-b)$ and $W=(1-pth)(t/h-b+1)$ are nonnegative. Direct expansion gives

$$
\begin{aligned}
U-W &=t^2-1+2qth-bqh^2\ge-1,\\
h(U+W)&=2t-bh(t^2+1)+2qh-bqh^2(2t+h).
\end{aligned}
$$

Since $H'''$ is decreasing, the cubic Taylor polynomial at $r$ bounds the backward difference from below and the forward difference from above. Both $U$ and $W$ are nonnegative, so the row is at least

$$
(U-W)H'-h(U+W)H''/2+h^2(U-W)H'''/6-(t+qh)H.
$$

Substitute $H''+H=(r-1/r)H'$, use $U-W\ge-1$ in the cubic term and discard the nonnegative contribution $-qhH''$. After division by $H'(r)$ this gives the lower bound

$$
\alpha h(t+1/r)+qh(2t-r-bh)
-\frac{\alpha h(t^2+1)+\alpha qh^2(2t+h)}{2r}-\frac{\rho h^2}{2r^2}.
$$

Multiplication by $2r/h$ turns this expression into

$$
\alpha(r^2-\alpha^2 h^2+1)+2q r^2-2q(b-\alpha)rh
-q\alpha(2\alpha+1)h^2-\rho h/r .
$$

Using $0<h<r$, $2q=1-b$ and $\alpha=2b/3$, this is at least

$$
\alpha+\left(1-b+\frac{2b^2}{9}+\frac{4b^3}{27}\right)r^2-\rho h/r>0.
$$

Indeed $h\le r-\beta<r^3$ since $\max_{r>0}(r-r^3)=2/(3\sqrt3)<\beta$. Also $\alpha=\rho b$ and $h/r<1$, so even $\rho b+(1-b)r^2$ exceeds $\rho h/r$. This proves (1).

## Limitation of the test

Suppose $\lambda=m+c\sqrt{mp}+o(\sqrt m)$ for a fixed $c<\beta$ while $m\to\infty$, allowing $p$ to vary. Fix $\max(0,c)<\delta<\beta$. Choose $V\in C_c^\infty((\delta,\infty))$ and set $y_i=V((\lambda-i)/\sigma)$, $x_i=y_i-y_{i+1}$. Multiplying (2) by $\sigma p^n$ and using the central limit theorem for binomial variables with variance tending to infinity gives

$$
\sigma p^n\,2pQ\ \longrightarrow\
\mathcal E(V)=\int_\delta^\infty t\big(V'(t)^2-V(t)^2\big)\phi(t)\,dt,
$$

with $\phi$ the standard normal density. Indeed $p^n w_i$ are the binomial probabilities. On the fixed compact support the first differences equal $hV'(t)+O(h^2)$ and $1-w_{i-1}/w_i=ht+O(h^2)$. The last sum contributes $O(\sigma^{-1})$ after scaling by the second-difference bound $O(h^2)$ and $q(n-i)\le\lambda$. The support is separated from both boundaries.

There is a test function of negative energy. For $H_+=\max(H,0)$ the differential identity gives $(t\phi H')'=-t\phi H$ on $t>\beta$. Hence $\mathcal E(H_+)=0$ by integration by parts. The bilinear cross term with a smooth compactly supported function $f$ positive at $\beta$ is $-\beta\phi(\beta)H'(\beta)f(\beta)<0$. Thus $H_++\epsilon f$ has negative energy for sufficiently small positive $\epsilon$. Truncate at infinity and mollify to obtain smooth compact support, preserving strict negativity by convergence in the weighted first-order Sobolev norm. This is valid because $H_+$ grows at most linearly and has bounded derivative away from its single corner. Consequently for every such $c$, the form fails to be positive semidefinite for large $m$. The polynomials constructed by this argument need not have the required adjacent lattice roots, which is why this converse applies only to the relaxed test.

## Poisson limit and numerical check

For fixed $m$ let $q\downarrow0$ with $nq\to\lambda$. The kernels converge coefficientwise, $w_i\to\lambda^i/i!$ and $q(n-i)\to\lambda$. For $\lambda-m>5/3+\beta\sqrt{\lambda}$ the same form is therefore positive semidefinite for the Poisson law. Continuity gives the boundary. This improves the large-$m$ sufficient condition $\lambda\ge m+1+2\sqrt m$ in [the earlier comparison](resolution.md#3-a-comparison-with-an-exact-poisson-model).

The code [beta_cert.py](beta_cert.py) bounds the integral of $(s-1/s)e^{-x^2/2}$ with $s=\sqrt{t^2+x^2}$ on $[0,\infty)$. For $0.6\le t\le1$ on $[0,6]$, the unweighted factor has absolute value at most 9, first derivative at most 4 in magnitude and second derivative at most 11 in magnitude. For the last estimate use $|s''|\le1/t$ and $|(1/s)''|\le2/t^3$. The exponential and its first two derivatives have absolute value at most one. Thus 32 bounds the absolute second derivative of the integrand. With 8192 equal panels the midpoint error is at most $6^3\cdot32/(24\cdot8192^2)$. The omitted tail lies between zero and $(7/6)e^{-18}$ by $s\le7x/6$ for $x\ge6$. All square roots and exponentials in the sums are enclosed by integer rounding. Signs at $0.62498$ and $0.625$ are strict even after these errors.
