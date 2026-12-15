# Extending both strips by orthogonal projection

**Hans Han · Research draft · 15 December 2026**

In the [simultaneous theorem](simultaneous.md) one can take

$$
r=\lfloor .19\theta\rfloor,\qquad \theta=(1-\alpha)\log\log x .
$$

All conclusions, including the label and support restrictions, are retained. In particular the lower coefficient for the number of downward closed mixed-moment observations in units of $(\log\log x)^2$ rises to $.19^2=.0361$ by letting $\alpha$ decrease to zero after the large-$N$ limit. The proof is unconditional and uses the same [classical arithmetic estimates](anchors.md). We detail only the changes to the matrix proof.

## 1. Projection up to degree $.133m$

In [§1 of that proof](simultaneous.md) keep $n$ divisible by six, $m=n-1$, the weights $w_j=\binom mj$, and $U=A'-C$. Replace $P_0$ by the Euclidean orthogonal projection onto

$$
 \mathcal V_r=\{(w_jp(j))_{j=0}^m:\deg p\le r\}.
$$

We show $\|UP_0\|_1=o(1)$ for $r\le.133m$. This suffices for exactly the same positive correction on the square.

For a vector $b\in\mathcal V_r$ of Euclidean norm one, the ordinary polynomial $F(\zeta)=\sum b_j\zeta^j$ is a linear combination of $(1-\zeta)^k(1+\zeta)^{m-k}$ for $0\le k\le r$ by the coefficient identities of the earlier proof. Conversely these span the space. At $\zeta=e^{it}$, $-\pi<t<\pi$, put $y=\tan(t/2)$. Thus

$$
 F(e^{it})=e^{imt/2}(1+y^2)^{-m/2}q(y),\qquad \deg q\le r .
$$

By orthogonality on the circle, $\int_{\mathbb R}|q(y)|^2(1+y^2)^{-m-1}dy=\pi$. We claim that for $|t|\ge\pi/3$ the modulus of this Fourier polynomial is exponentially small in $m$, uniformly for all such vectors.

Write $\rho(y)=(1+y^2)^{-m-1}$. The operator

$$
 \mathcal L q=-\rho^{-1}((1+y^2)\rho q')'=-(1+y^2)q''+2myq'
$$

is symmetric on polynomials of degree at most $r$ in this weighted inner product by integration by parts. The boundary term vanishes since $2r<2m$. The operator preserves degree filtrations and its diagonal on the monomials is $\lambda_k=k(2m+1-k)$. Hence there is an orthonormal basis of real polynomial eigenfunctions $q_k$ of degrees $k\le r$. Put $y=\sinh u$, $a=m+1/2$, $Y(u)=(\cosh u)^{-a}q_k(\sinh u)$. Then $\int |Y|^2du=1$ and differentiation gives

$$
 -Y''+[a^2\tanh^2u-a\operatorname{sech}^2u]Y=\lambda_kY.
$$

The eigenfunction and its first derivative decay at both ends since $a>k$. Integration gives $\|Y'\|_2^2\le\lambda_k+a$. Therefore $|Y(u)|^2\le2\|Y'\|_2$ by integration of $(Y^2)'$.

For large $m$ we have $\lambda_k/m^2\le .133(2-.133)+O(1/m)<.2485$. Fix $u_0>0$ by $\tanh^2 u_0=.249$. On $|u|\ge u_0$ the potential minus $\lambda_k$ exceeds $.0004m^2$ for all sufficiently large $m$. Consequently

$$
 |Y(u)|\ll\sqrt m\,\exp[-.02m(|u|-u_0)] .
$$

Indeed on each half-line the right side with a sufficiently large absolute constant dominates both signs at the finite endpoint and is a supersolution of the differential equation. A positive interior maximum of either signed difference would contradict the differential inequality, and all functions tend to zero at infinity.

When $|t|\ge\pi/3$ we have $|\tanh u|=|\sin(t/2)|\ge1/2$, so $|u|\ge\operatorname{arctanh}(1/2)>u_0$. Multiplying the last display by $(\cosh u)^{1/2}$ still gives exponential decay in $m$ uniformly there. Expanding $q$ in the orthonormal eigenbasis costs at most $\sqrt{\pi(r+1)}$ by Cauchy–Schwarz. This proves the claim, including $t=\pm\pi$ by continuity.

The cyclic matrix $A-C$ vanishes on lower frequencies and is bounded by two on all frequencies. The discrete inverse transform therefore gives $\|(A-C)b\|_{\ell^1}\ll n e^{-c m}$ for some constant $c>0$. For the noncyclic boundary correction we also need $b_0,b_m$ small. Write $b_j=w_jp(j)$ and take $r+1$ consecutive nodes centered at $m/2$ to within one lattice step. These lie in $[.4m,.6m]$ eventually, so $w_j\ge e^{.65m}$ there by Stirling. Hence $|p(j)|\le e^{-.65m}$ on the nodes. At either endpoint the sum of absolute Lagrange coefficients is at most $(1.2m)^r/r!\le e^{.44m}$ since $.133\log(1.2e/.133)<.44$. As $w_0=w_m=1$, the endpoint cost is exponentially small too. Apply the resulting uniform bound to each column of the orthogonal projection, whose Euclidean norm is at most one. This proves $\|UP_0\|_1=o(1)$ as required.

## 2. Choice of the central square and interpolation nodes

Take $n=6\lfloor1.43\theta/6\rfloor$ and $l=\lfloor\theta-m/2\rfloor$ with $m=n-1$. Then $r\le.133m$ eventually. As before take $J=\{l,\ldots,l+m\}$ and $w'_i=\binom{m}{i-l}$. The entropy comparison of [§2](simultaneous.md) gives

$$
 \log\left(\frac{\theta^i}{i!\,w'_i}\right)
 \ge\theta-m\log2-O(\log\theta)>.008\theta
$$

since $1-1.43\log2>.008$. Define the heavy thresholds as $Bw'_i e^{.005\theta}$ on either axis and $Bw'_iw'_j e^{.010\theta}$ on the square. Every adjacent pair still has a heavy member. The highest total in the square is at most $3.43\theta+O(1)$.

Use the $r+2$ pairs with starts $\lceil.6\theta\rceil+4k$ for $0\le k\le r+1$ on each axis. Every index of these pairs lies in $[.6\theta,1.4\theta]$ eventually. At each such index $i$ the ratio $(i-l)/m$ lies in $[.21,.79]$ eventually. Thus $w'_i\ge e^{.70\theta}$ by Stirling and $1.43H(.21)>.70$, where $H$ is binary entropy with natural logarithms.

Choose one heavy cell per pair and use $r+1$ of those nodes avoiding a target $s$ in $\{0\}\cup J$. The spacing is at least three and the distance to the target is at most $1.41\theta$. The sum of absolute Lagrange coefficients is at most $(2.82\theta/3)^r/r!<e^{.51\theta}$ because $.19\log(2.82e/(3\cdot.19))<.51$. Consequently the vectors $F_s,G_s$ in [§3](simultaneous.md) have entries bounded in absolute value by $w'_i$ at every $i\in J$ and by one at zero. The bound at nonnodes follows directly from their definition.

Use the same four-term real perturbation with multiplier $Be^{.005\theta}$ on the matrix $Y$. The first three terms cost at most $B\theta^{O_P(1)}$ times the corresponding weight on either axis or product of weights inside the square. Hence the correction remains affordable in every heavy cell and leaves at least $B$ in every nonheavy cell other than the origin. All integer correction and label arguments in [§4](simultaneous.md) apply unchanged. The absolute entrywise rounding error still satisfies $(n+1)^2(3\theta)^{2r}=N^{o(1)}$.

[Finite checks](test_orthogonal.py) verify the constants and polynomial identities. The differential and asymptotic estimates are proved above.
