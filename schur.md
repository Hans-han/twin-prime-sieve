# Endpoint exchange and an exact reduction to one-coordinate tests

**Hans Han · 15 December 2026 · Research draft**

A profile that changes sign when the two endpoints are interchanged has zero double integral. Can it improve the score for 35 interior positions and one endpoint? For the monotone quadratic models below the answer is **no**. But there are symmetric profiles with zero double integral that strictly improve the one-endpoint optimum, even under a triangular support constraint. A rational example is given in Section 5.

The distinction matters for [the endpoint estimate](profile37.md). A profile can treat the two endpoints together differently from all interior coordinates while still being symmetric under exchanging just the endpoints. The example here has a designed scalar interior score. It supplies no numerical improvement on the 37-shift prime calculation and no transfer theorem for primes.

## 1. The model and its one-endpoint test

Let $X$ be a finite measure space with measure $\nu$ and scalar size $t:X\to[0,S]$. Use a real Hilbert space $H$ for functions of the interior variables. For each $z\in[0,S]$, let $H_z\subset H$ be a closed subspace of active interior functions, decreasing under inclusion as $z$ increases. Set $H_z=0$ for $z>S$. Let $J_z$ be a uniformly bounded self-adjoint interior score on $H_z$, such that

$$
\langle v,J_wv\rangle\le\langle v,J_zv\rangle
\qquad (w\ge z,\ v\in H_w).
$$

All operator fields and sections below are assumed measurable, with separable $H$. For instance, $H_z$ can restrict the interior total to at most $S-z$. Sums of squared interior erasures with prices nonincreasing in the total retained length have this monotonicity, even for signed prices. A dependence on fragments beyond total length needs a separate check.

Fix $\lambda$ with $B_z=\lambda I-J_z\ge\eta I$ on $H_z$ for some $\eta>0$. Write $R_z$ for $B_z^{-1}$ on $H_z$, extended by zero on its orthogonal complement. This is a decreasing family of positive semidefinite operators, by

$$
\langle h,R_zh\rangle=\sup_{v\in H_z}
\left(2\langle h,v\rangle-\langle v,B_zv\rangle\right).
$$

Let $P$ be a bounded positive semidefinite endpoint price on $H$. Write $x$ for $t(x)$ in subscripts. The **one-endpoint condition** says that for every square-integrable $f(x)\in H_x$,

$$
\int\langle f(x),J_x f(x)\rangle\,d\nu(x)
 +\left\|P^{1/2}\int f(x)\,d\nu(x)\right\|^2
 \le\lambda\int\|f(x)\|^2\,d\nu(x).
$$

Equivalently,

$$
P^{1/2} L_0 P^{1/2}\le I,\qquad L_0=\int R_x\,d\nu(x).
\tag{1}
$$

Indeed the difference between the right side and the interior term is the squared norm with fibre metrics $B_x$. In these metrics, the adjoint of $f\mapsto P^{1/2}\int f$ sends $h$ to $x\mapsto R_xP^{1/2}h$. The map and its adjoint have the same norm.

## 2. The alternating sector

Use $F(x,y)\in H_{x+y}$, where $x+y$ in a subscript means $t(x)+t(y)$. All repeated integrals use product measure. Write

$$
E F(x)=\int F(x,y)\,d\nu(y),\quad
F^\top(x,y)=F(y,x),\quad
DF=\int EF(x)\,d\nu(x).
$$

With bounded self-adjoint endpoint prices $P_x\le P$ and bounded positive semidefinite penalty $C$, consider

$$
\mathcal S(F)=
\iint\langle F,J_{x+y}F\rangle
+\int\left(\langle EF,P_x EF\rangle+
\langle EF^\top,P_x EF^\top\rangle\right)
-\langle DF,CDF\rangle.
$$

**Proposition.** Under (1), $\mathcal S(F)\le\lambda\|F\|^2$ whenever $F^\top=-F$. The same conclusion holds if the joint interior constraints are strengthened so that the inverse $R_{xy}$ at a pair of endpoints is at most both $R_x$ and $R_y$, provided the joint model still respects endpoint exchange and the one-parameter family $R_z$ is ordered as above.

**Proof.** The double integral vanishes, and both endpoint terms together are bounded by $2\int\|P^{1/2}EF(x)\|^2$. In the norm squared $\iint\langle F,B_{x+y}F\rangle$, the adjoint of $\sqrt 2 P^{1/2}E$ on alternating profiles sends $u$ to

$$
2^{-1/2} R_{x+y}(v(x)-v(y)),\qquad v(x)=P^{1/2}u(x).
$$

Its squared norm is bounded by

$$
\frac12\iint\langle v(x)-v(y),R_{\max(x,y)}(v(x)-v(y))\rangle
\le\int\langle v(x),L_0 v(x)\rangle\le\|u\|^2 .
$$

For the middle inequality, the diagonal terms are bounded using $R_{\max(x,y)}\le R_y$. The subtracted cross term is nonnegative. In fact $R_{\max(x,y)}$ is a positive semidefinite kernel. On any finite list of sizes $s_1<\cdots<s_n$ it is a sum of kernels
$\mathbf1_{x\le s_j}\mathbf1_{y\le s_j}(R_{s_j}-R_{s_{j+1}})$, with the final successor operator set to zero. For the integral, draw independent samples from normalized $\nu$ and take the expectation of the finite quadratic form divided by the square of the sample size. The diagonal contribution tends to zero by boundedness and square integrability. This proves the inequality.

The two sectors $F_\pm=(F\pm F^\top)/2$ are orthogonal both for the ordinary norm and for the polarized score, by exchange invariance. Consequently any strict improvement on $\lambda$ has a symmetric component giving a strict improvement alone. The proposition does not imply the same obstruction for *all* profiles satisfying $DF=0$.

## 3. Exact symmetric test with the full penalty

Assume for this test that $P_x\ge0$ and $C$ is boundedly invertible and positive. Put $v(x)=P_x^{1/2}u(x)$ and

$$
L_x=\int R_{x+y}\,d\nu(y),\qquad A=\int L_x\,d\nu(x),
\qquad h=\int L_x v(x)\,d\nu(x).
$$

Then $\mathcal S(F)\le\lambda\|F\|^2$ for every symmetric $F$ **if and only if**, for every one-coordinate test $u\in L^2(X;H)$,

$$
\begin{aligned}
\mathcal D(u)={}&\int\langle v(x), L_x v(x)\rangle
 +\iint \langle v(x),R_{x+y}v(y)\rangle\\
 &-2\langle h,(A+C^{-1})^{-1}h\rangle\le\|u\|^2 .
\end{aligned}
\tag{2}
$$

Here “one-coordinate” refers to the endpoints. The values of $u$ still belong to the interior space. An example of $C$ is multiplication by $2/(1/2-T)^2$ for interior total $T\le S<1/2$. Signed endpoint prices can be replaced by their positive parts for an upper test only. Such a relaxation cannot certify a successful trial for the signed score.

To prove (2), let $q(x,y)=(v(x)+v(y))/\sqrt2$. The metric on symmetric profiles is the form

$$
\mathcal B(F)=\iint\langle F,B_{x+y}F\rangle+\langle DF,CDF\rangle.
$$

The squared adjoint norm at $u$ of $F\mapsto\sqrt2 P_x^{1/2} EF(x)$ is the maximum of $2\iint\langle q,F\rangle-\mathcal B(F)$. Complete the square to get the maximizer

$$
F_u(x,y)=R_{x+y}(q(x,y)-d),\qquad
d=\sqrt2(A+C^{-1})^{-1}h .
$$

Indeed $CDF_u=d$ and the projected normal equation holds on every active fibre. The value is $\iint\langle q,F_u\rangle=\mathcal B(F_u)=\mathcal D(u)$. Taking norms proves (2). A violation gives a profile with

$$
\mathcal S(F_u)-\lambda\|F_u\|^2
\ \ge\ \mathcal D(u)^2/\|u\|^2-\mathcal D(u)>0
$$

by Cauchy–Schwarz. To impose $DF=0$ instead, omit $C^{-1}$ whenever $Ad=\sqrt2 h$ can be solved. The same normal equation then holds against every zero-integral variation. In the scalar case with $A>0$ this gives the exact constrained test.

## 4. When the second endpoint helps

Consider the scalar case $H=\mathbb R$, Lebesgue measure on $[0,b]$, $P_x=P=1$, and $R_t$ a bounded nonnegative decreasing function supported in $[0,b]$ with $\int_0^b R_t\,dt=1$. Assume it is bounded away from zero on its active interval. Set $J_t=\lambda-1/R_t$ there. The one-endpoint optimum is exactly $\lambda$, by (1) with equality at $f=R$. Set $C=\gamma>0$, allowing $\gamma=\infty$ to mean the constraint $DF=0$.

**Sufficient condition for strict improvement.** Write $R_{0+}$ for the right limit at zero. If

$$
R_{0+}\left(\int_0^b t R_t\,dt+1/\gamma\right)>2,
\tag{3}
$$

then a symmetric two-endpoint profile beats $\lambda$.

Indeed $L_x=1-\int_0^x R_t\,dt$, $A=\int_0^b tR_t\,dt$. Test (2) with $u_\epsilon(x)=1/(x+\epsilon)$. Write $Z_\epsilon=\int u_\epsilon=\log(1+b/\epsilon)$. The diagonal deficit $\int(1-L_x)u_\epsilon(x)^2dx$ is at most $R_{0+}Z_\epsilon$. The probability measures $u_\epsilon\,dx/Z_\epsilon$ concentrate at zero, so $h/Z_\epsilon\to1$ and the cross term divided by $Z_\epsilon^2$ tends to $R_{0+}$. Thus $(\mathcal D(u_\epsilon)-\|u_\epsilon\|^2)/Z_\epsilon^2\to R_{0+}-2/(A+1/\gamma)$. This is positive under (3).

There is a stronger sufficient test. Put $q_0=1/\gamma$, and replace the test by $u_\epsilon+\alpha Z_\epsilon$ for a real constant $\alpha$. The extra limiting contribution is

$$
\frac{2(q_0-A)}{A+q_0}\alpha
-\left(b-\frac{2Aq_0}{A+q_0}\right)\alpha^2 .
$$

Indeed the two terms in (2) before the penalty together change by $4\alpha Z_\epsilon h +2A\alpha^2 Z_\epsilon^2$, and $h$ changes to $h+A\alpha Z_\epsilon$. Since $2A\le b$ by monotonicity of $R$, the quadratic coefficient is strictly negative. Maximizing gives the improved sufficient condition

$$
R_{0+}-\frac{2}{A+q_0}
+\frac{(q_0-A)^2}{(A+q_0)\big(b(A+q_0)-2Aq_0\big)}>0 .
\tag{4}
$$

In particular for zero double integral the condition is $R_{0+}+1/b>2/A$.

**Sharp check at a single scale.** When $R_t=\mathbf1_{t\le b}/b$, the left side of (4) is $2(q_0-b)/b^2$. Hence $\gamma b<1$ suffices. Conversely extend any profile by zero to $[0,b]^2$. Split it orthogonally into its mean, the two centered single-variable components and the remainder with both erasures zero. This gives

$$
\|EF\|^2+\|EF^\top\|^2\le b\|F\|^2+b^{-1}|DF|^2 .
$$

Here $B_t=b$ throughout the active triangle, so $\gamma b\ge1$ rules out an improvement. The threshold is exact despite the triangular support restriction.

## 5. A rational zero-integral witness at two scales

Set $\lambda=1$, $a=1/256$, $b=1/4$ and

$$
R_t=64\,\mathbf1_{t\le a}+3\,\mathbf1_{t\le b}.
$$

The integral is 1. Both values of $J_t=1-1/R_t$ on the support are nonnegative, and the interior score is nonincreasing. Here $A=193/2048$ and $R_{0+}=67$, so even (3) holds with $\gamma=\infty$.

For an explicit witness put $c=a/2$ and let $u$ be constant with integral 1 on each of $(c/2^{j+1},c/2^j]$ for $j=0,1,2,3$, and zero elsewhere. Set

$$
m=\frac{\int L_x u(x)\,dx}{A},\qquad
F(x,y)=R_{x+y}(u(x)+u(y)-2m).
$$

Then $DF=0$ exactly. [The rational check](schur.py) gives

$$
\frac{\mathcal S(F)}{\|F\|^2}-1
=\frac{5681000271968591}{3384502037761228800}
>0.0016785 .
$$

For verification, write $U(t)=\int_0^{\max(0,t)}u(y)\,dy$. For each power $p=1,2$ put $h_p=67^p-3^p$, $k_p=3^p$,

$$
s_p(x)=h_p(a-x)_++k_p(b-x)_+,\qquad
z_p(x)=h_p U(a-x)+k_p U(b-x).
$$

The row integral $EF(x)$ equals $s_1(x)(u(x)-2m)+z_1(x)$. With $v=u-2m$ one has

$$
\iint R_{x+y}^p\big(u(x)+u(y)-2m\big)^2\,dx\,dy
=\int\left[s_p(x)(v(x)^2+u(x)^2)+2v(x)z_p(x)\right]\,dx.
$$

The identity follows by interchanging $x,y$ in the $u(y)^2$ term. These integrals for $p=1,2$ give respectively the interior deficit and the mass. Splitting at the endpoints of the steps and their reflections about $a/2$ and $b/2$ gives linear integrands for the two integrals and a quadratic integrand for the squared row integral. The checker uses one-sided polynomial values on each piece.

The example disproves the proposed general deduction from zero double integral to the one-endpoint bound. Its two-scale interior operator is chosen synthetically. Applying (2) to an actual sieve would require the interior operators, their inverses on the active fibres and a separate verification of the arithmetic comparison and every deletion cost for the resulting weight.
