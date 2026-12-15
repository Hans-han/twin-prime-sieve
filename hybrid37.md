# An upper bound on the probability of two endpoint primes

**Hans Han · Research draft · 15 December 2026**

> The [fourth-gate calculation](gatemass37.md) updates the symmetric bound to 1.2496112% and also supplies a separate 1.278146% bound without imported mass caps. The table below isolates the effect of mixing the two estimates.

Use the actual arithmetic probability law proportional to the square of the upper-gated sieve on [Li's 37 shifts, §§2–3](https://hexagonmath.org/pdf/2612.01881v1#page=4). Consider the endpoint pair at shifts 0 and 168. For each of the following two laws, the displayed bound is on the upper limit of the probability that both endpoints are prime.

| Weight before squaring | Bound on the pair charge | Bound on the probability |
|---|---:|---:|
| Original upper-gated profile | 0.012498873 | 1.249945% |
| Same profile times the bounded [endpoint multiplier](bands37.md) labelled **gated** | 0.008334168 | 0.943386% |

The bounds are strict, subject to the four numerical upper-gate mass caps in [the component ledger](li_margin.md). The arithmetic argument below uses the classical Bombieri–Vinogradov theorem. It does not require Li's single-site lower bound. Changing auxiliary prices for that lower bound leaves these probabilities unchanged.

For the first profile the triangular charge exceeds 0.013492 in the same units. Thus the new charge saves over **7.36%** against that particular majorant. The actual probability is unknown. The second row uses a different probability law. Both upper bounds remain too high for the available single-site surpluses to give a gap of 166.

## 1. Statement and normalization

Write $a,b$ for the endpoint slots, $\Pi_i$ for the prime indicator at $n+h_i$ and $c=0.1499$. The physical measure $\lambda_r$ is the law of a Poisson process of lengths $u$ with intensity $du/u$ on $(0,r]$, multiplied by $e^\gamma r$. Each point contributes its length to the total. Use $h=1/5000$, $D=37h^{37}$, support $\sum_i \lfloor t_i/h\rfloor\le1421$ in the slot totals $t_i$, and fragment cap $c$. Thus the full length is at most $S=0.2916$. Write $V$ for either of the two bounded profiles, $I(V)=\|V\|^2/D$ and $g=E_{ab}V$ for integration of the two endpoint configurations in $\lambda_c^{\otimes2}$. For the 35 retained configurations $z$, write $T$ for their total length.

Use Li's wheel $W$ containing the primes up to $\log\log\log x$ and all prime factors of nonzero shift differences. Restrict every sum over $n$ to $[x,2x-168]$ and the chosen class modulo $W$ avoiding zero at all shifts. Set
$$
 B=\frac{\varphi(W)}W\log x,\qquad M=\frac{x}{W}B^{-37},\qquad
 H_i(n,d)=\prod_{p\mid d}\frac{1-p\,\mathbf1_{p\mid n+h_i}}{p-1}.
$$
A root tuple has squarefree product coprime to $W$. Evaluate profiles on its prime factors with lengths $\log_x p$, extending them by zero beyond the prescribed support. Use the normalization
$$
 A(n)=B^{-37}\sum_{\mathbf d}V(\mathbf d)\prod_i H_i(n,d_i).
$$
A common rescaling from Li's $B_R$ cancels in the probability. We will show $\sum_n A(n)^2/(MD)\to I(V)$ and, for every **fixed** $0<q\le1$,
$$
 \limsup_{x\to\infty}\frac{\sum_n\Pi_a\Pi_b A(n)^2}{MD}
 \le C_q(V)=\frac1D\int k_q(T)|g(z)|^2\,d\lambda_c^{\otimes35}(z),
 \qquad
 k_q(T)=\frac1{q(1/2-T)^2/2+(1-q)(1/4-T)_+}.
$$
Use the integrand only for $T\le S$. Dividing by $I(V)>0$ bounds the probability. At $q=1$ this recovers the triangular expression of [the earlier comparison](profile37.md). For related constructions see [Kapila §8.1](https://hexagonmath.org/pdf/2610.00419v2#page=18) and [Allahyar and Yianni §6.2](https://hexagonmath.org/pdf/2612.00427v2#page=25).

## 2. Two exact extensions at finite $x$

Fix $S<\beta<1/2$ and $0<\alpha<1/4$. Retain 35 roots $s$ with product $m$, total $T=\log_x m\le S$ and fragment cap $c$. Write $H_s$ for their product of local factors. Let $\mathcal D_j(s;t)$ consist of $j$ additional roots with product at most $x^{t-T}$, such that the entire tuple still has squarefree product coprime to $W$. The additional roots have **no fragment cap**. Define
$$
 L_x(s)=B^{-2}\!\!\sum_{(u,v)\in\mathcal D_2(s;\beta)}\frac1{\varphi(uv)},\qquad
 R_x(s)=B^{-1}\!\!\sum_{v\in\mathcal D_1(s;\alpha)}\frac1{\varphi(v)},\qquad
 g_x(s)=B^{-2}\!\!\sum_{(u,v)\in\mathcal D_2(s;\beta)}\frac{V(u,v,s)}{\varphi(uv)}.
$$
Write $J_x=qL_x+(1-q)R_x$ and $f_x=g_x/J_x$, set to zero if $J_x=0$. Since $|g_x|\le\|V\|_\infty L_x$, these coefficients are uniformly bounded for fixed $q$. Form
$$
 U=B^{-37}\sum_s H_s\,q f_x(s)
   \sum_{(u,v)\in\mathcal D_2(s;\beta)} H_a(n,u)H_b(n,v),\qquad
 Y=B^{-36}\sum_s H_s\,(1-q) f_x(s)
   \sum_{v\in\mathcal D_1(s;\alpha)} H_b(n,v).
$$
On a prime pair all endpoint factors reduce to reciprocal totients, so $U+Y=A$ exactly. Weighted Cauchy–Schwarz gives pointwise
$$
 \Pi_a\Pi_b A^2\le U^2/q+\Pi_aY^2/(1-q).
$$
Omit the second term at $q=1$. This choice of $q$ must be common to every retained root since we square after summation. Applying the next section to each term and collecting the inserted roots yields
$$
 \frac{\sum_n\Pi_a\Pi_b A^2}{MD}
 \le \frac{B^{-35}}D\sum_s\frac{g_x(s)^2}{J_x(s)\varphi(m)}+o(1).
$$
The reciprocal of the weighted sum of volumes arises from allocating the trace before taking squares.

## 3. The two diagonal estimates

For $k=37$ put $P=1$ and take $t<1/2$. For $k=36$ omit slot $a$, put $P=\Pi_a$ and take $t<1/4$. For arbitrary uniformly bounded real coefficients $c_{\mathbf d}$ on root tuples with product $m_{\mathbf d}\le x^t$,
$$
 \frac1M\sum_n P\left(B^{-k}\sum_{\mathbf d}c_{\mathbf d}\prod_i H_i(n,d_i)\right)^2
 =B^{-k}\sum_{\mathbf d}\frac{c_{\mathbf d}^2}{\varphi(m_{\mathbf d})}+o(1).
$$

To verify distribution errors, expand the two root products prime by prime as constants and congruence indicators. At a prime occurring in the union the constant is $O(1/p)$, and each indicator coefficient is $O(1)$. Different shifts have distinct residues outside $W$. Fixing the squarefree product $d$ of the primes with an active indicator, the sum of absolute coefficients over root pairs and residue choices is at most
$$
 O\left(K^{\omega(d)}\prod_{p\le x^t}(1+K/p)\right)\ll K^{\omega(d)}(\log x)^{O(1)}
$$
for a fixed $K$. Here $d\le x^{2t}$ and the product bounds inactive prime choices. The wheel adds the single prescribed residue modulo $W$. Ordinary counting has $O(1)$ error per class, giving total error at most $x^{2t+o(1)}$ before normalization.

For prime counting every class of $n+h_a$ is reduced. Use the maximum error $E(Wd)$ in the prime count in the shifted interval from the corresponding logarithmic integral divided by $\varphi(Wd)$. Since $W\le\log x$ eventually and $2t<1/2$, Bombieri–Vinogradov gives $\sum_{d\le x^{2t}}E(Wd)\ll_A x/(\log x)^A$ for every fixed $A$. One may take the coefficient supported at 1 in [Wu, Lemma 2.3](https://arxiv.org/pdf/0705.1652#page=6). The trivial estimate $E(Wd)\ll x\log x/d$ and an Euler product give $\sum K^{2\omega(d)}E(Wd)\ll x(\log x)^{O(1)}$. Cauchy–Schwarz absorbs the divisor weight at a cost of fixed log powers. In both cases the total errors vanish after normalization.

In the main terms take local uniform means over all residues in the ordinary case, or over residues with $n+h_a$ a unit in the prime case. The ordinary means of a single factor, a square, and factors from two distinct shifts at the same prime are respectively $0,1/(p-1),-1/(p-1)^2$. Removing the residue at $a$ changes each mean by $O(p^{-2})$ since all retained factors there equal $1/(p-1)$. Keeping only matching local slots on both sides with moment $1/(p-1)$ costs, before the global count factor, at most
$$
 O\left(\sum_{p\nmid W}p^{-2}\right)
 \prod_{\substack{p\le x^t\\p\nmid W}}\left(1+\frac{k}{p-1}+O_k(p^{-2})\right)=o(B^k).
$$
This follows by selecting one discarded local term and summing the remaining choices absolutely. The least prime outside $W$ tends to infinity and Mertens' product theorem gives the product bound. The global factors are asymptotic to $x/W$ and $x/(WB)$, respectively. Substitution proves the formula, including the denominator asymptotic by taking $k=37$ and $c_{\mathbf d}=V(\mathbf d)$.

## 4. Passage to physical measures

For one squarefree root on primes $p\le x^r$ outside $W$, the measure $B^{-1}/\varphi(d)$ has total mass tending to $e^\gamma r$ by Mertens' product theorem. After normalization the prime choices are independent with probabilities $1/p$. On fixed intervals of positive lengths the prime harmonic sums converge to the integrals of $du/u$ and the sum of squared probabilities tends to zero. The expected total length from lengths below $\varepsilon$ is $O(\varepsilon)+o(1)$. This gives the stated Poisson limit, including the totals and the marked lengths used in the gates. Across any fixed number of roots the mass of collisions is $O(\sum_{p\nmid W}p^{-2})=o(1)$.

The total length under $\lambda_r$ has density 1 up to $r$. Indeed the transform
$$
 L(z)=e^\gamma r\exp\left(\int_0^r(e^{-zu}-1)\frac{du}{u}\right)
$$
satisfies $-L'(z)=L(z)\int_0^r e^{-zu}du$ and $zL(z)\to1$ as $z\to+\infty$. There is no atom at zero. Thus its density satisfies $t f(t)=\int_{\max(0,t-r)}^t f(s)\,ds$ almost everywhere, making it constant up to $r$ with the stated normalization. This also gives $1-\log(t/r)$ for $r<t\le2r$.

Apply the joint convergence with cap $c$ on the retained slots and cap $\beta$ or $\alpha$ on the extra slots, as the length constraints already force these latter caps. In the retained harmonic measure the limits of $L_x,R_x,g_x$ are $(\beta-T)^2/2,(\alpha-T)_+,g(z)$ respectively. For precision, any fixed mixed moment of these three bounded functions converges by introducing one set of inserted roots per factor. Cross-copy collisions cost $o(1)$. All defining boundaries have limiting measure zero, since totals have densities and the sums of marks above a fixed positive threshold can have an atom only at zero. This proves convergence for continuous functions on the common compact range by polynomial approximation. The quotient $g_x^2/J_x$ extends continuously by zero on that range at $J_x=0$ because $|g_x|\le\|V\|_\infty J_x/q$. Finally send $\beta\uparrow1/2$ and $\alpha\uparrow1/4$ after the limit in $x$. The triangle term keeps the denominator bounded away from zero for $T\le S$.

## 5. Numerical enclosures

Write $V=G w$ and $H=F w$ in the notation of [the band calculation](bands37.md), with $w=1$ or its bounded trial. Let $A_0=0.000046189832$ be the sum of the four upper mass caps. Then $I(V)\ge I(H)-A_0$. Also $|E_{ab}(V-H)|\le E_{ab}|F-G|$. For a symmetric function of $d$ slots supported on the same index simplex, [the weighted insertion bound](li_margin.md) with parameter $d$ bounds each one-slot squared erasure norm by the squared norm times
$$
 h\big(1422+(d-1)/2\big)\frac{\log d}{d-1}.
$$
The first erasure preserves symmetry in the remaining slots and the support condition. Applying this twice to $|F-G|$ with $d=37,36$ gives $\|E_{ab}(V-H)\|/\sqrt D\le e=0.000198321$.

Choose $q=107/250$ and define $u_j=D^{-1}\int k_q(T)^j |E_{ab}H|^2$. Expanding the square and applying Cauchy–Schwarz gives
$$
 u_1-2e\sqrt{u_2}\le C_q(V)\le u_1+2e\sqrt{u_2}+\frac{2e^2}{q(1/2-S)^2}.
$$

In a retained index cell the ungated trace is constant. The residual lengths in units of $h$ are independently dominated by unit uniforms because the density is nonincreasing. For the increasing prices $k_q,k_q^2$, [the verifier](hybrid37.py) uses the exact distribution of the sum of 35 uniforms, rounding the sum up to the next multiple of $1/40$. It rounds the unit price upward on a $10^{-26}$ mesh before forming the square. For the lower bound on the triangular charge take $q=1$. At least 34 retained cells have uniform offsets since $2\cdot749>1421$. Jensen's inequality for the increasing convex triangular price gives a lower estimate for $u_1$ by using $(y+17)h$ when the retained indices sum to $y$. The preceding upper calculation still applies to $u_2$.

The contractions use [the pinned symmetric input and integer intervals](profile37.md) and [the bounded trial and interval matrices](bands37.md). The verifier prints decimal summaries. The [tests](test_hybrid37.py) compare the bounds using rational arithmetic and check the convolution against direct summation.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 hybrid37.py /tmp/prime37-input.json /tmp/bands37
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_hybrid37
~~~
