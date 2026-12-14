# One marked factor in the modulus

This note gives the analytic step behind $\widehat U,\widehat V$ in [the main argument](argument.md). It is a derivation from a Type II estimate. The exponent below is **not** a claim of distribution to all moduli of the stated size. The special convolution structure is essential.

## 1. Distribution lemma

Use two input papers.

- [A. Pascadi, *On the exponents of distribution of primes and smooth numbers*](https://arxiv.org/pdf/2505.00653), Definition 4.3, Proposition 4.4 and the reductions in the proof of Proposition 4.5 and Theorem 1.3(i). The exponent function also occurs in (5.7).
- [J. Maynard, *Primes in arithmetic progressions to large moduli II*](https://arxiv.org/pdf/2006.07088), arXiv numbering, Proposition 5.2, Lemmas 5.3–5.4 and the proof of Theorem 1.1 on pp. 7–8. These numbers differ from those in the published memoir.

For $1/7\le t\le0.26$, let

$$
\theta(t)=\min\left(\frac{1+t}{2},1-\frac{3t}{2}\right),\qquad
h=\theta(t)-\eta,\quad 0<\eta<0.001 .
$$

Let $\xi$ be 1-bounded and supported on positive integers up to $x^t$. Let $\lambda$ be well-factorable of level $L=x^{h-t}$ and order one, in the following precise sense. For every $L=L_1L_3$, $L_i\ge1$, one has $\lambda=\gamma*\nu$ with 1-bounded factors supported up to $L_1,L_3$. The factors can depend on the split. For each fixed $A>0$,

$$
\sum_{q\ {\rm odd}}(\lambda*\xi)(q)
\left(\pi(x;q,-2)-\frac{\operatorname{li}(x)}{\varphi(q)}\right)
\ll_{A,\eta} x(\log x)^{-A}. \tag{1}
$$

Only the odd support matters. In every split one can restrict the three sequences to odd arguments. Real or complex coefficients are harmless. In particular the bounds below are uniform in the actual coefficients.

## 2. The choice of factors

Work first on a block $y<m\le 2y$ with $x/(\log x)^B\le y\le x$, for fixed $B$. In the Type II reduction let $y^{2\delta}\le N\le y^{0.34}$, where $0<\delta<\min(10^{-4},\eta/100)$. Use the following split, with the marked factor in the second position,

$$
L_1=N/y^{2\delta},\qquad L_2=x^t,\qquad L_3=L/L_1 .
$$

This is feasible since $h-t\ge0.35-\eta>0.34$ throughout the range. In particular the longer interval beyond $t=1/4$ does not require $N$ up to $y^{3/8}$. The bound $0.34>1/3$ suffices for the Heath–Brown decomposition below. Split each variable into dyadic ranges $q_i\in(Q_i,2Q_i]$ with $Q_i=1/2,1,2,4,\ldots$ and $Q_i\le L_i$, using zero coefficients past $L_i$. In the notation of [Pascadi, (4.15)](https://arxiv.org/pdf/2505.00653#page=20) one has

$$
\begin{aligned}
Q_1 &\le N/y^\delta,\\
N^2 Q_2 Q_3^2 &\le y^{4\delta} x^{2h-t}
\le y^{4\delta}x^{1-2\eta}\le y^{1-15\delta},\\
N^2 Q_2^5 Q_3^2 &\le y^{4\delta}x^{2h+3t}
\le y^{4\delta}x^{2-2\eta}\le y^{2-40\delta}.
\end{aligned}
$$

The last inequalities hold for sufficiently large $x$ since $x/y$ is at most polylogarithmic. With the other hypotheses verified below, Proposition 4.4 at scale $y$ applies to these three factors. In this application the two factors from $\lambda$ can be chosen afresh for each dyadic $N$. No assertion that $\lambda*\xi$ is triply well-factorable is needed.

## 3. Reduction to Type II and the remaining ranges

Write $W(q)=(\lambda*\xi)(q)$, so $|W(q)|\le\tau(q)$ and $q\le x^{5/8}$. We bound the average with discrepancy

$$
\Delta_q(m)=\mathbf 1_{m\equiv-2\bmod q}
       -\mathbf 1_{(m,q)=1}/\varphi(q)
$$

on any subinterval of the block. We record the details to specify which parts of the cited reduction are unchanged. In particular, the range of $N$ used here is shorter than in Pascadi's Proposition 4.5.

**Elementary losses.** For $m\asymp y$,

$$
\sum_{q\ {\rm odd}} |W(q)\Delta_q(m)|
\ll \tau(m+2)^2+(\log x)^{O(1)}.
$$

This follows from the divisor sum over $m+2$ and $\sum_{q\le x}\tau(q)^j/\varphi(q)\ll_j(\log x)^{O_j(1)}$. Fixed moments of the divisor function sum to $O_j(y\log^{O_j(1)}y)$ on $[1,2y+2]$, for instance by comparison with a fixed higher divisor function. Consequently coefficients bounded by a fixed divisor power times a log power can be cut off at a sufficiently large log power, at a loss $O_A(y\log^{-A}y)$ by Cauchy–Schwarz and the moment bounds. This also works for the modulus weight in an absolute-value estimate. For that case use $\tau(q)\mathbf1_{\tau(q)>\log^C y}\le \tau(q)^2/\log^C y$ and the same calculation. Constants in all log cutoffs may depend on the required saving.

**Decomposition.** Set $z_0=y^{1/(\log\log y)^3}$. On the block estimate the von Mangoldt sum with $P^-(m)\ge z_0$. Prime powers with exponent at least two cost $O(y^{1/2+o(1)})$ by the preceding bound. Use Maynard's Lemma 5.3 with $k=3$. There are at most three Möbius factors with individual size at most $(2y)^{1/3}$ and at most three free integer factors, one carrying a logarithm. Each variable is $z_0$-rough. Each term has a product interval restriction. Work dyadically, splitting at endpoints when needed, and let size denote the lower endpoint of a dyadic range. Fixed powers of $\log y$ from these operations are absorbed in the final saving.

**A factor of intermediate size.** If any size lies in $[y^{2\delta},y^{0.34}]$, use it for $N$ and group the rest into a factor of size $M$ with $MN\asymp y$. The $N$ sequence is 1-bounded after dividing a possible log weight by $O(\log y)$, with rough support and the Siegel–Walfisz condition of Pascadi's Definition 4.3. A verification follows in Section 4. Split the grouped product into a bounded number of dyadic ranges. The other sequence is divisor-bounded up to a log power. Cut it off and normalize as above. To separate the product interval, divide the two ranges into multiplicative cells of ratio $1+(\log y)^{-C}$. Boundary cells give products in at most two intervals of length $O(y(\log y)^{-C})$. Their contribution is $O(y(\log y)^{O(1)-C/2})$ by the elementary bound and Cauchy–Schwarz, counting at most a divisor power of representations of each product. Take $C$ sufficiently large. The remaining cells have independent restrictions. Proposition 4.4 now bounds each sum with arbitrary log saving by Section 2. This proves the required estimate in this branch.

**No factor of intermediate size.** Every Möbius factor is small. There are either one or two free variables of size greater than $y^{0.34}$, since $3(0.34)>1$ and the product is of order $y$.

- With one large variable its size is $\gg y^{1-10\delta}$. Fix the remaining product $m'$ and the odd modulus $q$. If $(m',q)>1$ both terms vanish. Otherwise apply Maynard's Lemma 5.4 in the reduced class $-2\overline{m'}\bmod q$, subtracting the two endpoints and using partial summation for a logarithm. If the main term is written over all rough integers as in Lemma 5.4, restricting to those coprime to $q$ costs $O(T\log(2q)/(z_0\varphi(q)))$ on scale $T$, since each prime divisor removed is at least $z_0$. The variable is much larger than $qy^\delta$. The error for a range of scale $T$ is $O_A(T/(q\log^A y))$. Summation over the other variables and moduli costs only log powers in addition to the total scale $y$.
- With two large variables the remaining product has scale $M\ll y^{8\delta}$. Maynard's Proposition 5.2 applies to their rough integer sums, including a logarithm on either one. The residue $-2$ is allowed because the underlying congruence estimate in his Lemma 7.1 is uniform in the reduced class. Both exceed $y^{3\delta}$ and the moduli satisfy $x^{5/8}\le(y/M)^{2/3-3\delta}$ for large $y$. This is an absolute sum over moduli, so the log truncation of $W$ above suffices. For full dyadic ranges the product interval is exactly the restriction in that proposition. The large free factors can be taken on full dyadic ranges since the product interval already bounds them.

Subintervals on the grouped product $m'$ are absorbed in its coefficients. This covers every branch. Partial summation removes the logarithm from the primes. Sum the blocks down to $x/(\log x)^B$, taking $B$ sufficiently large. The smaller arguments are negligible by the elementary divisor bound summed up to that cutoff. Replacing the coprime prime count by $\pi(x)$ costs at most the number of primes dividing each $q$ before division by $\varphi(q)$. The prime number theorem with log savings allows the final replacement by $\operatorname{li}(x)$. This proves (1).

## 4. Siegel–Walfisz check for the intermediate factor

For $n\asymp N$, the possible sequences are the rough indicator, that indicator times $\mu(n)$, or the indicator times a normalized logarithm. The assertion is uniform for intervals inside the dyadic range. Write $P^+(1)=1$ and $P^-(1)=+\infty$. With $s(n)=\mathbf1_{P^+(n)<z_0}$, the two basic identities are

$$
\mathbf1_{P^-(n)\ge z_0}=(1*(\mu s))(n),\qquad
\mu(n)\mathbf1_{P^-(n)\ge z_0}=(\mu*s)(n).
$$

For a smooth convolution variable $k>\sqrt N$, Rankin's bound gives

$$
\sum_{k>\sqrt N}\frac{s(k)}k
\le e^{-\log N/(2\log z_0)}
\prod_{p<z_0}(1-p^{-1+1/\log z_0})^{-1}
\ll_C(\log y)^{-C}
$$

for every fixed $C$, by Mertens' estimate and $N\ge y^{2\delta}$. When $k\le\sqrt N$, for a reduced residue only $(k,q)=1$ contributes. Apply elementary progression counting or the classical Siegel–Walfisz bound for $\mu$ on the remaining interval, then sum over $k$ with $\sum 1/k\ll\log N$. For the Möbius bound one can equivalently use Davenport's uniform exponential sum estimate and finite Fourier inversion as in [the parity note](parity.md). These estimates give the discrepancy with the reduced-class mean. An auxiliary condition $(n,d)=1$ in Definition 4.3 costs $O(\tau(d)N/z_0)$ by removing multiples of primes dividing $d$ of size at least $z_0$ from the original rough sequence. Partial summation handles the normalized logarithm. This verifies all intermediate-factor hypotheses.

## 5. Use in the sieve

On an exponent cell with right endpoint $t$ and marked prime indicator $\xi$, take the residual sieve level $x^{h-t}$. The sieve weights in Wu's Lemma 2.2 have order one. For their support restriction see the completely multiplicative twists in [the pair calculation](pairs.md), dropping one marked variable. Uniformity in the split factors allows the same twists in (1). For $t<1/7$ use Wu's Lemma 2.7 with total exponent $4/7-\eta$. At $1/7$ the two formulas agree. Take the fixed-margin limits as described in [the main argument](argument.md).
