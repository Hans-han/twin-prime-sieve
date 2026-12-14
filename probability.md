# A binary experiment on composites at distance two

Hans Han · 14 December 2026 · Research draft

For a composite integer $n\le x$ write $p_*(n)$ for its least prime factor. Select uniformly among composites satisfying $p_*(n)\ge z$. Call the result **high** if $p_*(n)\ge y$, where $y>z$. Compare two probabilities

$$
P_C=\Pr(\mathrm{high}),\qquad
P_H=\Pr(\mathrm{high}\mid n-2\text{ is prime}).
$$

Both are computed solely on composites. The experiment uses the same two cutoffs in both populations. The fixed-cutoff result and the moving-cutoff result are distinct. Neither proves the missing inequality for actual primes.

## 1. Fixed exponents

Take $z=x^{0.070}$ and $y=x^{1/8}$. With $X=2C_2x/\log^2 x$ as in [the original argument](argument.md), we obtain

$$
\boxed{\liminf P_H\le 0.558
\quad\Longrightarrow\quad
\limsup \pi_2^*(x)/X\ge0.01017.}
$$

The control probability tends to a number between $0.497329523494$ and $0.497329523495$. Thus the test tolerates slightly more than six percentage points of enrichment over the limiting control. A second deduction is

$$
\limsup P_H\le0.561425.
$$

If $\pi_2^*(x)=o(X)$, in particular if only finitely many twins exist, then necessarily

$$
0.55856094\le\liminf P_H\le\limsup P_H\le0.561425.
$$

These numbers bracket the hypothetical behavior under a vanishing normalized twin count. They are not error bars for finite observations.

**Proof.** Write $a=0.070$, $b=0.125$, $T=\pi_2^*(x)/X$. In the notation of the [refinement](refinement.md) let $s_i,H_i$ be the improved lower and upper constants for $R(i)/X$, for $i=a,b$. The hit counts divided by $X$ are $R(i)/X-T+o(1)$ since prime exceptions below $x^b$ are negligible. The denominator stays positive in these units because $T\le H_b+o(1)<s_a$. Hence

$$
(1-P_H)T=R(b)/X-P_H R(a)/X+o(1).
$$

As $T\ge0$, this gives $P_H\le H_b/s_a+o(1)$. If $T=o(1)$ it gives $P_H\ge s_b/H_a+o(1)$. Along a subsequence with $P_H\to p<1$ we have

$$
\liminf_{\rm subsequence} T\ge\frac{s_b-pH_a}{1-p}.
$$

The expression decreases with $p$. At $0.558$ the right side exceeds $0.01017938$. The control limit is $(B(1/b)-1)/(B(1/a)-1)$ by Buchstab's formula. The [arithmetic certificate](refined.txt) also gives an independent fallback. Without the two-tag refinement and without the marked-modulus lemma, $s_b/H_a>0.55701742$ using only [Wu, Lemmas 2.2 and 2.7](https://arxiv.org/pdf/0705.1652). In particular a lower limit at most $0.557$ would still suffice with these older inputs.

**Parity check.** In the [fixed surrogate set](parity.md) with no pairs at distance two, the hit probability tends to $f_0(1/b)/f_0(1/a)=0.55999989\ldots$ because the selected integers have even factor count. The model lies inside the interval just derived. Consequently neither element of the test is forced by equidistribution estimates alone. The term "hit" here replaces membership in the true primes by membership in that surrogate set.

## 2. Moving cutoffs and an exact asymptotic calibration

This part uses only the classical prime number theorem with logarithmic savings and the classical Bombieri–Vinogradov theorem. In particular it is independent of the proposed distribution extension in the project.

Set $L=\log\log x$, $z=\lceil x^{1/L^2}\rceil$, $y=z^2$. For $i=C,H$ let $C_i(w)$ count the composites $3\le n\le x$ with $p_*(n)\ge w$, imposing $n-2$ prime only for $i=H$. Let $B_i=C_i(z)-2C_i(y)$, the number of low outcomes minus the number of high outcomes. For every fixed $A>0$,

$$
\boxed{
 B_C=\pi(x)+O_A(x/\log^A x),\qquad
 B_H=\pi_2^*(x)+O_A(x/\log^A x).
} \tag{1}
$$

In particular $B_H\ge x/\log^k x$ infinitely often for **any one** fixed $k>2$ suffices for infinitely many twins. This allows a much smaller signal than a positive proportion of the Hardy–Littlewood scale. The errors are not bounded, so an occasional excess of just one or a bounded number of low outcomes does not suffice.

For the corresponding probabilities put $d_i=1-2P_i=B_i/C_i(z)$. We will show

$$
\boxed{
\frac{1-2P_H}{1-2P_C}
=\frac{\pi_2^*(x)}{X}+o(1).
} \tag{2}
$$

Thus either of the following statements would be sufficient.

- If $P_H\le P_C$ along an unbounded sequence then $\limsup\pi_2^*/X\ge1$.
- If $P_H\le \frac14+\frac12P_C$ along an unbounded sequence then $\limsup\pi_2^*/X\ge1/2$.

The sign of the comparison along an unbounded sequence is open in this argument. Under finitely many twin pairs $P_H$ must agree with $1/2$ to within every negative power of $\log x$, while $P_C$ has a deficit of order $1/L^2$. In particular, convergence of $P_H$ to $1/2$ by itself provides no evidence in either direction.

### 2.1 Proof with growing cutoffs

Add back primes for now. Let $R_i(w)$ count the same samples before imposing compositeness. For $w=z$ or $z^2$ define

$$
V_C(w)=\prod_{p<w}(1-1/p),\qquad
V_H(w)=\prod_{2<p<w}(1-1/(p-1)).
$$

Uniformly for these cutoffs, for each fixed $A$,

$$
R_C(w)=xV_C(w)+O_A(x/\log^A x),\qquad
R_H(w)=\operatorname{li}(x)V_H(w)+O_A(x/\log^A x). \tag{3}
$$

Here are the estimates in detail. In the hit sample write $n=p+2$ with $p$ odd prime. The omitted $p=2$ costs at most one. For an odd squarefree divisor $d$ composed of primes below $w$, the forbidden simultaneous divisibility corresponds to the reduced residue $p\equiv-2\bmod d$. Truncate inclusion-exclusion above and below at consecutive orders $k=\lceil c_A L\rceil$ and $k+1$. Every modulus is at most $w^{k+1}=x^{o(1)}$, and occurs at most once per truncation. [Bombieri–Vinogradov, as stated in Maynard (1.1)](https://arxiv.org/pdf/2006.07088#page=1) supplies arbitrary log savings in total, including when evaluated at $x-2$. Changing the main term to $\operatorname{li}(x)$ is harmless. For the control case elementary rounding gives total error $O(w^{k+1})$.

For either product the sum of local exclusion probabilities is at most $L+O(1)$. The difference of the consecutive truncated main terms relative to the unsieved count is at most $(L+O(1))^{k+1}/(k+1)!$. Taking $c_A$ sufficiently large makes this $O_A(\log^{-A-2} x)$. The full product lies between the same two truncations by Bonferroni applied to independent local events. This proves (3) without assuming independence of actual primality events.

Partial summation of the prime number theorem gives $\sum_{z\le p<z^2}1/p=\log 2+O_B(\log^{-B}z)$ for every fixed $B$. Indeed the main integral is $\int_z^{z^2}dt/(t\log t)$ and the prime-counting remainder admits arbitrary log savings. The quadratic and higher terms of the logarithms and the change from $1/p$ to $1/(p-1)$ cost $O(1/z)$. Since $\log z\sim\log x/L^2$,

$$
V_i(z^2)/V_i(z)=\tfrac12+O_A(\log^{-A}x)
$$

for every $A$, after increasing $B$. Hence $R_i(z)-2R_i(z^2)$ has arbitrary log savings. Passing from $R_i(w)$ to $C_i(w)$ subtracts $\pi(x)$ or $\pi_2^*(x)$, up to $O(w+1)$ for small primes in the cutoff. Since $z^2=x^{o(1)}$, this proves (1).

### 2.2 Proof of the ratio and the common direction of bias

By Mertens' product estimate, $V_C(z)\sim e^{-\gamma}/\log z$ and $V_H(z)/V_C(z)\to 2C_2$ by the convergent Euler product. The usual sieve upper bound $\pi_2^*(x)=O(X)$ suffices here, for example by the unmarked bound in Section 1. The fractions removed from $R_i(z)$ are therefore $O(1/L^2)$. Equation (1) gives

$$
d_C\sim e^\gamma/L^2,\qquad
d_H=\frac{e^\gamma}{L^2}\left(\frac{\pi_2^*(x)}{X}+o(1)\right).
$$

These prove (2). For a more precise interpretation, fix $\epsilon>0$. Uniformly for $\epsilon\le u\le1$, the proof of (3) works at $w=z^{1/u}$ and the product ratio is $u+O_{\epsilon,A}(\log^{-A}x)$. The same subtraction now gives

$$
\frac{C_i(z^{1/u})}{C_i(z)}=
u-(1-u)d_i+O_{\epsilon,A}(\log^{-A}x).
$$

This is the distribution function of $\log z/\log p_*(n)$ on the indicated part of the unit interval. Every fixed interior cut measures the same scalar $d_i$ to this accuracy. Adding more such cuts cannot by itself recover an independent source of cancellation. No uniformity is claimed near $u=0$.

### 2.3 Finite-scale caution

The numbers in [binary.csv](binary.csv) are **exact counts** followed by floating-point ratios. The two modes are different experiments. In moving mode at $x=2^{30}$ we have $z=10$ and $z^2=100$. There are 13,349,995 hits and 5,007,198 high hits, giving a raw imbalance of 3,335,599. At small cutoffs the product ratio need not be close enough to $1/2$ to use (1) as a finite estimator. In this example the hit product ratio is approximately 0.50928 and the control ratio approximately 0.52639. Both also ignore finite sieve errors. No effective cutoff is asserted for the asymptotic theorems.

The most useful unresolved question here is whether the conditional deficit $1-2P_H$ stays above some fixed positive fraction of the control deficit infinitely often. Equation (2) shows exactly how strong that would be. The two probabilities in this question never sample a twin pair, but estimating their difference still contains the hard arithmetic information.

## 3. Testing the moving experiment on a set without pairs

In fact the [same fixed surrogate](parity.md) also passes the moving-cutoff test in the no-twin direction. Replace the condition on $n-2$ by membership in that set. Every selected $n$ is already composite. For $d\le w^{k+1}=x^{o(1)}$ odd and $x^{1/2}\le T\le x$, equation (1) of the parity note applies uniformly with, for instance, level exponent $1/2$ at scale $T$. Partial summation removes the factor $\log n$ and gives the unweighted main term $\operatorname{li}(x)/\varphi(d)$ with errors $O_A(x/(d\log^A x))$ plus $O(x^{1/2})$ per modulus for the discarded beginning. The set consists of odd numbers apart from at most a finite initial segment. Summing the errors costs at most a log factor on the first term and $x^{1/2+o(1)}$ on the second. Repeat the same truncations as in Section 2.1. There is no prime layer to subtract, so $1-2P_H=O_A(\log^{-A}x)$ for every fixed $A$. The control is unchanged. Thus the proposed comparison with a positive fraction of the control deficit really does separate this surrogate from a sequence with positive normalized upper twin count.
