# Composite sampling at distance two

**Research note · Hans Han · 14 December 2026**

We give two sufficient conditions and a bound on the first statistic. Neither small-liminf hypothesis has been proved. The calculations use standard results cited below and a [marked-modulus calculation](marked.md) based on Pascadi's Type II estimate. We give separate constants that do not use that calculation. All numerical claims concern this particular reduction. No optimality or priority claim is made.

## 1. Statements

Write $\Omega(n)$ for the number of prime factors with multiplicity and $P^-(n)$ for the least prime factor, with $P^-(1)=+\infty$. Throughout, logarithms are natural. Put

$$
C_2=\prod_{\ell>2,\ \ell\ {\rm prime}}\left(1-\frac1{(\ell-1)^2}\right),\qquad
X=\frac{2C_2x}{(\log x)^2},\qquad
\pi_2^*(x)=\#\{p\le x-2:\ p,\ p+2\ {\rm prime}\}.
$$

For each $x$ fix exponents $a,b$ as in the table and use only composite $n\le x$ with $P^-(n)\ge x^a$ and $\Omega(n)\in I$. Give $n$ weight

$$
N(n)=\sum_{x^a\le q<x^b,\ q\ {\rm prime}} v_q(n),\qquad
W=1-N/2,\qquad w=\max(W,0).
$$

The two sums defining the statistic use exactly that sample,

$$
K_{a,b,I}(x)=\frac{\log x}{2C_2}
\frac{\sum_n w(n)\mathbf1_{n-2\ {\rm prime}}}{\sum_n w(n)} .
$$

| Symbol | $a$ | $b$ | $I$ | Sufficient strict bound on the lower limit |
|---|---:|---:|---|---:|
| $K$ | 0.118 | 0.221 | 2, 3, 4 | $<1.35308061$ |
| $K_{23}$ | 0.120 | 0.257 | 2, 3 | $<1.35015128$ |

**Proposition.** Either condition in the last column gives $\limsup_{x\to\infty}\pi_2^*(x)/X>0$. More explicitly,

$$
\begin{aligned}
\liminf K\le 4/3 &\quad\Longrightarrow\quad \limsup\pi_2^*/X\ge 0.04615600,\\
\liminf K_{23}\le 27/20 &\quad\Longrightarrow\quad \limsup\pi_2^*/X\ge 0.00030438,\\
\liminf K_{23}\le 4/3 &\quad\Longrightarrow\quad \limsup\pi_2^*/X\ge 0.03383671.
\end{aligned}
$$

For the first statistic the [pair correction](pairs.md) also gives

$$
\limsup K\le 1.546083.
$$

Thus finitely many twin primes would require $1.35308061\le\liminf K\le\limsup K\le1.546083$. These inequalities are compatible. In particular, an asymptotic upper bound of $1.546083$ does not imply any of the sufficient hypotheses. Each lower limit is taken using the same rule at every scale. Mixing the two statistics would invalidate the inference.

## 2. Unshifted mass

First retain all composite layers with positive weight. Necessarily $N=0$ or 1. Since $5b>1$ and $a+4b>1$ for both choices, at most four factors are possible. With $B(v)=v\omega(v)$, the Buchstab function in this normalization, write

$$
\begin{aligned}
B(v)&=1\quad (1\le v\le2), & B'(v)&=B(v-1)/(v-1)\quad(v>2),\\
M&=B(1/b)-1+\frac12\int_a^b\frac{B((1-t)/b)}{t(1-t)}\,dt .
\end{aligned}
$$

In units $x/\log x$ the sum of weights over these composites tends to $M$. Indeed, with $\Phi(y,z)$ counting positive $z$-rough integers, the two classes are counted by $\Phi(x,x^b)$ and $\sum_{x^a\le q<x^b}\Phi(x/q,x^b)$ respectively, with weight $1/2$ for the second. Subtract the prime contribution and the unit. The main prime term in the first class is 1 and the exceptions in the second cost $O(x^b)$. Use $\Phi(y,z)\sim B(\log y/\log z)y/\log y$ on compact subintervals of $\log y/\log z>1$, followed by partial summation. One may use [Wu, Lemma 2.10](https://arxiv.org/pdf/0705.1652) in the fixed-exponent ranges here or the [simplex derivation](parity.md#5-the-continuous-layer-masses).

Write $M_j$ for the mass with exactly $j$ factors. Define the normalized sieve functions by $f_0=0,F_0=1$ on $(0,2]$ and

$$
f_0'(s)=F_0(s-1)/(s-1),\qquad F_0'(s)=f_0(s-1)/(s-1)\quad(s>2).
$$

The simplex recurrence gives $B=f_0+F_0$ on $[1,\infty)$, with even layers summing to $f_0$ and odd layers to $F_0$. Marking one prime reverses parity. Thus

$$
M_{\rm even}=M_2+M_4=f_0(1/b)+\frac12\int_a^b\frac{F_0((1-t)/b)}{t(1-t)}\,dt.
$$

For two factors with neither marked, the mass is $\frac12\int_b^{1-b}dt/[t(1-t)]$. With one mark, the mass is $\frac12\int_a^b dt/[t(1-t)]$. Consequently

$$
M_2=\frac12\log\left(\frac{(1-a)(1-b)}{ab}\right),\qquad
M_4=M_{\rm even}-M_2,\qquad M_{23}=M-M_4 .
$$

The fourth layer at the second parameter choice has positive mass, approximately $0.00542517$. It must be explicitly subtracted.

## 3. Shifted sieve bounds

Put $D=4/7$. Let $R$ count $n=p+2\le x$ with $p$ an odd prime and $P^-(n)\ge x^a$. Write $A=\frac12\sum_R N$. Use [J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*](https://arxiv.org/pdf/0705.1652), Lemmas 2.1, 2.2 and 2.7. The dimension-one local density at each odd sieve prime $\ell$ is $1/(\ell-1)$. Mertens' formula gives the product $2C_2 e^{-\gamma}/\log z$ asymptotically. The functions above are $s/(2e^\gamma)$ times the usual lower and upper linear sieve functions. At sieve limit $z=x^a$ and level $x^{D-\epsilon}$ this gives

$$
S+o(1)\le R/X\le H+o(1),\qquad
(S,H)=\frac2D(f_0,F_0)(D/a).
$$

For $A$, let $H_*(t)$ be either the constant $D$ or the function

$$
H_*(t)=
\begin{cases}
4/7 & a\le t\le 1/7,\\
(1+t)/2 & 1/7\le t\le 1/4,\\
1-3t/2 & 1/4\le t\le b .
\end{cases}
$$

Use only intervals meeting $[a,b]$. For a mark $q\mid n$ use the sieve on $(p+2)/q$. Repeated marks beyond the first occurrence of a given prime change the sum by $O(x^{1-a})$. On a small cell with right endpoint $t$ take the common residual level $x^{H_*(t)-t-\epsilon}$. This is above $x^{2a}$ with a fixed margin at both parameter choices. The remaining sieve primes are smaller than the mark. The main term before sifting is $\operatorname{li}(x)\sum_q1/(q-1)$ over the cell. The remainder has a well-factorable weight convolved with the prime indicator of the cell.

For the constant choice, $b<2/7$ implies $t<D-t-\epsilon$ for small enough $\epsilon$, so Wu's Lemmas 2.1 and 2.7 suffice. For the variable choice above $1/7$, apply [the distribution lemma](marked.md). Use cell boundaries at the breakpoints. The adjustment from $p\le x$ to $p\le x-2$ changes only $O(1)$ original terms. Any squarefree support issue in the error weights can be handled by the twists detailed in [the pair note](pairs.md). For fixed mesh and fixed positive margins first let $x$ tend to infinity, then let the error parameter in Wu's sieve tend to zero, and finally let the mesh and level loss tend to zero. The limiting measure of marked primes is $dt/t$. This proves

$$
V_*+o(1)\le A/X\le U_*+o(1),\qquad
(V_*,U_*)=\int_a^b
\frac{(f_0,F_0)((H_*(t)-t)/a)}{t(H_*(t)-t)}\,dt.
$$

Write $V,U$ for the constant choice and $\widehat V,\widehat U$ for the variable choice. In particular these are **bounds** on a marked count, with no independence assumption on the two primality tests.

## 4. The switching estimate used for nonnegative errors

For each of the weights $u$ listed below, let $\mathcal M(u)$ denote the leading mass in units $x/\log x$ over **all** rough integers, before testing $n-2$. We use

$$
\sum_R u\le \left(\tfrac72\mathcal M(u)+o(1)\right) X . \tag{2}
$$

Here $u$ is $w\mathbf1_{\Omega=4}$, $g=(N/2-1)_+$, or the nonnegative $h$ from [the pair correction](pairs.md). Upper bounds on the mass suffice. These functions are bounded, supported on products of three to eight primes at least $x^a$, and constant on factor boxes after fixing marked status and pair comparisons. The proof uses Wu's Lemmas 2.2 and 2.9 **on products of primes**, sieving the product minus two.

Discard repeated prime factors at cost $O(x^{1-a})$ in the actual counts. Count ordered prime tuples within the marked and unmarked groups and divide by their factorials. For an upper bound the tuples with repeated factors may be restored on all whole boxes with bounded nonnegative weights, at negligible cost to the ordinary mass. Discard products below $x/(\log x)^{10}$. Cover the rest by multiplicative boxes of side ratio $1+(\log x)^{-10}$ starting at the factor cutoffs, using the supremum of the weight in each box. There are polylogarithmically many boxes. Overflow at the product boundary contributes $O(x/(\log x)^{10}+1)$ by bounded multiplicity. Pair boundaries cost $o(X)$ by the integer-divisor estimate in the pair note.

Sieve at level $Q=x^{4/7-\epsilon}$, up to $Q^{1/2}$. All targeted primes exceed this limit. For odd moduli the residue of the product is 2. Wu's Lemma 2.9 has a main term with the coprimality restriction on the product. Replacing it by the unrestricted count divided by $\varphi(d)$ costs $o(X)$ after summation, since each prime factor $v\ge x^a$ contributes at most $\sum_{d\le Q,\ v\mid d}1/\varphi(d)\ll(\log x)^{O(1)}/v$. Here the sieve weights are 1-bounded. The support twists in the pair note work as well, since in a given residue class the products have bounded multiplicity.

For clarity, Lemma 2.9 is stated for dyadic boxes. Replace each short interval by a difference of prefixes, each prefix by dyadic intervals down to a factor $x^{-\kappa}$ of its original endpoint. Take $\kappa>0$ far smaller than $a$ and $\epsilon/8$. In each omitted term the total product is $O(x^{1-\kappa})$. Summing the actual and expected progression counts trivially costs $O((x^{1-\kappa}+Q)\log^{O(1)}x)$ by bounded multiplicity. For the retained dyadic boxes the product $Y$ of the lower endpoints is $\gg x^{1-8\kappa}/(\log x)^{10}$, and each exponent relative to $Y$ is bounded below by a fixed positive constant. Their sum is 1. Thus $Q\le Y^{4/7-\epsilon/2}$ for small enough $\kappa$. A well-factorable weight at a smaller level remains so at a larger level by shortening the factors of any proposed split. Lemma 2.9 with an arbitrarily large log saving handles all retained boxes. The dimension-one product and upper sieve function at argument 2 give $2/D=7/2$ in the limit. This proves (2).

## 5. Deductions

Write $Z=\sum_R w/X$. Since $w\ge W$, we have $Z\ge S-\widehat U+o(1)$. For the full sample

$$
Z=\pi_2^*(x)/X+MK(x)+o(1).
$$

The prime exceptions below $x^b$ are negligible. The mass formula and $R/X=O(1)$ give $K=O(1)$, legitimizing the additive error. For the reduced sample (2) gives

$$
\pi_2^*(x)/X\ge S-\widehat U-\tfrac72 M_4-M_{23}K_{23}(x)+o(1).
$$

Thus the respective thresholds are $(S-\widehat U)/M$ and $(S-\widehat U-7M_4/2)/M_{23}$. Take a sequence approaching the relevant lower limit. The margins in Section 1 follow from [the rational enclosures](bounds.txt). The full-sample sufficient condition uses **no switching estimate**.

For the upper bound on the full sample the elementary identity $w=W+g$ gives

$$
J=\mathcal M(g)=M+1-B(1/a)+\frac12\int_a^b\frac{B((1-t)/a)}{t(1-t)}\,dt.
$$

This follows by counting one marked factor with $x^a$-rough cofactor. The upper bound for $Z$ starts at $H-\widehat V+7J/2$. By [the two-prime correction](pairs.md), one may subtract at least $0.0089921841$ from this numerator. Dropping the nonnegative prime term and dividing by $M$ gives the stated $1.546083$ bound.

**Independent fallback.** Using the constant $D$ for marks throughout gives $(S-U)/M>1.33852180$ for the original sample. Combining the same pair correction with $H-V+7J/2$ gives $\limsup K\le1.559533$. These two figures use no part of the marked-modulus extension.

## 6. Numerical verification

Run [verify.py](verify.py) with Python 3.8 or newer. The routine [twin_cert.py](twin_cert.py) encloses $f_0,F_0$ by degree-26 polynomials on cells of width $1/16$ with integer coefficients scaled by $10^{40}$. In local coordinates $0\le u\le1$ the derivative is a delayed function divided by $r+u$, $r\ge16$. If the delayed polynomial is $P$ with error $e$ and the trial quotient is $Q$, the derivative error is bounded by

$$
(e+\|P-(r+u)Q\|_1)/r ,
$$

where the norm is the sum of absolute coefficient values. Integrate for at most one unit and add the previous endpoint error and one unit of rounding per integrated coefficient. Euclidean remainders and the final unmatched coefficient give precisely the residual bound in the code. This certificate checks the residual directly and assumes no convergence rate of a formal series.

For outer integrals the affine change on each cell is exact. Multiply the trial quotient back by the quadratic denominator and bound the two unmatched coefficients. A lower bound on the denominator is the product of the separate lower bounds on its two positive factors. Divide the residual and propagated error by this bound before integrating, then round outward. On each segment $H_*(t)-t=s(A-t)$, so the same routine with parameter $a/s$ and multiplier $1/s$ handles the new integrals. The log for $M_2$ uses the positive odd series in $z=(y-1)/(y+1)$ with a geometric tail bound. [pair_bound.py](pair_bound.py) uses a separate mesh calculation detailed in the pair note. These computations certify the inequalities between the stated constants. They do not verify the analytic inputs or prove the missing small-liminf estimate.
