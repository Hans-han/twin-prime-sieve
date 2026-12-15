# How many total moments resolve the twin-prime scale?

**Hans Han · Research note, not peer reviewed**

Set $N/2<k\le N$, $x=6N+1$, and let $D=L+R$ count the distinct primes $q\ge5$ dividing $(6k-1)(6k+1)$ with $q^2\le6k+1$. The two factors are coprime. Write $h_d$ for the number of positions with $D=d$ and $T=h_0$ for the number of twin pairs. Use natural logarithms.

## A bound for actual integers

Let $\lambda=2\log\log x$ and $m=\lceil\lambda+(1+2\sqrt{\log\lambda})\sqrt\lambda\rceil$. Knowing just

$$
M_j=\sum_d h_d\binom dj,\qquad 0\le j\le 2m+1
$$

determines an interval containing $T$ of width

$$
O\!\left(\frac{N}{(\log x)^2\log\log x}\right).
$$

The order used is $(4+o(1))\log\log x$. Every other nonnegative distribution on the nonnegative integers with those moments has its mass at zero in the same interval. No asymptotic formula for the moments or for $T$ is assumed. The estimate is absolute. It allows $T=0$, and the implicit constant is not a numerical bound for the measured blocks.

This complements the [re-pairing obstruction](rearrangement.md). **Conditional** on $T\gg N/\log^2 x$ along a sequence, the first aggregate order forcing positive mass in the table model has order of magnitude $\log\log x$ along that sequence. For the lower direction, an abstract table matching the stronger re-pairing conditions also respects the coarse product cap for large $x$. Its modified cells have $i+j=O(\log\log x)$, and the product of the first that many primes is $x^{o(1)}$. Unchanged cells respect the cap already. The constant 4 in the upper bound is not claimed to be optimal for real integers.

## 1. A local upper bound for actual factor counts

The normalization in this section is $\lambda=2\log\log x$. We prove

$$
h_d\ll N e^{-\lambda}\lambda^d/d!\quad(0\le d\le32\lambda),\qquad
\sum_d16^d h_d\ll N e^{15\lambda}. \tag{1}
$$

These inequalities need no probabilistic assumption about the arithmetic data. The prime estimates used are [Mertens' bounds](https://math.mit.edu/classes/18.785/2016fa/ProblemSet9.pdf#page=2) on $\sum_{p\le y}1/p$ and $\sum_{p\le y}(\log p)/p$.

**Split the product.** At each position list the $d$ counted primes in increasing order. Their product divides $(6k-1)(6k+1)<x^2$. Let $b$ be the product of the longest prefix with product at most $\sqrt x$, with $\ell$ factors. If a next prime $p$ exists and $p\le x^{1/4}$, put $j=\lfloor\log x/\log p\rfloor\ge4$ and $y=x^{1/j}$. Then $b>x^{1/4}$, and all factors of $b$ are at most $y$. In all other cases put $j=3$ and $y=x$. In both cases

$$
0\le d-\ell\le2(j+1).
$$

Indeed each omitted prime exceeds $x^{1/(j+1)}$. All primes $5\le q<w=x^{1/(16(j+1))}$ are eligible at every position for large $x$, so any such $q$ outside $b$ must miss the product.

**Count positions for fixed $b,j$.** By the Chinese remainder theorem $b$ gives $2^\ell$ classes modulo $b$. In each class write $k=k_0+bt$. For every prime $5\le q<w$ not dividing $b$, the allowed $t$ must avoid two residues. We claim an upper bound over all these classes of

$$
\ll N (j+1)^2 e^{-\lambda}\frac{2^\ell}{b}
\prod_{q\mid b}(1-2/q)^{-1}. \tag{2}
$$

Here are details of an elementary upper sieve. Group the sieving primes by $w^{2^{-i-1}}\le q<w^{2^{-i}}$ for $i\ge0$. Write $n_i$ for the number of hits in group $i$. The even Bonferroni truncation $\sum_{a=0}^{2+2i}(-1)^a\binom{n_i}a$ is nonnegative and majorizes the indicator of no hit. Multiply the bounds. Each expanded modulus $e$ occurs at most once and satisfies $e\le w^{\sum_i (2+2i)2^{-i}}=w^8\le x^{1/8}$. In a single class modulo $b$ the residue-count error summed over these terms is

$$
O\!\left(\sum_{e\le x^{1/8}} 2^{\omega(e)}\right)=O(x^{1/8}\log x),
$$

by comparison with the divisor function. Here $\omega$ counts the distinct prime factors. In the main term each prime contributes hit density $2/q$. For group $i$ let $H_i=\sum 2/q$ and $V_i=\prod(1-2/q)$ over its primes. Mertens' bounds give $H_i\ll1$ and $V_i\gg1$, uniformly including the last groups. The group main factor is at most $V_i+H_i^{3+2i}/(3+2i)!$. The next odd truncation is a lower bound, and the added elementary symmetric sum is bounded by the corresponding power of the sum divided by its factorial. The product is therefore $O(\prod_i V_i)$ by convergence of the relative errors. Restoring and then removing all factors dividing $b$ bounds this product by $O((j+1)^2e^{-\lambda}\prod_{q\mid b}(1-2/q)^{-1})$. The interval length is $\asymp N/b\gg\sqrt x$, so even the smallest right-hand bound absorbs the counting error. This proves (2).

**Sum over prefixes.** For $j\ge4$ insert the weight $(b/x^{1/4})^{C/\log y}\ge1$, with $C=64$. For $j=3$ no weight is needed. Summing the $b$-dependent part of (2) over eligible prefixes of length $\ell$ gives at most

$$
E_j\frac{(\lambda+O_C(1))^\ell}{\ell!},\qquad
E_3=1,\qquad E_j=e^{-Cj/4}\quad(j\ge4).
$$

Indeed after expansion into primes the sum of weights is bounded by $\sum_{5\le q\le y}2q^{C/\log y}/(q-2)\le\lambda+O_C(1)$, since $q^{C/\log y}-1\ll_C\log q/\log y$. When $d\le32\lambda$, the factorial ratio to $\lambda^d/d!$ is $O_C(32^{d-\ell})$. Summing over the at most $2(j+1)+1$ possible values of $\ell$ and then over $j$ converges because $C>8\log 32$. For the exponential moment simply bound $16^d\le16^{\ell+2(j+1)}$ and sum over all $\ell\ge0$ by the exponential series. For fixed $b,j$ the bound (2) already counts all possible remaining hits together. This proves (1).

## 2. An averaged polynomial bound

Take $3\le a\le\sqrt\lambda$, $m=\lceil\lambda+a\sqrt\lambda\rceil$, $l=\lceil\sqrt\lambda\rceil$, and $J=\{m-l+1,\ldots,m\}$. Let $Y$ be a comparison variable with Poisson mean $\lambda$. Define the shifted [Charlier coefficients](https://dlmf.nist.gov/18.23.E5) and the polynomial

$$
A_i(d)=[t^i]e^{\lambda t}(1-t)^{d-1},\qquad
P(d)=\frac{\sum_{i\in J} A_i(d)}{\sum_{i\in J} A_i(0)}.
$$

We have $A_i(0)=e^\lambda\Pr(Y\le i)\ge e^\lambda/2$ for $i\in J$ by Chebyshev. At every nonnegative integer,

$$
(1-d)P(d)^2\le\mathbf1_{d=0}\le P(d)^2 .
$$

Both sums are computable from the moments through order $2m+1$. Their gap is $\sum_d h_d dP(d)^2$. For $d\ge1$ the binomial expansion gives $|A_i(d)|\le 2^{d-1} A_i(0)$. By (1) the part $d>32\lambda$ is bounded by

$$
2^{-32\lambda}\sum_d h_d16^d\ll N\exp((15-32\log 2)\lambda).
$$

For the other part, use the first bound in (1) and the identity

$$
\mathbb E\left[Y e^{\lambda(t+s)}(1-t)^{Y-1}(1-s)^{Y-1}\right]
=\lambda e^{\lambda ts}.
$$

Equating coefficients gives $\mathbb E[Y A_i(Y)A_j(Y)]=\mathbf1_{i=j}\lambda^{i+1}/i!$. Hence

$$
\mathbb E[Y P(Y)^2]
\le\frac{4\lambda}{l^2}e^{-\lambda}\Pr(Y\ge\lambda+(a-1)\sqrt\lambda)
\le 4e^{-\lambda}e^{-(a-1)^2/4}.
$$

For the last step apply the exponential Markov inequality with parameter $\log(1+v)$, $v=(a-1)/\sqrt\lambda\le1$, and use $(1+v)\log(1+v)-v\ge v^2/4$ by integrating its second derivative. The total gap is therefore

$$
\ll \frac{N}{\log^2 x}\exp(-(a-1)^2/4).
$$

Taking $a=1+2\sqrt{\log\lambda}$ eventually gives the stated result. A fixed positive proportion of the natural scale, if available for the true counts, would require only a sufficiently large constant $a$. The missing input for twin primes remains a **positive estimate** of the lower polynomial sum on real integers. An upper bound on approximation error cannot supply its sign.

## 3. A comparison with an exact Poisson model

In this subsection alone, observations are moments of $Y$. Among polynomial minorants on the entire nonnegative integer lattice, the first degree with positive expectation is asymptotic to $2\lambda$ as $\lambda\to\infty$. Here is an elementary verification.

Write $b_j(d)=[t^j]e^{\lambda t}(1-t)^d$, and $S q(d)=q(d+1)$. Multiplying two generating functions and averaging gives $e^{\lambda ts}$. The $b_j$ are orthogonal with squared norms $w_j=\lambda^j/j!$, and $(S-I)b_j=-b_{j-1}$ with $b_{-1}=0$. For

$$
q=\sum_{j=0}^m(m+1-j)b_j
$$

we have $S q=\sum_{j=0}^m b_j$. Since $\mathbb E[Yg(Y)]=\lambda\mathbb E[g(Y+1)]$,

$$
\mathbb E[(1-Y)q(Y)^2]
=\sum_{j=0}^m w_j\big((m+1-j)^2-\lambda\big)
=(m+1-\lambda)q(0).
$$

The last equality follows by shifting $jw_j=\lambda w_{j-1}$. Dividing by $q(0)^2$ gives a minorant with positive expectation whenever $m+1>\lambda$.

Conversely take $\lambda>1$ and $m\le(\sqrt{\lambda}-1)^2$. Suppose a minorant of degree at most $2m+1$ has positive expectation. Normalize its value at zero to 1. A maximum of the expectation is attained at an extreme point. Indeed on a positive superlevel set the nonpositive values at $1,\ldots,2m+1$ are bounded below by the expectation constraint and their positive probabilities. Interpolation gives compactness, and the maximizing face is a face of the feasible set. If the actual degree there is $t$, it must have $t$ distinct positive integer zeros. Otherwise a nonzero polynomial of degree at most $t$ vanishing at the active zeros and zero itself allows small perturbations of either sign. A negative leading coefficient ensures feasibility in the tail. The sign pattern therefore forces odd degree, a first root at 1 and consecutive pairs of later roots. The minorant has the form

$$
(1-d)q(d)q(d-1)/(q(0)q(-1))
$$

with $q$ having the smaller root of each pair, $\deg q\le m$ and positive denominator. In the Poisson norm on polynomials through degree $m$, $\|S-I\|=\rho=\sqrt{m/\lambda}$ and $\|S^{-1}\|\le1/(1-\rho)$. Thus

$$
\mathbb E[(Y-1)q(Y)q(Y-1)]
=\langle q,(\lambda S-S^{-1})q\rangle
\ge\left(\lambda(1-\rho)-\frac1{1-\rho}\right)\|q\|^2\ge0,
$$

contradicting positive expectation. This comparison explains a growing order in the exact Poisson setting. It supplies no lower bound of that size for the actual integer problem.

## 4. Exact cutoffs for three orders in the comparison model

For a Poisson random variable of mean $\theta$, knowing the first $r$ moments forces a positive atom at zero precisely when $\theta<\theta_r$ in each of the following cases. Here competing distributions are arbitrary probability measures on the nonnegative integers. The brackets are certified by [rational interval arithmetic](poisson_edge.py).

| $r$ | Bracket for $\theta_r$ | Nodes $J$ |
|---:|---:|---|
| 5 | (3.11713503528, 3.11713503529) | 1, 3, 4, 7, 8 |
| 7 | (4.14377088849, 4.14377088850) | 1, 3, 4, 6, 7, 11, 12 |
| 9 | (5.23807863117, 5.23807863118) | 1, 3, 4, 6, 7, 10, 11, 14, 15 |

Let $g(d)=\prod_{u\in J}(u-d)$ and $F(\theta)=\mathbb E_\theta g(Y)$. This polynomial in the mean can be evaluated using $\mathbb E_\theta\binom Yj=\theta^j/j!$. In each bracket the program checks opposite endpoint signs, a strictly negative derivative and positivity of every expected Lagrange basis polynomial $w_u=\mathbb E_\theta\prod_{v\ne u}(v-Y)/(v-u)$ on the nodes $J$. At the root $\theta_r$, divide any polynomial of degree at most $r$ by $g$. Its remainder of degree at most $r-1$ has the same expectation and interpolates the original values at $J$. Thus the weights $w_u$ at that root define a probability law supported on $J$ matching the first $r$ moments, with zero mass at the origin. Adding an independent Poisson variable of mean $\theta-\theta_r$ extends this construction to every larger mean.

Below the cutoff choose $\theta'$ between $\theta$ and $\theta_r$ sufficiently near the root that $F(\theta')>0$. If $Z$ is Poisson of mean $\theta'-\theta$, the function $d\mapsto\mathbb E[g(d+Z)]/g(0)$ is a polynomial minorant of the zero indicator because of the paired roots. Its expectation at mean $\theta$ is $F(\theta')/g(0)>0$. This proves the claim.

Matching the mean of an integer sample to a Poisson mean does not match its higher moments. These cutoffs are for the comparison model alone.
