# A lower bound for the number of aggregate moments

**Hans Han · Research draft.** The comparison class consists of nonnegative integer histograms. The argument uses the linear sieve and Bombieri–Vinogradov. It assumes no lower bound for the number of twin primes.

## 1. Statement

As in [the resolution bound](resolution.md), take $N/2<k\le N$, $x=6N+1$ and $\lambda=2\log\log x$, with natural logarithms. Let $D=D(k)$ count the distinct primes $p\ge5$ dividing $(6k-1)(6k+1)$ for which $p^2\le6k+1$. Put

$$
h_j=\#\{k:D(k)=j\},\qquad M_i=\sum_{j\ge0} h_j\binom ji,\qquad T=h_0.
$$

Write $H=\max\{j:h_j>0\}$. Define $W_r$ as the largest possible value of $g_0$ minus the smallest possible value of $g_0$, over all nonnegative integer histograms $(g_0,\ldots,g_H)$ having the same $M_0,\ldots,M_r$ as $h$. The zeroth moment fixes the total number of observations.

**Proposition.** For all sufficiently large $N$,

$$
W_{\lfloor1.045\lambda\rfloor}\ \ge\ N e^{-\lambda}=\frac{N}{(\log x)^2}.
$$

Thus a width $o(N/(\log x)^2)$ requires at least $(2.09+o(1))\log\log x$ moments by degree. The same lower bound applies if the support cap is relaxed or the masses are allowed to be real. Combined with the upper bound from the resolution note, it gives order $\Theta(\log\log x)$ for the least degree attaining width $N e^{-\lambda}/\lambda$.

The alternative histogram need not arise from consecutive integers. We retain only the aggregate binomial moments and the support cap. The result does not apply to a model requiring preservation of the two marginals, the individual prime labels, or the underlying congruences.

## 2. Four consecutive cells carry enough mass

We first prove, uniformly for integers $0\le t\le2.65\lambda$,

$$
\sum_{j=t}^{t+3}h_j\gg N e^{-\lambda}\frac{\lambda^t}{t!}. \tag{1}
$$

Use [J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*, Lemmas 2.2 and 2.3](https://arxiv.org/pdf/0705.1652#page=6). The first lemma supplies the dimension-one linear sieve, and the second supplies a weighted Bombieri–Vinogradov estimate on taking its coefficient function supported at $1$. The relevant sieve functions satisfy

$$
F(2)=e^\gamma,\qquad f(3)=\frac{2e^\gamma}{3}\log 2
$$

by Wu's equation (2.6), where $\gamma$ is Euler's constant.

### Forced factors and the prime progressions

Let $d,c$ be positive integers with squarefree product $dc\le x^{0.001}$ and $\omega(dc)=t$. All primes dividing $dc$ lie in $(1000,x^{10^{-5}}]$. Set

$$
Q=x^{0.49},\qquad y=x^{0.49/3},\qquad Z=x^{0.48}.
$$

Impose $6k-1=dP$ for a prime $P$, and $c\mid dP+2=6k+1$. Sift $dP+2$ by all primes below $y$ coprime to $6dc$. A prime dividing $c$ may occur with any higher multiplicity. A prime dividing $d$ cannot divide $dP+2$.

The left factor has exactly $\omega(d)$ counted primes because $P\asymp x/d>\sqrt x$ eventually. On the right, all prime factors below $y$ are precisely those of $c$ after sifting. All forced primes meet the moving square cutoff. Different $(d,c)$ give disjoint sets of sifted positions because the two sets of prime divisors below $y$ recover $d,c$.

For a squarefree auxiliary modulus $m$ coprime to $6dc$, the condition $m\mid dP+2$ leads to

$$
dP\equiv -1\pmod 6,\qquad dP\equiv-2\pmod{cm}.
$$

This is one reduced residue class modulo $6cm$. Put

$$
X_{d,c}=\frac{\operatorname{li}((6N-1)/d)-\operatorname{li}((3N-1)/d)}
                  {\varphi(6c)},\qquad
V(u)=\prod_{\substack{\ell<u\\ \ell\ \mathrm{prime}\\ \ell\nmid 6dc}}
\left(1-\frac1{\ell-1}\right).
$$

The expected term for modulus $m$ is $X_{d,c}/\varphi(m)$. Mertens' estimates give $V(y)\gg1/\log x$ and

$$
\frac{V(u)}{V(v)}
\le \frac{\log v}{\log u}\left(1+\frac{K}{\log u}\right)
\quad(2\le u\le v)
$$

with an absolute $K$. Indeed, restoring omitted primes $\ell\ge5$ only increases the ratio, and the product for all $\ell\ge5$ differs from the Mertens product by a convergent correction with local factors $1+O(1/\ell^2)$.

### A weight on the extra primes

Write $\beta=4-1/0.48=23/12$. Give each sifted position weight

$$
1-\frac1\beta\sum_{\substack{y\le p<Z\\p\mid dP+2\\p\ \mathrm{prime}}}
\left(1-\frac{\log p}{\log Z}\right).
$$

This weight is at most one. If there are at least four distinct prime factors $\ge y$ of $dP+2$, the sum is at least $4-\log x/\log Z=\beta$. Indeed the product of the extra primes is at most $x$, and omitting terms with $p\ge Z$ can only increase the sum. Hence the weighted count is a lower bound for the number of sifted positions with at most three extra primes. Those positions have $t\le D\le t+3$, whether or not every extra prime satisfies the moving cutoff.

Apply the lower sieve at level $Q$ and limit $y$. Its main term divided by $X_{d,c}V(y)$ is $f(3)+O(\varepsilon)+o_\varepsilon(1)$, with $\varepsilon>0$ a small fixed sieve parameter. For each subtracted term require $p\mid dP+2$ and upper-sieve at level $Q/p$ with the reduced limit

$$
u_p=\sqrt{Q/p},\qquad x^{0.005}\le u_p\le y\le p.
$$

Sifting to this smaller limit gives an upper bound and keeps the sieve parameter at $2$, as required by Wu's Lemma 2.2. Exclude the fixed prime $p$ from the auxiliary sieving set. Since $p\ge u_p$ the product is unchanged. The additional prime $p$ contributes density $1/(p-1)$ and does not enter $V(u_p)$. The total deducted main term in the same units is at most

$$
\frac{e^\gamma+O(\varepsilon)+o_\varepsilon(1)}{\beta}
\sum_{y\le p<Z}\frac{1-\log p/\log Z}{p-1}
  \frac{\log y}{\log u_p}.
$$

Here the $O(1/\log u_p)$ in the product ratio has been absorbed uniformly. Since $Z<Q$,

$$
\left(1-\frac{\log p}{\log Z}\right)\frac{\log y}{\log u_p}
\le \left(1-\frac{\log p}{\log Q}\right)\frac{2\log Q}{3\log(Q/p)}
=\frac23.
$$

The sum of $1/(p-1)$ over this range is at most $\log 3+o(1)$ by Mertens. Thus the net main coefficient, before sieve errors, is bounded below by

$$
\frac{2e^\gamma}{3}\left(\log 2-\frac{\log 3}{\beta}\right)>0.14.
$$

First fix $\varepsilon$ sufficiently small, then take $x$ large. The resulting positive main contribution for each $(d,c)$ is $\gg X_{d,c}V(y)\gg N/(dc\log^2 x)$, before subtracting the progression errors.

### Summed progression errors

For fixed $d$ set $U=x/d$. Write $E(U,v)$ for the maximum over $2\le u\le U$ and reduced classes $a\bmod v$ of $|\pi(u;v,a)-\operatorname{li}(u)/\varphi(v)|$. The two endpoints together cost at most $2E(U,v)$ for each progression. Moduli are squarefree and have the forms $v=6cm$ or $v=6cpm$. The lower sieve has $m\le Q$, while the upper sieve has $m\le Q/p$. In both cases

$$
v\le6x^{0.491}\le U^{0.495}\le U^{1/2}/(\log U)^B
$$

for any fixed $B$ and sufficiently large $x$, since $U\ge x^{0.999}$.

Wu's sieve gives a bounded number, depending on $\varepsilon$, of order-one coefficients of absolute value at most one. For a given $v$ there are at most $2^{\omega(v)}$ choices for $c$ in the lower sieve. In the upper sieve one can first choose $p$ among the prime factors of $v$, then choose $c$ and recover $m$. Thus the total multiplicity is at most $(1+\omega(v))2^{\omega(v)}\ll3^{\omega(v)}$. The weights on $p$ are bounded. Wu's Lemma 2.3 now bounds all absolute progression errors for fixed $d$ by

$$
O_\varepsilon\left(\sum_{v\le U^{0.495}}\mu^2(v)3^{\omega(v)}E(U,v)\right)
\ll_{A,\varepsilon}\frac{U}{(\log U)^A}.
$$

Summing over $d\le x^{0.001}$ gives $O_{A,\varepsilon}(x/(\log x)^{A-1})$ for every fixed $A>1$. This uses no cancellation among the choices of forced factors.

### Total weight of the forced factors

Put $W=\sum_{1000<p\le x^{10^{-5}}}2/p=\lambda+O(1)$. Draw $t$ primes independently with probabilities $2/(pW)$ from this range. The probability of a repetition is at most

$$
\binom t2\frac4{W^2}\sum_{n>1000}n^{-2}<0.02
$$

eventually, uniformly in $t\le2.65\lambda$. The expected logarithm of their product is at most $(5.3\cdot10^{-5}+o(1))\log x$ by $\sum_{p\le u}(\log p)/p=\log u+O(1)$. Markov's inequality bounds the probability of a product exceeding $x^{0.001}$ by $0.06$ eventually. The two restrictions therefore retain at least $90\%$ of the weight.

Each unordered set of $t$ distinct primes admits $2^t$ assignments to $d,c$. Dividing the surviving ordered weight by $t!$ gives

$$
\sum_{d,c}\frac1{dc}\ge0.9\frac{W^t}{t!}\gg\frac{\lambda^t}{t!}.
$$

The last comparison is uniform because $t=O(\lambda)$. Moreover $\lambda^t/t!\ge1$ throughout the stated range for all large $x$ by unimodality and Stirling's formula, since $2.65<e$. Taking $A=6$ absorbs the summed progression errors and proves (1).

## 3. Interpolation nodes and their costs

Set $a=0.0001$, $s=5/2$, $b=2.6126$ and $r=2\lceil1.045\lambda/2\rceil$, so $r=(b-a)\lambda/s+O(1)$. For each $0\le i\le r/2$ take $t_i=\lceil a\lambda\rceil+5i$ and choose $m_{2i}$ to be a cell of maximal mass among $t_i,\ldots,t_i+3$. For $0\le i<r/2$ set $m_{2i+1}=m_{2i}+1$. The nodes are distinct and strictly increasing. The last one is an actual occupied cell by (1), so all nodes belong to $[1,H]$ for large $x$.

Define $v_j=a+(b-a)j/r$ and $X(v)=v\log v$ with $X(0)=0$. Since $m_j=\lambda v_j+O(1)$ uniformly, (1) and Stirling give, for even $j$,

$$
\log\frac{h_{m_j}}{N e^{-\lambda}}
 \ge \lambda v_j(1-\log v_j)-O(\log\lambda). \tag{2}
$$

The Lagrange coefficients for evaluation at zero are

$$
L_j=\prod_{i\ne j}\frac{m_i}{m_i-m_j},\qquad
P(0)=\sum_{j=0}^r L_jP(m_j)\quad(\deg P\le r).
$$

Their signs are $(-1)^j$. Only even nodes need a lower bound for their existing mass. Write $B_w(t)=X(w)-X(t)-X(w-t)$ for $0\le t\le w$. Uniformly with $v=v_j$,

$$
\log|L_j|=\frac{\lambda}{s}\big[B_b(v)+B_v(a)\big]+O(\log\lambda). \tag{3}
$$

Indeed, after dividing all nodes by $\lambda$, the log numerator is
$(\lambda/s)\int_a^b\log u\,du+O(1)$, since $a>0$ and the perturbation at each node is $O(1/\lambda)$. For the denominator compare $|m_i-m_j|$ to $\lambda(b-a)|i-j|/r$. Their difference is $O(1)$ and both are at least a fixed positive multiple of $|i-j|$. The logarithmic errors sum to $O(\log r)$. The comparison product after division by $\lambda$ is $((b-a)/r)^r j!(r-j)!$. Stirling, with $0!=1$ at the endpoints, gives (3).

For every $a\le v\le b$ we have the strict inequality

$$
s v(1-\log v)> B_b(v)+B_v(a). \tag{4}
$$

For $v\le0.8$, use $B_b(v)\le v\log(eb/v)$ and $B_v(a)\le v\log 2$. These follow from $-(1-u)\log(1-u)\le u$ and the maximum binary entropy $\log 2$. The difference in (4) is at least

$$
v\big[(s-1)(1-\log0.8)-\log(2b)\big]>0.18v.
$$

For $v\ge0.8$, we have $B_v(a)\le a\log(eb/a)<0.00112$. The function
$G(v)=s v(1-\log v)-B_b(v)$ has derivative $-\log(v^{3/2}(b-v))$ for $v<b$. The product inside the logarithm starts above one at $0.8$, increases up to $3b/5$, then decreases to zero. Consequently $G$ attains its minimum on this interval at the unique root $v_*$ of $v_*^{3/2}(b-v_*)=1$ there. Substitution gives $2.331<v_*<2.332$ and

$$
G(v_*)=s v_*-(s-1)b\log v_*-b\log b > s\cdot2.331-(s-1)b\log2.331-b\log b>0.0019.
$$

The first strict inequality uses monotonicity of the displayed expression for $v_*>3b/5$. This proves (4). By compactness the gap has a positive minimum independent of $x$. Equations (2) and (3) imply that for some fixed $\eta>0$ and every even $j$,

$$
h_{m_j}\ge N e^{-\lambda}|L_j|\, e^{\eta\lambda}
$$

for sufficiently large $x$.

## 4. Integer histograms

The positive integer $V_*=\prod_{0\le i<j\le r}(m_j-m_i)$ clears every denominator of $L_j$. Since $r=O(\lambda)$ and $m_r=O(\lambda)$, $\log V_*=O(\lambda^2\log\lambda)=o(\log N)$. Thus

$$
A=V_*\left\lceil\frac{N e^{-\lambda}}{V_*}\right\rceil
=(1+o(1))N e^{-\lambda}.
$$

Add $A$ to $h_0$ and subtract $A L_j$ from $h_{m_j}$ for every $j$. All changes are integral. The odd nodes only gain mass, while (4) and the resulting estimate ensure that the even nodes have enough mass to cover every subtraction. All other cells are unchanged. Interpolation with $P(u)=\binom ui$ preserves every moment through order $r$, including the total mass. The two feasible histograms differ at zero by $A\ge N e^{-\lambda}$. This proves the stated bound even if $T=0$.

The numerical sign checks in Section 3 use [rational log enclosures](test_critical.py). No optimality of the leading constant is claimed.
