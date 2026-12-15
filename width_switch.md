# A two-cell sieve bound and a sharper lower limit on the required moments

**Hans Han · Research draft · 15 December 2026**

Use the [integer histogram model](width.md) on $N/2<k\le N$, $x=6N+1$, and $\lambda=2\log\log x$. Let $D$ count the distinct primes dividing $(6k-1)(6k+1)$ whose squares do not exceed $6k+1$. Write $h_j$ for the count at $D=j$ and $H$ for the highest occupied cell. The data through order $r$ are $\sum_j h_j\binom ji$ for $0\le i\le r$. The range of possible values at zero over nonnegative integer histograms with these data and support in $[0,H]$ has width $W_r$.

**Proposition.** For all sufficiently large $N$,

$$
W_{\lfloor 1.618\lambda\rfloor}\ge N e^{-\lambda}.
$$

Thus reaching width $N e^{-\lambda}/\lambda$ requires more than $3.236\log\log x$ orders, up from $2.09\log\log x$ in the earlier argument. The [upper bound](resolution.md) remains $(4+o(1))\log\log x$. This concerns the information in total moments of the actual data. A competing histogram need not come from consecutive integers. The proposition gives no positive lower bound for twin primes.

## 1. Two consecutive cells

Uniformly for integers $0\le t\le3.15\lambda$ we claim

$$
h_t+h_{t+1}\gg N e^{-\lambda}\frac{\lambda^t}{t!}\lambda^{-O(1)}. \tag{1}
$$

We use a Chen-type switching argument with [Wu, Lemmas 2.2 and 2.3](https://arxiv.org/pdf/0705.1652#page=6), including the form of the latter for products of a bounded-coefficient integer variable and a prime. The parameter choices are

$$
\theta=.499,\quad Q=x^\theta,\quad y=Q^{1/4},\quad Z=x^{1/3}.
$$

Take squarefree $dc\le x^{.0001}$ with exactly $t$ prime divisors, all in $((\log x)^{20},x^{10^{-7}}]$. Write $n_\pm=6k\pm1$. Impose $n_-=dP$ with $P$ prime and $c\mid n_+$. Sift $n_+$ at $y$, omitting primes dividing $6dc$. The forced factors of the two numbers are recovered uniquely as their divisors composed of distinct primes below $y$. The prime $P$ exceeds $\sqrt x$. Every forced prime is counted. Repetitions of any prime above $(\log x)^{20}$ on the right cost $O(x/(\log x)^{20}+\sqrt x)$ **in total**, by summing over square divisors. We can therefore restrict to squarefree right sides at this cost when using a weight bounded above by one.

Set

$$
V(u)=\prod_{\substack{p<u\\p\nmid 6dc}}\left(1-\frac{1}{p-1}\right)
=(1+o(1))\frac{C e^{-\gamma}}{\log u}
$$

for $u$ a power of $x$ with exponent bounded away from zero. Here $C>0$ is the same constant in the forward and switched sieves. The asymptotic follows by Mertens' product theorem since deleting the factors of $dc$ has relative effect $1+o(1)$, and the product ratio hypothesis of the linear sieve follows as in [the original proof](width.md). Use the comparison unit

$$
B_{d,c}=\frac{x}{4dc\log^2 x}\,C\frac{2}{\theta}.
$$

We track main terms separately from progression errors until Section 3.

### The forward estimate

Give a sifted position weight

$$
1-\frac12\sum_{\substack{y\le p<Z\\p\mid n_+}}1 .
$$

The prime progression at auxiliary modulus $e$ has $dP\equiv-1\bmod6$ and $dP\equiv-2\bmod ce$. Its expected size is $X_{d,c}/\varphi(e)$ for $X_{d,c}$ as in [Section 2 of the original proof](width.md). In particular

$$
X_{d,c}=(1+o(1))\frac{x}{4dc\log(x/d)}.
$$

Use the lower linear sieve at level $Q$ and limit $y$. For each subtracted term use the upper sieve at level $Q/p$ and the possibly smaller limit $\min(y,\sqrt{Q/p})$, omitting the fixed prime $p$. The new sieve parameter lies in $[2,3]$. By Wu (2.6), $f(4)=2e^\gamma\log(3)/4$ and $F(s)=2e^\gamma/s$ on $[2,3]$. Hence the main term divided by $B_{d,c}$ is bounded below by

$$
\frac{\log x}{\log(x/d)}
\left(\log 3-\frac12\int_{\theta/4}^{1/3}\frac{\theta\,du}{u(\theta-u)}
+ O(\varepsilon)+o_\varepsilon(1)\right).
$$

Indeed the subtracted density is $1/(p-1)$, and the factor $\theta/(\theta-u)$ comes from the change of level at $u=\log p/\log x$. The integral follows by partial summation from the prime number theorem. The expression inside parentheses before the errors is $\log 3-\frac12\log(3/(3\theta-1))>.199$.

### Which positions must be removed?

On squarefree right sides there is no positive weight if at least two of the extra prime factors lie below $Z$. Four or more extra primes imply this, since three primes at least $Z$ already have product at least $x$. For three extra primes $p<q<r$, positive weight requires $q\ge Z$ and then the weight is $1/2$. For two extra primes $p<r$, the unwanted case is that both are counted, forcing $r\le\sqrt x$ and $p>x^{.4998}$ for large $x$ since $cpr=n_+>x/2$. One extra prime or none causes no problem. Thus it suffices to subtract the triples with factor $1/2$ and the balanced pairs with factor one.

## 2. Switching the two factors

For triples put $m=pq$ with $y\le p<q$, $q\ge Z$ and $pq^2\le x$. For pairs relax to $m=p$ with $x^{.4998}\le p\le x^{.5}$. In both cases let $r$ be prime, $3N+1<cmr\le 6N+1$, and impose $r>q$ for triples. Sieve $(cmr-2)/d$ at $\sqrt Q$ with level $Q$, again omitting divisors of $6dc$. The integer conditions for an auxiliary modulus $e$ are

$$
cmr\equiv1\pmod 6,\qquad cmr\equiv 2\pmod{de}.
$$

They give one reduced class for $mr$ modulo $6de$. Every original prime $P$ passes the sieve. Let $L_m$ be the integral of $du/\log u$ over the allowed interval for $r$, defined to be zero for an empty interval. For now use the main term

$$
\frac{1}{\varphi(6d)\varphi(e)}\sum_m L_m .
$$

Dropping the condition $(m,6de)=1$ in this main term has negligible **absolute** total error, as checked in Section 3. After the upper sieve, using $F(2)=e^\gamma$, this yields at most the following in units of $B_{d,c}$, with a relative $O(\varepsilon)+o_\varepsilon(1)$ error,

$$
\frac{2c\log x}{x}\sum_m L_m.
$$

For pairs $\log r/\log x\ge .4998$ on the interval for all large $x$. Its length is at most $x/(2cm)$. The bound becomes at most $\int_{.4998}^{.5}du/(.4998u)+o(1)<.00081$.

For triples put $a=\log p/\log x$, $b=\log q/\log x$. The length is again at most $x/(2cm)$ and $\log r/\log x\ge 1-a-b-.0002$. Since $a+2b\le1$ and $b\ge 1/3$, we have $1-a-b\ge 1/3$. By partial summation the bound is at most

$$
1.001\int_{\theta/4}^{1/3}\int_{1/3}^{(1-a)/2}
\frac{db\,da}{ab(1-a-b)}+o(1)
=1.001\int_{\theta/4}^{1/3}\frac{\log(2-3a)}{a(1-a)}\,da+o(1).
$$

For example, to justify the double integral, the measures assigning mass $1/p$ at $\log p/\log x$ converge on each fixed subinterval away from zero to $da/a$. Rectangle approximations then suffice because the integrand is bounded and the boundary of the domain has area zero. The last integral without the factor $1.001$ is below $.37$ by 128 equal left rectangles, since its integrand is nonnegative and decreasing. The [rational checks](test_width_switch.py) give

$$
.199-.00081-\tfrac12(1.001)(.37)>.012.
$$

Thus fixing the sieve parameter $\varepsilon$ sufficiently small and then increasing $x$ leaves a positive main term uniformly.

## 3. All progression errors and the forced primes

For the forward estimate fix $d$. The [original summation of errors](width.md) applies with $U=x/d$, since all moduli are at most $6x^{.4991}<U^{.4995}$ eventually. For the switched estimate fix $c$ and take $U=x/c$. Again all moduli are at most $6x^{.4991}<U^{.4995}$ eventually. The choices of $m$ in Section 2 are independent of $d,e$ and have coefficients at most one. For triples $m\le x^{2/3}$, and for pairs $m\le x^{1/2}$. The first bound follows from $p\le q$ and $pq^2\le x$.

For each nonempty interval of $r$ write its endpoints as $r_2(m)$, so $mr_2(m)\le U$. On unused values of $m$ define the endpoint to be $U/m$ and use coefficient zero. The last estimate in Wu's Lemma 2.3 with $\alpha=1/4$ applies separately to the two endpoints, since $m\le U^{3/4}$. For a fixed $6de$ at most $2^{\omega(6de)}$ choices of $d$ are possible. The lemma includes a weight $3^{\omega(6de)}$, the maximum over reduced classes and the restriction $(m,6de)=1$ in the discrepancy. The order-one sieve coefficients have absolute value at most one. Hence the total progression error on either side after summing over the fixed outer variable is $O_{A,\varepsilon}(x/\log^{A-1} x)$ for arbitrary fixed $A>1$.

For the main terms excluded by $(m,6de)>1$, no prime of $m$ divides $6d$, and each prime of $m$ is at least $y$. For any such prime $\ell$ the sum of $1/\varphi(e)$ over squarefree $e\le Q$ divisible by $\ell$ is $O(\log x/y)$, by the product bound $\prod_{p\le Q}(1+1/(p-1))\ll\log x$. There are at most two such primes per $m$. As $\sum_m L_m\ll x/(c\log x)$, $\varphi(6d)\gg d$ and $\sum_{c,d}1/(cd)\ll\log^2 x$, this correction is $O_\varepsilon(x\log^2 x/y)$.

Finally, in the forced range $\sum 2/p=\lambda-O(\log\lambda)$. The independent draws in [the four-cell proof](width.md) have repetition probability $o(1)$ and expected total log size at most $(6.3\cdot10^{-7}+o(1))\log x$. By Markov's inequality at least $90\%$ of the weight satisfies the constraints for large $x$. Thus

$$
\sum_{d,c}\frac{1}{dc}\gg\frac{\lambda^t}{t!}\lambda^{-O(1)}.
$$

Here the polynomial loss follows from $t=O(\lambda)$. In this range $\lambda^t/t!\ge e^{-\lambda}$ eventually by unimodality and Stirling's formula, since $3.15(1-\log 3.15)>-1$. This absorbs all the errors above, including repeated factors, and proves (1).

## 4. Nonuniform interpolation

Take $A=.0001$, $B=1.36$, $C_0=3.14$. Form a sequence of integer starts

$$
\lceil A\lambda\rceil+3i,\quad 0\le i<\lfloor(B-A)\lambda/3\rfloor,
\qquad
\lceil B\lambda\rceil+5i,\quad 0\le i\le\lfloor(C_0-B)\lambda/5\rfloor.
$$

For each start $t$ select the heavier of cells $t,t+1$ as an even-indexed node, then its immediate successor as an odd-indexed node. Omit the last odd node. All nodes $m_0<\cdots<m_r$ are distinct because the starts have gaps at least three. They lie in $[1,H]$ since the last one is occupied. Up to bounded errors the number in each interval of scaled positions $m_j/\lambda$ is $\lambda$ times the integral there of

$$
\rho(u)=\tfrac23\mathbf1_{[A,B]}(u)+\tfrac25\mathbf1_{(B,C_0]}(u).
$$

In particular $r=\lambda\int\rho+O(1)>1.618\lambda$ eventually. Set $v=m_j/\lambda$ and $X(s)=s\log|s|$ for $s\ne0$, $X(0)=0$. By (1) and Stirling, for even $j$,

$$
\log\frac{h_{m_j}}{Ne^{-\lambda}}\ge\lambda(v-X(v))-O(\log\lambda).
$$

The coefficients $L_j=\prod_{i\ne j}m_i/(m_i-m_j)$ satisfy

$$
\log|L_j|=\lambda\int\rho(u)\log\frac{u}{|u-v|}\,du+O(\log\lambda).
$$

Indeed replacing $|u-v|$ by $\max(|u-v|,1/\lambda)$ leaves other node terms unchanged and changes the scaled integral by $O(1)$. On $[A/2,C_0+1]$ the truncated logarithm has total variation $O(\log\lambda)$ and supremum of that order. Partial summation with the bounded interval discrepancies proves the formula, allowing $O(\log\lambda)$ for the omitted node itself.

Write $H_w(v)=X(w)-X(v)-X(w-v)$. The integral equals
$\tfrac4{15}H_B(v)+\tfrac25 H_{C_0}(v)-\tfrac23 H_A(v)$. We show the difference from $v-X(v)$ is strictly favorable throughout $[A,C_0]$. Define

$$
F(v)=v-X(v)-\tfrac4{15}H_B(v)-\tfrac25 H_{C_0}(v).
$$

The desired gap is $F(v)-\tfrac23 H_v(A)$ since $X$ is odd. For $v\le .05$, use $H_w(v)\le v\log(ew/v)$ for $w=B,C_0$ and $H_v(A)\le v\log 2$. This gives at least

$$
v\big((1-\log .05)/3-\tfrac23\log(2C_0)\big)>.10v.
$$

For $.05\le v\le C_0$ the subtracted term is at most $\tfrac23 A\log(eC_0/A)<.0008$. On either side of $B$ the derivative is

$$
F'(v)=-\tfrac1{15}\log\left(v^5(B-v)^4(C_0-v)^6\right).
$$

The log product is strictly concave on each interval. Its descending zero yields the only possible interior minimum of $F$ there. The descending zeros lie in $(1.0483,1.0484)$ and $(2.8100,2.8101)$ by substitution. [Rational interval arithmetic](test_width_switch.py) verifies $F>.003$ in both brackets and at $.05,B,C_0$. Continuity gives a fixed positive gap also for nodes within $O(1/\lambda)$ of this whole interval.

Consequently every even node has $h_{m_j}\ge Ne^{-\lambda}|L_j|e^{\eta\lambda}$ for some fixed $\eta>0$ and sufficiently large $N$. As in [Section 4 of the original proof](width.md), take $V=\prod_{i<j}(m_j-m_i)=N^{o(1)}$ and $M=V\lceil Ne^{-\lambda}/V\rceil$. Add $M$ at zero and subtract $M L_j$ at the nodes. These changes are integral, every subtraction fits because only even indices have positive $L_j$, and interpolation preserves all moments through degree $r$. This proves the proposition.

## 5. The minimum at zero is exactly zero

In fact the data through $R=\lfloor1.618\lambda\rfloor$ are compatible with an integer histogram having **no** zero counts, even if the true histogram has positive mass at zero. This rules out forcing positivity at this order using only the moment data, nonnegative integer masses and the support cap.

For the reverse transfer use the same starts. Now choose the heavier cell as the **odd** node and its immediate predecessor as the even node before it. Include both for every start. The first predecessor is positive for large $N$, and the last odd node is occupied. The discrepancy argument of Section 4 applies unchanged. Denote the coefficients by $L'_j$ and the Vandermonde product by $V'$. Write $T=h_0\ll Ne^{-\lambda}$ by [the local upper estimate](resolution.md). Remove $M'=V'\lfloor T/V'\rfloor$ at zero and add $M'L'_j$ at these nodes. This preserves moments through $R$ since we used one more node than before. Every subtraction outside zero is from an odd node and costs an exponentially small fraction of its mass. The residual at zero is $u=T-M'<V'=N^{o(1)}$.

To clear the residual integrally, first create reserves of $K=2^{R+1}V'$ in each column $1,\ldots,R+1$. For this auxiliary step (1) holds up to $3.30\lambda$ by the identical proof, replacing $6.3$ by $6.6$ in the mean log estimate and using $3.30(1-\log3.30)>-1$. In each of the disjoint pairs $(1,2),(3,4),\ldots,(2R+1,2R+2)$ one node has original mass $N^{1-o(1)}$ by (1), and still has this order after the reverse transfer. Choose these $R+1$ heavy nodes $s_i$ and write $U$ for their Vandermonde product. For each target $b$ in $1,\ldots,R+1$ outside the heavy nodes add $U\lceil K/U\rceil$ there, subtracting the same multiple of the Lagrange coefficients for evaluating at $b$ on the $s_i$. The changes are integral and preserve all required moments. Since $U=N^{o(1)}$ and each coefficient has magnitude at most $(2R+2)^R=N^{o(1)}$, these transfers cost the heavy nodes only $N^{o(1)}$ in total. They leave all targeted columns above the required reserve and do not touch zero.

Finally remove $u$ at zero and add $u(-1)^{j-1}\binom{R+1}{j}$ in column $j$, $1\le j\le R+1$. The reserves cover all costs, and the $(R+1)$st finite difference vanishes on every polynomial of degree at most $R$. This proves exact avoidance in the aggregate model. Together with Section 4, the **same** moments allow both zero and at least $N/\log^2 x$ at the origin. No assertion of arithmetic realizability is made for these competing tables.

To reproduce the finite inequalities run the following in the project directory.

~~~sh
python3 -m unittest -v test_width_switch
~~~

The tests check numerical signs and bounds. They do not formalize the analytic sieve inputs or the asymptotic argument.
