# A two-prime correction to the upper bound for K

For the same composite sample and the same exponents $a=0.118$ and $b=0.221$, using the older outward rounding for the baseline alone gives

$$
\boxed{\displaystyle \limsup_{x\to\infty} K(x)\le 1.559628229770.}
$$

The [main note](argument.md) combines this same correction with sharper enclosures and an improved marked estimate. The sufficient condition for twin primes still requires a result about the lower limit of $K$.

## Setup and the correction

Write $D=4/7$, $c=0.313$, $X=2C_2 x/(\log x)^2$ with $C_2$ the twin prime constant. All integers $n$ considered here are at most $x$ and have no prime divisor below $x^a$. A **marked** prime lies in $[x^a,x^b)$. Let $N=N(n)$ count the marked prime factors with multiplicity and put

$$
W=1-N/2,\qquad w=\max(W,0),\qquad g=w-W=(N/2-1)_+ .
$$

Let $R$ count the integers under consideration for which $n-2$ is an odd prime. Write $\sum_R$ for a sum over these integers and $A=\sum_R N/2$. The baseline estimates use

$$
S+o(1)\le R/X\le H+o(1),\qquad V+o(1)\le A/X\le U+o(1).
$$

Here $(S,H)=2(f_0,F_0)(D/a)/D$ and
$(V,U)=\int_a^b (f_0,F_0)((D-t)/a)\,dt/[t(D-t)]$,
where $f_0(s)=sf(s)/(2e^\gamma)$ and $F_0(s)=sF(s)/(2e^\gamma)$ are the normalized linear sieve functions. Let $M$ be the leading coefficient of $\sum_{n\ {\rm composite}}w(n)$ and $J$ that of $\sum_n g(n)$, both in units of $x/\log x$, **without** the restriction on $n-2$. By definition of $K$, the composite part of $\sum_R w$ equals $(M+o(1))K(x)X$. The bound $R/X=O(1)$ and $M>0$ give $K(x)=O(1)$.

Let $P=P(n)$ count the unordered pairs of **distinct** marked primes $q,r$ dividing $n$ with $qr\le x^c$. Define

$$
h=(g-P/6)_+,\qquad e=\mathbf{1}_{N\ge 3}(P/6-g)_+ .
$$

The pointwise identities and inequality we use are

$$
h=g-\tfrac16\mathbf{1}_{N\ge3}P+e,\qquad
w\le W+P/6+h.
$$

For $N\le2$ the quantity $h$ vanishes. For $N=3,4$ we have $P/6\le\binom{N}{2}/6=g$. Consequently $e$ only occurs at $5\le N\le8$. The cost of the term $P/6$ includes pairs with $N=2$. The saving will come from the unrestricted mass of pairs with $N\ge3$.

Square divisors can be dropped in any main-term calculation. The number of affected integers is at most $\sum_{m\ge x^a} x/m^2=O(x^{1-a})$, and all weights are bounded since $9a>1$.

## Sieve bound for the pair term

Write $t=\log q/\log x$, $u=\log r/\log x$, $v=t+u$. Our triangle is $t,u\ge a$, $v\le c$. The upper cutoff $b$ is automatic since $c-a=0.195<b$. We prove

$$
\frac1X\sum_R P\ \le\
T+o(1),\qquad
T=\int_{2a}^{c}\frac{2}{D-v}\log\left(\frac{v-a}{a}\right)\frac{dv}{v}.
$$

Use [J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*](https://arxiv.org/pdf/0705.1652), Lemmas 2.1, 2.2 and 2.7. Formula (11.5) there uses the two-prime convolution on the lower-sieve side. We give the details for the upper sieve here.

Cover the triangle by disjoint cells of a fixed fine rectangular grid, taking every cell meeting it and keeping the lower limits $t,u\ge a$. We may count ordered pairs, including the diagonal with the condition $q^2\mid n$, and divide by two. The extra diagonal is nonnegative and negligible. In a cell with upper endpoints $t_1,u_1$, use the common sieve level and sieve limit

$$
Q=x^{D-t_1-u_1-\epsilon},\qquad z=x^a .
$$

With small enough fixed mesh and $\epsilon>0$ we have

$$
2a<D-t_1-u_1-\epsilon<3a,\qquad
\max(t_1,u_1)<D-t_1-u_1-\epsilon .
$$

Indeed $D-c>2a$, $D-2a<3a$ and $c-a<D-c$. Thus $z<\sqrt Q$ as required by Lemma 2.2, and $2<\log Q/\log z<3$ gives $F_0=1$.

Apply the upper sieve to the multiset of $(p+2)/(qr)$ with $p\le x-2$ an odd prime and $qr\mid p+2$. For each odd sieve modulus $d$ supported on primes below $z$, the congruence is $p\equiv-2\pmod{dqr}$ and $(d,qr)=1$. The density for an odd sieve prime $\ell$ is $1/(\ell-1)$. The unsieved main term is $\operatorname{li}(x-2)\sum_{q,r}1/\varphi(qr)$. For $q\ne r$ the denominator factors as $(q-1)(r-1)$, and the diagonal has reciprocal mass $O(x^{-a})$.

For each well-factorable remainder weight of level $Q$ and order one, convolve first with the characteristic function of primes in the $q$ interval and then with its counterpart in the $r$ interval. Lemma 2.1 applies twice because $x^{t_1}\le Q$ and $x^{u_1}\le Qx^{t_1}$. The resulting weight has order three and level $Qx^{t_1+u_1}=x^{D-\epsilon}$. Lemma 2.7 for the fixed residue $-2$ gives arbitrary logarithmic savings. The scale $x-2$ can absorb the change of level by using $\epsilon/2$ in that lemma and enlarging the nominal level. A well-factorable weight at a smaller level remains so at the larger level, since the two factors of any larger split can be reduced to a split of the original level. Both prime intervals are needed in this argument. The product $qr$ itself can exceed $x^{2/7}$.

For completeness, the restriction $d\mid\prod_{2<\ell<z}\ell$ in Lemma 2.2 can be imposed even if only the unrestricted well-factorable weight is given. Restricting the prime support of $d$ is a completely multiplicative twist of modulus at most one, which preserves each factorization. For squarefreeness expand $\mu^2(d)=\sum_{m^2\mid d}\mu(m)$ and truncate at $m\le L_0=(\log x)^B$ for a sufficiently large fixed $B$. The tail is bounded in absolute value by

$$
\ll \sum_{m>L_0}\ \sum_{\substack{d\le Q\\m^2\mid d}}\ \sum_{q,r}
\left(\frac{x(\log x)^{O(1)}}{dqr}+1\right)
\ll \frac{x(\log x)^{O(1)}+Qx^{t_1+u_1}}{L_0}=o(X).
$$

For a squarefree $m\le L_0$, the condition $m^2\mid d$ is a superposition of completely multiplicative twists of total variation at most $3^{\omega_{\rm pf}(m)}\le m^2$, where $\omega_{\rm pf}$ counts distinct prime divisors. Indeed for each $\ell\mid m$ and $j=v_\ell(d)$ use
$\mathbf{1}_{j\ge2}=1-\int_{|z'|=1}(1+(z')^{-1})(z')^j\,d\nu(z')$
with normalized arc measure $\nu$. Multiply these identities and apply Lemma 2.7 to each twisted convolution. The fixed power of $\log x$ lost on summing over $m$ is absorbed by choosing the saving in that lemma. This argument only concerns the error term.

The sieve product is asymptotic to $2C_2 e^{-\gamma}/\log z$. After normalizing by $X$, the upper-sieve coefficient in the cell is therefore $2/(D-t_1-u_1-\epsilon)$ times the reciprocal mass of the ordered primes. Partial summation gives the limiting measure $dt\,du/(tu)$. First let $x$ tend to infinity with the grid and margins fixed. Then send the sieve error parameter, mesh and $\epsilon$ to zero. The boundary cells have vanishing area. For either integral in this note the reduction to one variable uses

$$
\frac12\int_{\substack{t,u\ge a\\t+u\le c}}
G(t+u)\frac{dt\,du}{tu}
=\int_{2a}^c G(v)\log\left(\frac{v-a}{a}\right)\frac{dv}{v}.
$$

This proves the asserted bound for $T$.

## How much mass can be removed from the switched sum?

Put $B(y)=y\omega(y)$ with $\omega$ the Buchstab function. For each marked pair the condition $N\ge3$ means that its cofactor is $x^a$-rough and has at least one prime divisor below $x^b$. Its exact unrestricted count is

$$
\Phi(x/(qr),x^a)-\Phi(x/(qr),x^b),
$$

where $\Phi(y,z)$ counts positive integers at most $y$ without a prime divisor below $z$. Here $1-v\ge1-c>b$, so both Buchstab estimates are uniform on compact intervals away from the endpoint $1$. Partial summation over the marked primes gives

$$
\sum_n\mathbf{1}_{N\ge3}P=(L+o(1))\,x/\log x,
\qquad
L=\int_{2a}^c
\frac{B((1-v)/a)-B((1-v)/b)}{1-v}
\log\left(\frac{v-a}{a}\right)\frac{dv}{v}.
$$

Since $h$ is nonnegative and supported on $N\ge3$, the same switching estimate as for $g$ applies, using Wu's Lemmas 2.9 and 2.2 on the fixed prime-factor layers. All prime factors are at least $x^a$, there are at most eight of them, and $3a>D/2$ ensures the primes $n-2$ being counted exceed the switching sieve limit. The new boundaries in the multiplicative boxes are $qr=x^c$. If the side ratios are $1+\delta$ with $\delta=(\log x)^{-10}$, a crossing box has a divisor $m=qr$ in $x^c[1-O(\delta),1+O(\delta)]$. Summing $x/m$ over the **integers** in that interval gives $O(x\delta+x^{1-c})=o(X)$. There are only a bounded number of pairs per integer. We can take the supremum of $h$ in each box without changing the main term. Ordering the factors and dividing by the factorials for the marked and unmarked groups is valid because $P$ is symmetric within each group.

It remains to bound the excess mass $\sum_n e\le(E+o(1))x/\log x$. With that estimate we have

$$
\frac1X\sum_R h
\le \frac72\left(J-\frac L6+E\right)+o(1).
$$

## The four possible excess layers

On the layer $N=k\ge5$ we have
$e\le \binom{k}{2}/6-(k/2-1)=(k-3)(k-4)/12$.
Let $m_k$ bound the coefficient of $x/\log x$ in the count on this layer with $e>0$. Then we may take

$$
E=\sum_{k=5}^8\frac{(k-3)(k-4)}{12}\,m_k .
$$

For $k=5,6$ at most one further prime can occur, since $5a+2b>1$. For a fixed ordered list of $k$ marked primes with exponents $t_i$, put $s=\sum_i t_i$. An extra prime has to lie in $[x^b,x^{1-s}]$, so it requires $s\le1-b$. In that range the prime number theorem bounds its count by
$(1+o(1))x^{1-s}/(b\log x)$ uniformly. On summation this gives the measure $\prod_i(dt_i/t_i)/(b\,k!)$ for an upper bound, after dividing by permutations. The cases with no extra prime are handled separately below.

### Five marked primes

Positive excess requires $P=10$, so all ten pair sums satisfy $t_i+t_j\le c$. Adding these inequalities gives $s\le5c/2<1$. Products without an extra prime thus contribute at most $x^{5c/2}=o(x/\log x)$ integers.

Set $z_i=\log(t_i/a)$ and $\ell=\log(c/(2a))$. By the arithmetic and geometric mean inequality, $z_i+z_j\le2\ell$ for every pair. The volume where all $z_i\le\ell$ is at most $\ell^5$. If the largest coordinate is $y>\ell$, each of the four others is at most $2\ell-y$. This adds at most $5\int_\ell^{2\ell}(2\ell-y)^4\,dy=\ell^5$. Since $dt_i/t_i=dz_i$, a valid bound is

$$
m_5=\frac{2\ell^5}{5!\,b}.
$$

### Six marked primes

Positive excess requires $P\ge13$. The graph on six marked primes containing the allowed pairs lacks at most two edges. Among the 15 perfect matchings of the complete graph, each deleted edge spoils only three. At least one perfect matching survives and its three inequalities cover **all six** marked primes. Thus $s\le3c<1$, and once again products without an extra prime are negligible.

An extra prime still requires $s\le1-b$. Bounding each $1/t_i$ by $1/a$ gives a simplex in six variables $t_i-a\ge0$ with sum at most $1-6a-b$. Its volume is $(1-6a-b)^6/6!$. Including the permutation factor and the extra prime gives

$$
m_6=\frac{(1-6a-b)^6}{(6!)^2a^6b}.
$$

### Seven or eight marked primes

Here $7a+b>1$, so no extra prime is possible. Sum over the first $k-1$ ordered prime factors and use the prime number theorem for the last prime, whose upper bound must be at least $x^a$. Bounding all $k$ reciprocal exponents by $1/a$ and dropping the pair constraints gives

$$
m_k=\frac{(1-ka)^{k-1}}{(k-1)!\,k!\,a^k},\qquad k=7,8.
$$

The simplex now has dimension $k-1$ because the last prime has already been counted. In each layer, discarding tuples with repeated prime factors before dividing by $k!$ costs $O(x^{1-a})$ up to a bounded multiplicity.

## Combining the estimates

Define $I=(7/2)L-T$. The pointwise bound on $w$ and the two sieve estimates give

$$
\begin{aligned}
MK(x)
&\le (R-A)/X+\frac{1}{6X}\sum_R P+\frac1X\sum_R h+o(1)\\
&\le H-V+\tfrac72J-\left(\tfrac16 I-\tfrac72 E\right)+o(1).
\end{aligned}
$$

The constants used for the baseline are $H\le4.770767004$, $V\ge1.368645752$, $J\le0.072062496$ and $M\ge2.337318429$. The separate [Python certificate](pair_bound.py) gives the following outward-rounded bounds.

| Quantity | Certified bound |
| --- | ---: |
| $I$ | $\ge 0.054935468634$ |
| $E$ | $\le 0.000046779220$ |
| $I/6-7E/2$ | $\ge 0.008992184169$ |
| $\limsup K$ | $\le 1.559628229770$ |

The final two bounds use the unrounded rational values. The certificate encloses $B$ on a mesh of step $10^{-5}$ by the recurrence $B(y)=1$ on $[1,2]$ and $B'(y)=B(y-1)/(y-1)$ for $y>2$. It takes opposite endpoints for numerator and denominator in each derivative bound. On each integration cell it bounds $B((1-v)/a)$ from below and $B((1-v)/b)$ from above by monotonicity, and verifies positivity of both their difference and the full bracket multiplying the logarithm. The logarithm uses the first six terms of $2\operatorname{arctanh}(1-2a/v)$ at the left endpoint. For the upper bound on $\ell$ in $m_5$ it includes a geometric bound on the tail of the same series at $v=c$.

A simpler check replaces $1/6$ by $3/28$. For every $3\le k\le8$, $(3/28)\binom{k}{2}\le k/2-1$, so no excess term is needed. This gives $\limsup K\le1.560957206201$ without any of the four layer estimates.
