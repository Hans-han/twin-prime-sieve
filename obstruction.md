# Many points with at most one obstructing prime

Put $a=11/40$, $D=4/7$, $x=6N+1$, $z=x^a$ and $I=\{k\in\mathbb Z:N/2<k\le N\}$. Write $n=6k+1$, $C_2=\prod_{\ell>2}(1-(\ell-1)^{-2})$ over primes, and $Y=C_2x/(\log x)^2=X/2$. Use $P^-$ for the least prime factor and $\Omega$ for the number of prime factors with multiplicity.

**Proposition.** For every sufficiently large $N$, at least $0.01598Y$ points of $I$ have $n-2$ prime and either

- $n$ prime, or
- $n=qr$ with $z<q\le r$ both prime.

In the second case exactly one prime $\ell$ with $\ell^2\le n$ divides $(6k-1)(6k+1)$, namely $q$. The conclusion also holds with the stronger requirement $r>\sqrt{x}$ in the second case. Thus the same bound works for the common cutoff $\ell^2\le x$. This is a consequence of classical sieve inputs. It gives no positive lower bound for the prime alternative alone.

## Proof

Use [J. Wu, *Chen's double sieve, Goldbach's conjecture and the twin prime problem*, §2, Lemmas 2.2, 2.7, 2.9 and 2.10](https://arxiv.org/pdf/0705.1652#page=5). Normalize the linear sieve functions by $f_0(s)=sf(s)/(2e^\gamma)$ and $F_0(s)=sF(s)/(2e^\gamma)$.

**Lower bound before separating the layers.** Count $n=p+2\in(x/2,x]$ with $p$ prime and $P^-(n)\ge z$. All these $n$ are $1\bmod 6$ for large $x$, since $p$ is coprime to 6 and $3\nmid n$. The endpoints differ from $k\in I$ by at most one point. Equality $z=q$ for a prime is impossible since $x^{11}=q^{40}$ has no integral solution. The odd sieve primes have local density $1/(\ell-1)$ and product $V(w)\sim 2C_2e^{-\gamma}/\log w$. Apply Wu's Lemma 2.2, lower bound (2.5), at level $Q=x^{D-\varepsilon}$ with $0<\varepsilon<D-2a=3/140$. Lemma 2.7 applies in residue $-2$ at both endpoints $x-2$ and $x/2-2$. Take the difference of the two progression counts **before** applying the lower sieve. The starting mass is $\operatorname{li}(x-2)-\operatorname{li}(x/2-2)\sim x/(2\log x)$. Either endpoint admits the nominal level with loss $\varepsilon/2$ for large $x$. A well-factorable weight of lower level remains well-factorable at the larger level by reducing the factors in any prescribed split. Let $x$ tend to infinity, then let the sieve error parameter and $\varepsilon$ tend to zero. The resulting count $R$ satisfies

$$
\liminf R/Y\ge S=\frac{2}{D}f_0(D/a)=\frac72\log(83/77).
$$

**Three factors.** Since $4a>1$, the only layer to subtract is $\Omega(n)=3$. Before testing $n-2$, its size is

$$
\left(M_3+o(1)\right)\frac{x}{2\log x},\qquad
M_3=F_0(1/a)-1=\int_3^{40/11}\frac{\log(t-2)}{t-1}\,dt.
$$

Indeed Lemma 2.10 at both endpoints with the same $z$ gives the total rough mass $B(1/a)$ in these units, where $B(v)=v\omega(v)=f_0(v)+F_0(v)$ by the differential recurrences. The prime mass is 1. The semiprime mass is $\int_a^{1/2} dt/(t(1-t))=\log((1-a)/a)=f_0(1/a)$ by the prime number theorem and partial summation over the smaller prime. The boundary band $\sqrt{x/2}<q\le\sqrt{x}$ costs $O(x/\log^2 x)$ before testing $n-2$.

For the three-factor count $R_3$ after the prime test we obtain

$$
\limsup R_3/Y\le U=\frac{2}{D}M_3 .
$$

Here are the details of the switching step. Apply Wu's upper sieve (2.4) to $n-2$ from the set of distinct $n$ in this layer. Keep level $Q=x^{D-\varepsilon}$ and use sieve limit $Q^{1/2}$. Every targeted prime $n-2$ exceeds this limit. For odd $d$ the progression for $n$ is $2\bmod d$, and the main density is $1/\varphi(d)$ for squarefree $d$. The estimates below justify this density and control the summed remainder.

1. For the progression estimates pass to ordered prime triples divided by $3!$. Products with a repeated factor occur $O(x^{1-a})$ times. In a sum over moduli the actual progression contribution of each such product is at most $\tau(n-2)=x^{o(1)}$ and the expected contribution is $O(\log x)$. This costs $o(Y)$ even after summation.
2. Use multiplicative intervals of ratio $1+(\log x)^{-10}$ starting at $z$. Take all product boxes meeting $(x/2,x]$. Boundary overflow lies within $O(x/\log^{10}x)$ of either endpoint. To bound its total progression error one may sum $O(x/(d\log^{10}x)+1)$ over $d\le Q$, since each integer has at most six representations. The expected sum is also $o(Y)$. Whole boxes therefore suffice.
3. Write short intervals as differences of prefixes, and split each prefix into dyadic intervals down to a factor $x^{-\kappa}$ of its original endpoint with $0<\kappa<\min(a/4,\varepsilon/20)$. Terms omitted from a box have product $O(x^{1-\kappa})$, with total actual and expected cost $O((x^{1-\kappa}+Q)\log^{O(1)}x)$ over all boxes. For each retained dyadic box let $T$ be the product of the three lower endpoints. Then $T\gg x^{1-3\kappa}$, $T\ll x$, and the three exponents relative to $T$ sum to 1 and each exceeds $a/2$ for large $x$. We have $Q\le T^{D-\varepsilon/2}$. Wu's Lemma 2.9 applies with $r=3$, residue 2 and fixed lower exponent bound, giving arbitrary logarithmic savings. There are only polylogarithmically many boxes.
4. The main term in Lemma 2.9 imposes coprimality with $d$. One may remove this restriction on the original boxes after recombination. Each prime factor $v\ge z$ costs at most $\sum_{d\le Q,\ v\mid d}1/\varphi(d)\ll (\log x)/v$ per product. The total is $o(Y)$. The discarded dyadic tails above satisfy the same crude error estimate for the coprime main term.

For both sieve applications the restriction to moduli dividing the odd sifted product can be imposed on each well-factorable weight. The prime support restriction is a completely multiplicative twist bounded by 1. For squarefreeness expand $\mu^2(d)=\sum_{m^2\mid d}\mu(m)$ and truncate at $m\le(\log x)^B$. For any one progression sum above, the tail in absolute value is bounded by

$$
\ll\sum_{m>(\log x)^B}\sum_{d\le Q,\ m^2\mid d}\left(\frac{x\log^{O(1)}x}{d}+1\right)
\ll(x\log^{O(1)}x+Q)(\log x)^{-B}.
$$

Choose $B$ to absorb the number of boxes. For retained squarefree $m$, the indicator $m^2\mid d$ is a superposition of completely multiplicative twists with total variation at most $3^{\omega(m)}\le m^2$ by multiplying, over $v\mid m$, the identities $\mathbf1_{j\ge2}=1-\int_{|u|=1}(1+u^{-1})u^j\,d\nu(u)$ with $j=v_v(d)$ and normalized arc measure $\nu$. A completely multiplicative twist of modulus at most 1 preserves every factorization. Arbitrary log savings in Lemmas 2.7 and 2.9 absorb this cost.

Now $F(2)=e^\gamma$ and $V(Q^{1/2})F(2)\sim 4C_2/((D-\varepsilon)\log x)$. Multiplication by the layer size and passage to the same limits prove the claimed bound on $R_3$.

**Optional common cutoff.** For $qr>x/2$ with $q\le r\le\sqrt x$ both primes lie in $(\sqrt x/2,\sqrt x]$. The entire dyadic square has $O(x/\log^2 x)$ products before the test. Apply the preceding upper sieve to all products in the square, using Lemma 2.9 now with $r=2$, $T=x/4$ and both exponents $1/2$. Repeated products are negligible by the same divisor bound. This costs $O(x/\log^3 x)=o(Y)$ after the test. The step is unnecessary for the pointwise cutoff.

**Constant.** The rational enclosures in `twin_cert.py` suffice directly.

```python
from twin_cert import D, Q, f, F, value
a = Q(11, 40)
lower = 2 / D * (value(f, D/a)[0] - value(F, 1/a)[1] + 1)
assert lower > Q('0.01598477')
```

Thus $\liminf (R-R_3)/Y\ge S-U>0.01598477$, giving the stated slightly smaller eventual constant.

## Interpretation

At the true residues let $q$ obstruct $k$ if $q\mid(6k-1)(6k+1)$ and $q$ satisfies the chosen square cutoff. If the interval has no twin pair, the proposition supplies at least $0.01598Y$ points with a unique obstruction. For each such $q>5$, changing just its coordinate from $k$ to $k+1$ in the two local congruences frees every corresponding point, since $6k+1\equiv0\pmod q$ implies $6(k+1)-1\equiv4$ and $6(k+1)+1\equiv6\pmod q$. This change concerns the congruence model. It does not turn $6k+1$ into a prime.

## A binary probability space

Keep all primes up to $z$ fixed. For every $z<q\le\sqrt x$ choose an independent bit $\epsilon_q$ with probability $t$ of 1, $0<t<1$. At this coordinate alone test whether $q$ divides $(6(k+\epsilon_q)-1)(6(k+\epsilon_q)+1)$. Use the original eligibility rule $q^2\le 6k+1$ regardless of the bit. Write $Z$ for the number of positions left uncovered.

Each point of the proposition needs at most one bit set to 1 to escape its original obstruction. It needs at most six other bits set to 0 since the new divisors come from $n+4$ and $n+6$, each with at most three distinct prime factors exceeding $x^{11/40}$. The two requirements are disjoint. Thus for large $x$,

$$
\mathbb E Z\ \ge\ B_t=0.01598\,t(1-t)^6Y,\qquad
\Pr(Z\le B_t/2)\le
\exp\left(-\frac{(1-\log 2)B_t}{8\lceil N/z\rceil}\right).
$$

For the second inequality, let $F$ count surviving points of the proposition only, with indicators $I_j$. A bit occurs in at most $K=4\lceil N/z\rceil$ indicators by the four possible residues. For $s>0$ integrate one bit at a time in the product of the factors $\exp(-s I_j/K)$. Apply Hölder with $K$ slots at each step, padding by 1 as needed. Each affected factor is replaced by its conditional $L^K$ norm in this coordinate, so iteration gives

$$
\mathbb E e^{-sF/K}\le \prod_j(\mathbb E e^{-sI_j})^{1/K}
\le \exp((e^{-s}-1)\mathbb EF/K).
$$

Take $s=\log 2$, use Markov's inequality and $Z\ge F$. For example with $t=1/7$ the probability of full coverage is at most $\exp(-\Omega(x^{0.275}/\log^2 x))$. This is a statement about the specified independent bits.

**Why the original configuration remains difficult.** All bits zero is one fixed outcome. Moreover a single simultaneous integer translation $h$ encoding the bits by the Chinese remainder theorem must satisfy $q\mid h(h-1)$ for every prime $5\le q\le\sqrt x$. A nontrivial bit pattern rules out $h=0$, and the fixed small primes rule out $h=1$. Hence $|h|(|h|+1)$ is at least the product of all these primes. There is no inference that a randomly uncovered position corresponds to a true twin pair nearby.
