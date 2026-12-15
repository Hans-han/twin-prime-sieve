# Removing a short band of least factors after switching the sieve

**Hans Han · Research draft · 15 December 2026**

Take $x/2<n\le x$, $Y=C_2 x/\log^2 x$ and $X=2Y$ as in
[the obstruction note](obstruction.md). Fix either sign. Count integers
with $n\pm2$ prime and either $n$ prime or $n=qr$ with $x^b<q<r$ prime
and $r>\sqrt x$. Write $T(b)$ for this count.

**Dyadic estimates.** For all sufficiently large $x$ the following
bounds follow from the sieve inputs below, independently of the ledger
discussed at the end.

| $b$ | Lower bound for $T(b)/Y$ |
|---:|---:|
| $0.275$ | $0.28318$ |
| $0.2925$ | $0.00137$ |
| $0.29258$ | $0.00009$ |

The estimates improve the constant at the original cutoff of
[the obstruction note](obstruction.md) and allow fewer small
obstructions. The semiprime alternative could account for the entire
lower bound. This does not prove a positive lower bound for twin primes.

## 1. Products to remove

Let $.27\le a\le b\le .31$. Consider either of two sets of products in
$(x/2,x]$ before testing $n\pm2$ for primality.

* In the two-factor set $n=qr$ with $q<r$ prime and $x^a<q\le x^b$.
* In the three-factor set $n=qrs$ with $x^a<q<r<s$ prime.

In units $x/(2\log x)$ their respective sizes tend to

$$
M_2(a,b)=\log\frac{(1-a)b}{a(1-b)},\qquad
M_3(a)=F_0(1/a)-1.
$$

Use partial summation over $q$ for the first and the rough number
calculation in [the obstruction note](obstruction.md) for the second,
where $F_0(s)=sF(s)/(2e^\gamma)$ and $f_0(s)=sf(s)/(2e^\gamma)$ for
the usual linear sieve functions. Repeated factors cost $O(x^{1-a})$.
Sections 2–4 show that **after testing** $n\pm2$ the corresponding
counts are bounded above by

$$
(\kappa M_j+o(1))Y,\qquad \kappa=3.32214. \tag{1}
$$

The ordinary upper sieve with exponent $D=3/5$ costs $2/D=10/3$.
We save a little by placing two specified primes in a single modulus
factor in a Type II estimate.

## 2. Two applications of Buchstab's identity

Let $S(z)$ count products with $n\pm2$ free of odd prime divisors below
$x^z$. Subscripts $p$ or $p,\ell$ also require these primes to divide
$n\pm2$. Write $t=\log_x p$, $u=\log_x\ell$, $v=t+u$, and

$$
H(v)=\min\{(1+v)/2,1-3v/2\},\qquad
U(d,z)=2F_0(d/z)/d,\qquad L(d,z)=2f_0(d/z)/d .
$$

Here $x^d$ is the residual sieve level after paying for the specified
primes. Normalize counts by $M_jY$ for positive mass. Each specified
prime supplies the additional measure $dt/t$ or $du/u$ by Mertens,
since the density is $g(p)=1/(p-1)$ and
$V(x^z)=\prod_{2<p<x^z}(1-g(p))\sim2C_2e^{-\gamma}/(z\log x)$.
Use limiting levels throughout with the margins in Section 3.

The desired count is at most

$$
S(D/3)=S(.10)-\sum_{.10\le t<D/3}S_p(t).
$$

Bound the first term by $U(D,.10)$ and subtract $L(D-t,t)$ inside
the integral. For $.10\le t<.18$, expand instead

$$
S_p(t)=S_p(.08)-\sum_{.08\le u<t}S_{p,\ell}(u)
$$

using $L(D-t,.08)$ and $U(D-v,u)$ respectively. The result is still
$2/D$ by the differential identities

$$
\partial_z U(d,z)=-L(d-z,z)/z,\qquad
\partial_z L(d,z)=-U(d-z,z)/z
$$

for $z\le d/3$ and $z\le d/2$ respectively. For $z>d/3$ one can
reduce the upper sieve cutoff to $d/3$ with the same $U(d,z)=2/d$.

Now on selected cells with $1/5<v<4/15$ replace the two-prime term
$U(D-v,u)$ by $U(h-v,u)$ for a cell-dependent $D<h\le H(v)$.
The other terms keep the original bound.

## 3. Justifying the levels and constants

Use [A. Pascadi, *On the exponents of distribution of primes and smooth
numbers*](https://arxiv.org/pdf/2505.00653), Definition 4.3, Propositions
4.4 and 5.2, and the classical linear sieve functions, as in
[J. Wu, §2](https://arxiv.org/pdf/0705.1652#page=5).

Take a margin $\eta>0$ off the total levels $D,h$ and use
$(D-\eta)/3$ in the first Buchstab endpoint. The modified cells
form a fixed finite family strictly inside $1/5<v<4/15$, so take
$\eta$ sufficiently small that $h-\eta-v>1/3$ there.
Use $0<\delta_0<\min(10^{-5},\eta/50)$, $0<\sigma<\delta_0/100$ and
$0<\tau<\sigma/20$. First let $x\to\infty$, then $\tau\to0$, then
let the level margin tend to zero.

**Medium primes.** At residual level $x^d$ sieve primes in
$[x^\tau,x^z)$ by summing $\mu(e)$ over squarefree
$e=p_1\cdots p_k$, $p_1>\cdots>p_k$, subject to
$p_1\cdots p_{i-1}p_i^3\le x^d$ at odd $i$ (upper)
or even $i$ (lower). The lower is used with $z\le d/2$.
The sign of the first failed prefix in inclusion-exclusion proves the
pointwise bounds, since summing all its continuations gives that sign
times the indicator of no smaller hits. The upper expansion takes the
empty term and subtracts lower expansions for first prime
$p\le x^{d/3}$ at residual exponent $d-t$ and cutoff $t$.
The lower subtracts upper expansions for all allowed first primes.

For fixed $\tau$ and $x\to\infty$ replace each medium prime by $dt/t$
in the main terms. The depth is bounded in terms of $\tau$ and the
frequency of no hits in the independent density model tends to $\tau/z$
for $z\ge\tau$. Divide the two main terms by this frequency and write
them as $1+A(d,z)$ and $1-B(d,z)$. The recursions give

$$
\begin{aligned}
 A(d,z)&=z\int_\tau^z
 \left[\mathbf1_{t>d/3}+\mathbf1_{t\le d/3} B(d-t,t)\right]\frac{dt}{t^2},\\
 B(d,z)&=z\int_\tau^z A(d-t,t)\frac{dt}{t^2}.
\end{aligned}
$$

Both are nonnegative. Replacing $A,B$ by $F(d/z)-1,1-f(d/z)$ and the
lower endpoint by zero gives equalities by the differential recurrences
and the usual rapid convergence of $F,f$ to 1. These majorants are
nonnegative by the linear sieve applied to the independent model.
Finite-depth induction thus bounds $A,B$ by these majorants, giving
the required one-sided main terms. The specified primes are handled
by the same finite-dimensional Riemann limits.

**Small primes.** Initially multiply each signed medium term by the
exact indicator of no hits below $x^\tau$. For a positive contribution
to an upper bound take the following upper approximation, for a negative
contribution the lower one, and reverse for a lower bound.
As in [the moment calculation](resolution.md), group odd primes by
$[x^{\tau 2^{-i-1}},x^{\tau 2^{-i}})$ for $i\ge0$.
Use even Bonferroni truncations $U_i$ of orders $2J+2i$,
$J=\lfloor\sigma/(8\tau)\rfloor$, and the next odd ones $L_i$.
An upper bound is $\prod U_i$. Subtracting
$\sum_i (U_i-L_i)\prod_{j\ne i}U_j$ gives a lower bound by telescoping,
since each true indicator is between $0$ and $U_i$.
Coefficients have absolute value at most 1 by disjoint supports.
Small moduli are at most $x^{\tau(4J+6)}\le x^\sigma$.
The relative errors of the main terms are
$O(\sum_i C^{2J+2i+1}/(2J+2i+1)!)$ for an absolute $C$, by the
bounded harmonic sums and positive uniform lower bounds for the
group density products. This is $o(\tau^A)$ for every fixed $A$.
Absolute medium main terms sum to $O(1/\tau)$ by the Euler product,
and normalization costs $O(1/\tau)$ more, so this error is negligible.

**Distribution on products.** In Pascadi's Proposition 4.4 take the
smallest prime $q$ of the original product as the variable of dyadic
size $N$, so $x^{.27}\ll N\le x^{1/3}$. Its prime indicator on an
interval is rough and satisfies Definition 4.3 by Siegel–Walfisz and
the trivial progression bound for large moduli. Auxiliary coprimality
with $d'$ removes at most the divisor count of $d'$ primes.
The other variable consists of a prime or an ordered pair of primes
in separate intervals and has bounded coefficients. The sequence
factors exceed the modulus primes. Use residue $\mp2$ for odd moduli.

For the unmodified terms the medium primes **including** the specified
ones belong to Pascadi's upper support
$\mathcal D^+(x^{3/5-50\delta_0})$. Indeed $p^3\le x^{D-\eta}$
and prepending one prime to a lower tuple or two to an upper tuple
puts the residual tests in the odd positions.
Proposition 5.2 splits the product into $d_1d_2d_3$ with

$$
d_1\le Nx^{-\delta_0},\quad
N^2d_2d_3^2\le x^{1-\delta_0},\quad
N^2d_2^5d_3^2\le x^{2-\delta_0}.
$$

For a modified term put $d_2=p\ell$ and distribute the residual
medium primes between capacities
$L_1=Nx^{-\delta_0}$ and $L_3=x^{h-\eta-v}/L_1$.
Both exceed 1. Insert primes in descending order into any slot where
they fit. If neither fits, the previous product times the square of the
next prime exceeds $L_1L_3$, impossible by the odd support tests for
odd indices and the preceding odd test for even indices. Consequently

$$
N^2d_2d_3^2\le x^{2h-v-2\eta+2\delta_0},\qquad
N^2d_2^5d_3^2\le x^{2h+3v-2\eta+2\delta_0}.
$$

Use $2h-v\le1$ and $2h+3v\le2$.
In both arguments attach the small-prime modulus to the third factor.
The remaining margins suffice for Proposition 4.4, equation (4.15),
with parameter $\delta_0/100$.

**Separation of variables.** Split the original product variables
and all specified and medium primes into multiplicative intervals of
ratio $1+\log^{-B}x$, cutting at dyadic endpoints as needed.
There are only polylogarithmically many boxes for fixed $\tau,B$.
For the original products discard boxes crossing size, ordering or
fixed factor boundaries before sieving. The endpoints cost
$O(x\log^{-B}x+1)$ products, and a factor constrained to a relative
interval of width $O(\log^{-B}x)$ costs at most $O(x\log^{-B+2}x)$
products by fixing the other factors and summing their reciprocal
products. This covers two nearly equal factors. Discarded positions
cost $o(Y)$ even before testing.

For modulus tuples discard boxes crossing a support inequality,
ordering, marker-cell edge or prime cutoff. Their total harmonic
mass is $O_{\tau}(\log^{-B}x)$ because after fixing the other variables
one variable above $x^\tau$ lies in a relative interval of width
$O_\tau(\log^{-B}x)$. Use all integers for that variable and prime
harmonic sums for the rest. At modulus $d<x^{.64}$ there are
$O(x/d+1)$ products in one residue. Small moduli contribute at most
another logarithmic factor in harmonic mass, and reciprocal totients
cost at most a log factor. Take $B$ sufficiently large so both actual
and expected costs of crossings are $o(Y)$.

In a retained box use the assignment of medium and specified prime
positions to modulus factors from one representative. The bounds
persist throughout the box with the spare margins. Prime intervals
are ordered and disjoint, and the small-prime part uniquely recoverable.
Each factor therefore carries an independent 1-bounded coefficient.
Split these factors and the cofactor of $q$ into dyadic intervals.
Proposition 4.4 with arbitrary logarithmic saving absorbs the number
of boxes. This completes the distribution step.

## 4. Integer lower bound for the saving

Set $G=4000$ and use cells $[i/G,(i+1)/G]\times[j/G,(j+1)/G]$
inside $.10\le t\le .18$, $.08\le u\le .15$, $j<i$. Put
$v_0=(i+j)/G$, $v_1=v_0+2/G$ and
$h_*=\min((1+v_0)/2,1-3v_1/2)$. If $h_*>D$, divide $[D,h_*]$
into eight equal pieces. Keep the initial pieces $[V,W]$ with
$s=(W-v_0)/(j/G)\le4$. Take $h$ to be the last retained endpoint,
or $D$ if none. All retained cells have $1/5<v_0<v_1<4/15$.
The partial pieces only evaluate one difference by telescoping.

For $r=d/u$ one has
$-\partial_d U(d,u)=2(F_0(r)-rF_0'(r))/d^2$.
The bracket is 1 up to 3 and decreasing from 3 to 4, since
$F_0'(r)=\log(r-2)/(r-1)$ has nonnegative derivative there.
A lower bound at the worst argument $s$ is 1 for $s\le3$ and,
for $s=3+w\in[3,4]$,

$$
A(s)=1+\frac{w^2}{12}
-\frac{s\,w(2+w)}{2(1+w)(s-1)}.
$$

Indeed integrate $\log(1+y)/(2+y)\ge y/6$ to bound $F_0$ below.
The trapezoid upper bound on $\int_0^w (1+y)^{-1}dy$ gives the
subtracted term. It is at most 1 since $s w\le2(1+w)$.
Thus each piece contributes at least

$$
\frac{2A(s)}{(i+1)(j+1)}
\left(\frac1{V-v_0}-\frac1{W-v_0}\right),
$$

where $A=1$ below 3. The factors $(i+1)(j+1)$ use the minimum of the
density $1/(tu)$ times the cell area. The verifier
[rough_switch.py](rough_switch.py) floors each of the 194280 terms
to units of $10^{-15}$ and obtains at least $0.011201450425071$.
Subtracting this from $10/3$ proves (1).

## 5. The dyadic lower bounds

Start with $n\pm2$ prime and $P^-(n)>x^{1/7}$. As in
[the obstruction note](obstruction.md) Wu's Lemmas 2.2 and 2.7
at level exponent $4/7$ give at least
$(\frac72 f_0(4)-o(1))Y=(\frac72\log 3-o(1))Y$.
Both reduced residues $2,-2$ are allowed.

Remove the first divisor of $n$ for exponents $1/7<t\le a<2/7$.
At each $t$ use residual level $x^{H(t)-t-o(1)}$ in the limiting
sense and the upper linear sieve with cutoff no larger than
$x^{(H(t)-t)/3}$. Since $H(t)-t\le3t$, the limiting cost per
$dt/t$ is $2/(H(t)-t)$.

Here are details extending [the marked factor argument](marked.md)
from $.26$ to each fixed $a<2/7$. Only a prime marker is needed.
Keep the notation of Section 2 of that note, with
$h=H(t)-\eta$ for $0<\eta$ sufficiently small that $h>2t$ throughout.
Use that note's split when $N/y^{2\delta}\le L=x^{h-t}$.
Otherwise factor the well-factorable residual weight at capacities

$$
L'_1=N/(x^t y^{2\delta}),\qquad L'_2=x^h y^{2\delta}/N.
$$

These multiply to $L$ and both exceed 1 since
$N/y^{2\delta}>L>x^t$ and $N\le y^{.34}$. Attach the prime marker to
slot 1, using the constant 1 in slot 3 at argument 1 only.
The convolved coefficient is bounded by a fixed constant since a
number $\le x$ has at most seven distinct prime divisors $\ge x^{1/7}$.
Normalize by this constant. Now $Q_1\le N/y^{2\delta}$ and

$$
\begin{aligned}
N^2Q_2Q_3^2&\le N x^h y^{2\delta}\le y^{1-15\delta},\\
N^2Q_2^5Q_3^2&\le x^{5h}y^{10\delta}/N^3
 < x^{2h+3t}y^{4\delta}\le y^{2-40\delta}.
\end{aligned}
$$

The inequalities use $h\le5/8$, $2h+3t\le2-2\eta$,
$\delta<\eta/100$ and $x/y$ polylogarithmic.
All other steps of [the marked argument](marked.md), including
support restrictions on the well-factorable sieve weights, apply
unchanged. Use exponent cells with right endpoint $t$, lower
endpoint as an upper bound on the exponent of the sieve cutoff,
then let the mesh and margins tend to zero.

For $.27\le a<2/7$ the integrated cost is

$$
\int_{1/7}^{1/4}\frac{4\,dt}{t(1-t)}
 +\int_{1/4}^a\frac{2\,dt}{t(1-5t/2)}
 =4\log 2 + 2\log\frac{3a}{2-5a}.
$$

All remaining composites have two or three prime factors. Apply
(1) to remove the triples and the semiprimes whose smaller factor
is still $\le x^b$. The semiprimes with larger factor $\le\sqrt x$
are negligible **after the prime test** by the common-cutoff
calculation in [the obstruction note](obstruction.md), using Wu's
Lemma 2.9 for the square $(\sqrt x/2,\sqrt x]^2$ and either sign.
The cost of any one fixed endpoint prime is $O(x^{1-1/7})$.
We conclude

$$
\liminf_{x\to\infty}T(b)/Y\ge
\tfrac72\log3-4\log2-2\log\frac{3a}{2-5a}
-\kappa\{M_3(a)+M_2(a,b)\}.
$$

Use $a=.275$ for the first row and $.2805$ for the other two.
The rational verifier uses [twin_cert.py](twin_cert.py) for $F_0$
and positive series for the logarithms with a geometric tail.

## 6. Optional implication with an external hypothesis

Define $A(b;x)$ as the number of primes $p\le x$ with $n=p-2>1$,
$\Omega(n)\le2$ and $P^-(n)>n^b$.
A possible input is suggested by the $.296$ row of the
[ledger](https://zenodo.org/records/24441524/files/certify_ledger.py?download=1)
accompanying [Ratliff's version 4](https://zenodo.org/records/24441524).
We treat the following as an **unverified external hypothesis**, including
the normalization. The numerical verifier here does not establish it.

$$
\text{(R)}\qquad \liminf_{x\to\infty} A(.296;x)/X\ge .0766.
$$

For $.296\le b\le .31$ we independently obtain

$$
\limsup_{x\to\infty}\frac{A(.296;x)-A(b;x)}{X}
\le \kappa M_2(.296,b).
$$

Indeed the loss consists only of semiprimes. On each block $(y/2,y]$
their smaller factor belongs to $(y^{.296-\epsilon},y^b]$ for all
sufficiently large $y$, for any fixed $0<\epsilon<.01$. Use (1), then
sum the dyadic blocks from $x$ down to $\sqrt x$. The normalized weights
are bounded by a constant times $2^{-j}$ on block $y=2^{-j}x$ and
tend to $2^{-j-1}$. The remaining $O(\sqrt x)$ terms are negligible.
Let $\epsilon\to0$.

Thus **assuming (R)** the eventual lower bounds for $A(b;x)/X$ are
$.000178$ at $.300816$ and $.000004$ at $.300827$. These global
claims use a pointwise cutoff $n^b$ and impose no common $\sqrt x$
condition on the larger prime. They are separate from the dyadic
estimates above. No claim of priority or independent certification
of the external work is intended.
