# A second marked prime in the lower bound

**Hans Han · Research draft · 15 December 2026**

With the same definitions and inputs as Sections 1–5 of
[the switching argument](rough_switch.md), for either sign the following
bounds hold for sufficiently large $x$. They retain $r>\sqrt x$ and
do not use hypothesis (R).

| $b$ | Lower bound for $T(b)/Y$ |
|---:|---:|
| $.275$ | $.33988$ |
| $.296$ | $.00208$ |
| $.2961$ | $.00048$ |

Here is the extra step in Section 5. Start the lower sieve at $.10$
instead of $1/7$. In the first-divisor removal use total exponent
$E(t)=\max(4/7,H(t))$ for $.10\le t\le a<2/7$. The support argument below handles the range below $1/7$. The initial lower constant minus
the integral of $U(E(t)-t,t)\,dt/t$ gives exactly the previous
bound by the differential recurrence on $[.10,1/7]$.

For $.10\le t<.20$ expand the removal for the prime $p=x^t$
by Buchstab once again. Upper sieve the term with residual cutoff
$.07$, then subtract the lower bound for the primes $\ell=x^u$,
$.07\le u<t$. At the old total level the result is

$$
U(E(t)-t,.07)-
\int_{.07}^t L(E(t)-t-u,u)\,\frac{du}{u}
=U(E(t)-t,t).
$$

Use zero when the lower argument is at most 2. For the baseline on
$t<1/7$, the residual upper weights after $p$ and lower weights after
$p,\ell$ together with the specified primes lie in the lower support
at $D_0=4/7$: the first prime satisfies $2t\le D_0$, the second
$t+3u\le D_0$, and the other parity tests shift as required.
One can use the medium-prime construction in Section 3 of
[the switching argument](rough_switch.md) with these lower tuples.
They split greedily into two prescribed factors by the square tests
in Pascadi's Definition 5.1. For prime distribution use Wu's Lemma
2.7 on each box, since for every split the ordered distinct prime
positions can be grouped into two 1-bounded coefficients.
Give the small-prime modulus to the larger slot, reserving a margin
in the level for it and box variation. For $t\ge1/7$ keep $p$ separate
and do this with the residual upper support at $E(t)-t$. Indeed a
nonzero lower term requires $3u<E(t)-t$. Use the
marked estimate in place of Wu's lemma. More precisely for either
split first reserve a factor $x^{2\sigma}$ in the larger slot, shrink
both remaining nontrivial capacities by a factor $x^\sigma$ down to
a minimum of 1, and work with an initial level margin exceeding
$5\sigma$. Greedy placement at a representative now works on the whole
box. A capacity reduced to 1 carries no medium prime. This gives
well-factorability independently for every split even when the
assignment changes with the split. All boundary costs are as in
Section 3 with integer counts as upper bounds.

On selected cells replace the lower term by $L(h-t-u,u)$ at the
larger total exponent $h\le H(t+u)$ with $1/7<t+u<2/7$.
This uses the extended marked estimate of Section 5 with $p\ell$
in place of a prime. The marker is 1-bounded on ordered disjoint
prime intervals. In the alternate split its convolution coefficient
remains bounded since both primes exceed or equal $x^{.07}$, so a
number up to $x$ has at most 15 candidate prime divisors. The residual
lower sieve uses ordinary well-factorable weights. Subdivide into
arbitrarily fine exponent cells inside each fixed cell before taking
the level margins to zero, so cutoff, marker and level exponents
converge to the indicated values. The sign is favorable because the
second prime restores points subtracted during the first removal.

## Integer certificate

Set $G=3500$, $m=12$. Use cells $[i/G,(i+1)/G]\times[j/G,(j+1)/G]$
inside $.10\le t\le .20$, $.07\le u\le .15$, $j<i$.
Write $v_0=(i+j)/G$, $v_1=v_0+2/G$, $u_1=(j+1)/G$.
Require $v_1<2/7$. Set

$$
B=\max(4/7,(1+(i+1)/G)/2,v_1+2u_1),\qquad
H_*=\min((1+v_0)/2,1-3v_1/2).
$$

If $H_*>B$ then $v_0>1/7$. Split $[B,H_*]$ into $m$ equal pieces
$[V,W]$ and keep the initial pieces with $s=(W-v_0)/(j/G)\le4.5$.
Choose $h$ as the last retained endpoint. Without a retained piece
keep the baseline.

For $r=d/u\in[2,4.5]$,

$$
\partial_d L(d,u)=\frac2{d^2}
\left(\frac r{r-1}F_0(r-1)-f_0(r)\right).
$$

Here $F_0(r-1)\ge1$ and
$f_0(r)\le\log(r-1)+(r-4)_+^3/36$, since
$F_0(3+y)\le1+y^2/4$ for $0\le y\le.5$ by integrating
$\log(1+y)/(2+y)\le y/2$. Thus the bracket is at least

$$
C(s)=\frac{s}{s-1}-2z-\frac{2z^3}{3(1-z^2)}
-\frac{(s-4)_+^3}{36},\qquad z=(s-2)/s.
$$

Use the positive series for $2\operatorname{atanh}(z)=\log(s-1)$
and a geometric tail. This bound decreases and is positive at $4.5$,
so the approach to $B$ from the old level also loses nothing.
The saving from a piece is at least

$$
\frac{2 C(s)}{(i+1)(j+1)}
\left(\frac1{V-v_0}-\frac1{W-v_0}\right).
$$

[second_marker.py](second_marker.py) rounds the 449884 contributions
down individually to $10^{-15}$, giving at least $.056695348514588$
to add to the previous lower constant. Use $a=.275$ in the first
row and $a=.2805$ in the other two. All three statements still
permit every counted integer to be a semiprime.
