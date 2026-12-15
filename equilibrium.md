# Sharp moment obstruction from two adjacent cells

**Hans Han · Research draft · 15 December 2026**

Let $x=6N+1$, $\lambda=2\log\log x$, $B=N e^{-\lambda}$. Use the [histogram](width_switch.md) of the total number of prime factors counted on the two sides of $6k$, for $N/2<k\le N$. For each $r$ retain the maximum allowed index $H$ (the actual maximum) and the binomial moments of orders $0,\ldots,r$. Among nonnegative integer histograms with these data, let $W_r$ be the range length at zero and $r_*$ the first order giving $W_r\le B/\lambda$.

**Theorem 1.** For each fixed $P\ge0$ there is a constant $K_P$ such that for all sufficiently large $N$, at every order

$$
r\le m\lambda-K_P\log\lambda,\qquad 1.68286874468<m<1.68286874470,
$$

every integer from $0$ through $\lfloor B\lambda^P\rfloor$ is a possible count at zero. In particular

$$
m\lambda-O(\log\lambda)\le r_*\le 2\lambda+O(\sqrt{\lambda\log\lambda}).
$$

The upper estimate follows from [the Charlier polynomial bound, §2](resolution.md) with parameter $1+3\sqrt{\log\lambda}$ so its error is $o(B/\lambda)$. The lower coefficient in units of $\log\log x$ improves from $3.236$ to $2m=3.36573748937\ldots$. This is a statement about alternatives to the actual table. It gives no lower bound on the actual count at zero.

**Theorem 2.** The lower coefficient is sharp if the only assumptions on the input histogram are the sample size, $h_0\ll B$ and the lower bounds (1) below. There are integer histograms in this class with $r_*\le m\lambda+O(\log\lambda)$. This second assertion is about a class of abstract inputs. Arithmetic may supply extra restrictions. See also [the conditional refinement](lift.md).

## 1. Arithmetic input

We use $h_0\ll B$ from [the local upper estimate](resolution.md) and

$$
h_t+h_{t+1}\gg B\frac{\lambda^t}{t!}\lambda^{-C_0}
\qquad (0\le t\le4\lambda) . \tag{1}
$$

Here $C_0$ is an absolute constant. The [switching argument, §§1–3](width_switch.md) proves this with $3.15$ in place of $4$. To extend the range, keep every sieve parameter and cutoff fixed. In §3 the expected total logarithm of the forced product is now at most $(8\cdot10^{-7}+o(1))\log x$. The cutoff is $.0001\log x$, so more than $90\%$ of the weight remains after also excluding collisions of probability $o(1)$. The polynomial loss from replacing $\lambda-O(\log\lambda)$ by $\lambda$ is still uniform. Unimodality and $4(1-\log4)>-2$ give $\lambda^t/t!\ge e^{-2\lambda}$ eventually. Hence even $B e^{-2\lambda}\lambda^{-C_0}$ dominates $x/\log^{20}x+\sqrt{x}$ and the summed progression errors with exponent chosen sufficiently large. These are the only changes needed in that proof.

## 2. Choosing the interpolation nodes

We need two nodes per selected block of three integers. This puts a cap $\kappa=2/3$ on the scaled node density. We solve the following auxiliary problem for any fixed $0<\kappa<1$, also useful for [a one-cell input](lift.md). Put $d=1-\kappa$ and define $L>0$ by

$$
\coth L-\frac1L=d.
$$

The left side increases from zero to one since $\sinh L>L$. Write

$$
q=\tanh(L/2),\quad b=\frac{4e^{-dL}}{1-q^2},\quad a=bq^2,\quad C=d\sqrt{ab},\quad
m=\frac{a+b}{2}-C=\frac{\sqrt{ab}}{L}=\frac{2e^{-dL}\sinh L}{L}.
$$

The identities follow from $(a+b)/(2\sqrt{ab})=\coth L$, and $C<a$ follows from $\coth L-q=1/\sinh L<1/L$. For $\kappa=2/3$ we have $a\approx0.88777$, $b\approx3.68354$. The [rational checks](equilibrium.py) certify the brackets used here.

Let $\sigma$ have density $1/(\pi\sqrt{(t-a)(b-t)})$ on $(a,b)$. Define

$$
\mu=d\delta_0+(1-C/t)\sigma,\qquad f(u)=\mu([u,b])\quad(u>0).
$$

Then $\mu$ has total mass one as $\int t^{-1}d\sigma=1/\sqrt{ab}$. We have $0\le f\le\kappa$, with equality to $\kappa$ on $(0,a]$, and $\int f=\int t\,d\mu=m$. The potential controlling the factorial to interpolation-weight ratio is

$$
D(v)=v-v\log v-\int_0^\infty f(u)\log\frac{u}{|u-v|}\,du .
$$

**Claim.** $D(0)=0$, $D(v)>0$ for $0<v<a$, $D=0$ on $[a,b]$ and $D<0$ beyond $b$. Also $D(v)=dv\log(1/v)+O(v)$ near zero.

To verify this put $X(t)=t\log|t|$, $X(0)=0$. The integral of the kernel from $0$ to $t$ is $X(t)-X(v)-X(t-v)$. Integrating against $\mu$ and differentiating yields $D'(v)=-\int\log|v-t|\,d\mu(t)$ for $v>0$. This also gives the small-$v$ expansion. The substitution $t=(a+b)/2+\tfrac{b-a}{2}\cos\theta$ followed by $\tan(\theta/2)$ gives

$$
\int\frac{d\mu(t)}{z-t}=\frac{1-C/z}{\sqrt{(z-a)(z-b)}} ,
$$

with the square root asymptotic to $z$. Thus $D''=0$ on $(a,b)$, while for $0<v<a$,

$$
D''(v)=\frac{1-C/v}{\sqrt{(a-v)(b-v)}}.
$$

Beyond $b$ it is negative. For the interior formula one may integrate the real part of the transform along a segment just above any compact subinterval and take the limit. The log potential is continuous for $v>0$ by the integrable inverse square root endpoint bounds, and the real part tends uniformly to zero on these segments.

Integration from infinity gives

$$
D'(b)=\lim_{R\to\infty}\left[-\log R+
 \int_b^R\frac{1-C/t}{\sqrt{(t-a)(t-b)}}\,dt\right]
=\log\frac4{b-a}-dL=0 .
$$

Indeed $t=(a+b)/2+\tfrac{b-a}{2}\cosh u$ and then $\tanh(u/2)$ give $L/\sqrt{ab}$ for the integral with numerator $1/t$. Similarly $\int_0^a dt/\sqrt{(a-t)(b-t)}=L$, by using the minus sign before $\cosh u$. Hence

$$
D(a)=-\int_0^a vD''(v)\,dv=\sqrt{ab}-mL=0 .
$$

The derivative starts at $+\infty$, decreases up to $C$, then increases to $0$ at $a$. This proves all signs in the claim. Scaling $f_s(u)=f(u/s)$ changes the potential to

$$
D_s(v)=sD(v/s)-v\log s . \tag{2}
$$

## 3. Rounding and trimming

Take $\kappa=2/3$, $s=1-K\log\lambda/\lambda$, $A=J/\lambda$ with $J\ge 3$ a fixed integer. We choose $J$ first and $K$ second. Use starts $t=J+3i$, $i\ge0$. Select the block if

$$
\left\lfloor\frac{\lambda}{2}\int_A^{(t+3)/\lambda} f_s\right\rfloor
-\left\lfloor\frac{\lambda}{2}\int_A^{t/\lambda} f_s\right\rfloor=1 .
$$

The cap guarantees that the difference is zero or one. In each selected block take the heavier of $t,t+1$ as a donor. To **increase** the origin put the donor first, then its successor, omitting the last successor. To **decrease** the origin put its predecessor first, then the donor. These nodes are positive, strictly ordered and end at an occupied cell. Their number is $sm\lambda-\kappa J+O(1)$.

For a node $j$ let $\ell_j=\prod_{u\ne j}u/(u-j)$, the interpolation coefficient at zero on these integer nodes. For $v=j/\lambda$ we have

$$
\log|\ell_j|=\lambda\int_A^\infty f_s(u)\log\frac{u}{|u-v|}\,du+O(\log\lambda). \tag{3}
$$

Indeed the number of nodes in any interval differs from its scaled integral by $O(1)$, by telescoping the floors and allowing a bounded displacement at the ends. Omit the evaluation node and truncate the two logarithm arguments below $1/\lambda$. The remaining discrete values are unchanged. The integral changes by $O(1)$ after multiplication by $\lambda$, since the density is bounded. On a fixed compact interval containing all nodes the two truncated logarithms have variation and supremum $O(\log\lambda)$. Partial summation proves (3), with constants independent of the fixed choices $J,K$ for sufficiently large $\lambda$. This argument also works when evaluating at a nonnode integer in the same bounded scaled range, without omission.

For a donor, Stirling's formula and (1) give

$$
\log\frac{h_j}{B|\ell_j|}
\ge \lambda[D_s(v)-\kappa H_v(A)]-O(\log\lambda),\qquad
H_v(A)=X(v)-X(A)-X(v-A).
$$

Here $v\ge A$. Replacing $t$ by $t+1$ costs at most $O(\log\lambda)$. The sign of the trimming term follows from $\int_0^A\log(u/|u-v|)\,du=-H_v(A)$.

For $A\le v\le v_0$ with $v_0$ small and fixed, $H_v(A)\le v\log2$. The expansion at zero gives a lower bound $(d/2)v\log(1/v)$ for the bracket, hence at least $(d/3)J\log\lambda$ after multiplication by $\lambda$. Choose $J$ large enough to absorb the errors and leave $(P+3)\log\lambda$. For $v\ge v_0$, $H_v(A)\le A\log(4e/A)$. By (2), $D_s(v)\ge v_0 K\log\lambda/\lambda-O(1/\lambda)$ since the last node is at most $O(1/\lambda)$ beyond $sb$ and $D'$ is bounded there. Now choose $K$ large enough for the same conclusion. In particular each donor has more than $B\lambda^{P+2}|\ell_j|$ available.

## 4. Exact integer moves

Let $R$ be the number of nodes minus one. The vector with entry $1$ at zero and entries $-\ell_j$ at the nodes annihilates every polynomial of degree $\le R$. The signs of $\ell_j$ alternate starting positive, explaining the two orderings. The positive Vandermonde product $V$ of all node differences clears every denominator and has $\log V=O(\lambda^2\log\lambda)=o(\log N)$. Move toward the desired origin by the largest multiple of $V$ that does not pass it. This leaves at least half the original count at each donor. Only those nodes and possibly zero are debited.

The remaining signed change $u$ satisfies $|u|<V$. To prepare reserves, choose the heavier cell from each of $(1,2),(3,4),\ldots,(2R+1,2R+2)$ in the original table. By (1) all these cells contain $N^{1-o(1)}$ entries, still so after the first move, since $2R+2<4\lambda$ eventually. In particular $H\ge R+1$. For every index in $[1,R+1]$ outside this reserve set, add at least $2^{R+1}V$ units, rounded up to a multiple of the reserve set's Vandermonde product. Compensate by polynomial interpolation at that index on the $R+1$ reserve cells. This changes no moments through $R$ and does not touch zero. Absolute coefficients are at most $(4\lambda)^{R+1}$, so all reserves together cost only $N^{o(1)}$ at any reserve cell. Finally add $u(-1)^j\binom{R+1}{j}$ at $0\le j\le R+1$. Finite differences preserve the required moments and all entries are nonnegative. This proves Theorem 1 for both orderings by increasing $K_P$ if necessary.

## 5. A matching example

Take $h_0=\lfloor B\rfloor$. Beyond zero use only $j\equiv1,2\bmod3$ up through $\lceil4\lambda\rceil+2$. Allocate the remaining sample count proportionally to $\lambda^j/j!$, rounding down and giving the leftover to an allowed cell near $\lambda$. The normalizer is $\asymp e^\lambda$ by Stirling's formula on $|j-\lambda|\le\sqrt\lambda$. Every allowed cell has size $\asymp B\lambda^j/j!$ even after rounding. Every pair in (1) contains an allowed cell, with at most a polynomial loss.

Use $s=1+K\log\lambda/\lambda$, $A=0$. Apply the block selection rule starting at $t=0,3,6,\ldots$, with roots $t+1,t+2$ in each selected block. All occupied positive cells below $sa\lambda-3$ are roots because the density there is exactly $2/3$. Let $P(z)=\prod_j(1-z/j)$ over these roots. Since the roots are adjacent pairs, $P$ is nonnegative on all nonnegative integers. The zero indicator lies between $(1-z)P(z)$ and $P(z)$ there.

At each occupied positive nonroot $j$, (3) with the sign reversed and the factorial upper bound give

$$
\log\frac{j h_j P(j)}{B}\le\lambda D_s(j/\lambda)+O(\log\lambda)
\le -(a/2)K\log\lambda+O(\log\lambda).
$$

For the second step use $D\le0$ from $a$ onward, allowing an $O(1/\lambda)$ displacement at $sa$. The constants in the error terms are independent of $K$. Taking $K$ sufficiently large gives $\sum jh_jP(j)\le B/\lambda^2$. The bounding polynomials have degrees at most $sm\lambda+O(1)$, so this bounds the width at that order and proves Theorem 2.

The paired roots and the constrained potential are tools for an extremal problem on a discrete set. No claim of priority is made for these techniques or for the numerical constant. The [checker](equilibrium.py) and [tests](test_equilibrium.py) cover the scalar brackets and finite integer operations. The uniform asymptotics above require the proofs.
