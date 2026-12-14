# Exact tests for complete coverage

**Hans Han · Computational research note**

The twin prime conjecture asserts that for every $K$ there is some $k>K$ with $6k-1$ and $6k+1$ prime. Its negation is eventual complete coverage. The exceptional pair $(3,5)$ does not affect this equivalence. We test what can be inferred from compressed observations of the cover. None of the finite calculations proves a statement about infinitely many intervals.

## Two counts on each candidate

For $N=2^s$, take integers $N/2<k\le N$, $x=6N+1$. Set

$$
L(k)=\#\{p\ge5\text{ prime}:p^2\le6k+1,\ p\mid6k-1\},\qquad
R(k)=\#\{p\ge5\text{ prime}:p^2\le6k+1,\ p\mid6k+1\}.
$$

The common square cutoff also works on the left. The only possible endpoint discrepancy for an odd prime square is $6k-1=p^2-2$, which is not divisible by $p$. A repeated divisor is counted once. Let $h_{ij}$ count candidates with $(L,R)=(i,j)$. Then $h_{00}$ is the twin count. The [two-sided sieve](twin_coverage.cpp) checks every zero indicator with an independent sieve of ordinary odd integers. There are 16 disjoint blocks. The earlier blocks leave gaps between sampled scales.

## How much of the joint table is necessary?

Retain the **full separate histograms** of $L$ and $R$ and the sums

$$
M_{ab}=\sum_k\binom{L(k)}a\binom{R(k)}b,\qquad a,b\ge1,\quad a+b\le r.
$$

These are sums over intersections, with the prime names discarded. For example $M_{11}=\sum_k L(k)R(k)$ is one scalar. Dividing all counts by $N/2$ gives the equivalent probability problem. We allow any nonnegative table on the following grid. Its sides stop at the highest occupied index of each separate histogram. Also $i+j\le m$, where $m$ is the largest number of consecutive primes starting at 5 whose product does not exceed $(6N)^2-1$. Indeed the two sets of factors are disjoint. We do not impose further arithmetic realizability.

The table gives the **first** order forcing $h_{00}>0$ with these inputs. The last column rounds the optimal real lower bound upward, valid for integer counts. We do not claim the rounded value is attained by integers.

| $s$ | Actual twin pairs | First order | Guaranteed pairs |
|---:|---:|---:|---:|
| 8 | 20 | 3 | 17 |
| 12 | 165 | 4 | 113 |
| 16 | 1,624 | 5 | 1,149 |
| 20 | 17,722 | 5 | 5,517 |
| 24 | 202,492 | 6 | 56,844 |
| 26 | 698,496 | 6 | 58,827 |
| 28 | 2,435,911 | 7 | 1,681,511 |
| 29 | 4,566,323 | 7 | 2,831,852 |
| 30 | 8,571,485 | 7 | 4,862,304 |
| 31 | 16,121,851 | 7 | 8,183,884 |
| 32 | 30,383,336 | 7 | 13,207,888 |
| 33 | 57,353,758 | 7 | 19,982,538 |

### How to verify the result without trusting the solver

For each block, [certificates.csv](certificates.csv) encodes three tables on the same grid. All rational numbers are exact. The tests read them back and use ordinary power moments as an independent check.

- **integer_previous** has a zero at the origin. It is nonnegative, integral and matches both histograms and all mixed sums through order $r-1$.
- **minorant** is a function $P$ with $P(i,j)\le\mathbf1_{i=j=0}$. Its expansion in $\binom ia\binom jb$ has zero coefficients for all unavailable mixed moments. Thus $\sum h_{ij}P(i,j)$ is determined by the retained data alone and bounds the twin count from below.
- **optimum** is a nonnegative rational table matching all retained inputs at order $r$. Its origin equals the minorant sum, proving real optimality. For $s=32$ that value is $57058074671/4320$.

The optimizer represents a change of table by its generating polynomial in $X,Y$. Matching inputs means precisely that the coefficients of $(1-X)^a(1-Y)^b$ for all axis indices and $a+b\le r$ vanish, by Taylor expansion at $(1,1)$. The grid is downward closed, hence the other terms form a basis of feasible directions before sign constraints. [overlap.py](overlap.py) uses an integer pivot tableau to minimize the origin while requiring all other cells to be nonnegative. If this gives a negative optimum, a convex combination with the observed table gives zero. Integer rounding in the difference basis is a search step. A witness is accepted only after exact verification. Every published block has such a witness one order below its positive bound.

### An explicit one-dimensional check

Even the separate histograms can be discarded for a weaker positive bound on these six largest blocks. Put $D=L+R$ and use

$$
Q(d)=\prod_{u\in\{1,2,3,5,6,8,9\}}(1-d/u).
$$

The consecutive pairs $(2,3),(5,6),(8,9)$ each give a nonnegative product on every integer. Thus $Q(0)=1$ and $Q(d)\le0$ for every positive integer. The seven roots selected on the $s=28$ data were kept fixed for $s=29,\ldots,33$. For $s=32$, $\sum_k Q(D(k))=524806555/54$ guarantees at least **9,718,640** pairs using total moments only. The integer witness at order six also matches the first six total moments by Vandermonde's identity.

The [asymptotic re-pairing argument](rearrangement.md) shows why no fixed order of these aggregated moments suffices in general, even with complete single-side distributions. Its bound on the necessary order is asymptotic and does not predict the numerical transition at seven.

## A second test using the actual small-prime congruences

First remove each candidate hit by a prime at most $z$. In the surviving set let $A$ be the number of positions and $U,V$ the counts with prime left and prime right endpoints. With $T=h_{00}$ and $C$ the number of remaining positions with both endpoints composite,

$$
G(z)=U+V-A=T-C,\qquad T\ge\max(0,G(z)).
$$

This is an identity by the four cells of a binary table. $G$ is nondecreasing. The first prime where it becomes positive is the first cutoff where the two marginal counts alone force a surviving pair. At $s=32$, for instance, $z=733$ gives $-47188$, whereas $z=739$ gives $60705558+60714770-121302107=118221$.

| $s$ | First positive cutoff | Last prime $\le x^{11/40}$ | $G(x^{11/40})$ |
|---:|---:|---:|---:|
| 28 | 337 | 337 | 17,116 |
| 29 | 409 | 409 | 26,573 |
| 30 | 491 | 491 | 26,671 |
| 31 | 607 | 601 | −52,450 |
| 32 | 739 | 727 | −214,809 |
| 33 | 887 | 881 | −466,258 |

The last three rows refute the finite extrapolation that $G(x^{11/40})$ stays positive from $s=28$ onward. They do not rule out infinitely many positive values. In particular the actual count $T$ stays large even when this test is inconclusive.

**A scale to investigate.** Among individual rough integers the asymptotic prime fraction is $1/B(1/a)$ for $z=x^a$, where $B(v)=v\omega(v)$ as in [the earlier calculation](argument.md). If this fraction persisted on each side after also conditioning on roughness of the other side, the transition would occur at $B(1/a)=2$. The [rational enclosures](twin_cert.py) locate this heuristic boundary strictly between $0.28043$ and $0.28044$. The extra conditioning is unproved. One concrete sufficient target is $U+V>A$ along unbounded scales with $z=x^{0.282}$. This target does not require independent primality.

The exponent $0.282$ was chosen after examining $s=28$ through $32$. In these blocks the respective signed differences were 247,767, 498,772, 767,548, 1,574,042 and 2,760,140. We then tested [a further block](holdout.csv) at $s=33$ without changing the exponent. The last prime included was 1,049 and the bound was $112123294+112115227-219169149=5069372$. This is a single finite check. The [one-obstruction bound](obstruction.md) controls a different event and by itself does not prove the target.

## Reproduction

Use Python 3.9+ with its standard library and a C++17 compiler. The cutoff cross-check uses the 128-bit integer extension of Clang or GCC. Run from the repository root. For a short trial set the coverage maximum to 16 and write to temporary files. The tests expect the full shipped data.

~~~sh
c++ -O3 -std=c++17 twin_coverage.cpp -o /tmp/twin-coverage
/tmp/twin-coverage 33 thresholds.csv > twin_coverage.csv
c++ -O3 -std=c++17 cutoff.cpp -o /tmp/twin-cutoff
/tmp/twin-cutoff 28 32 > cutoff.csv
/tmp/twin-cutoff 33 33 > holdout.csv
python3 overlap.py > certificates.csv
python3 -m unittest
~~~

[thresholds.csv](thresholds.csv) stops at the first positive cutoff. [cutoff.csv](cutoff.csv) uses a second implementation with a common square-root limit to find each first divisor, continuing through the first prime above $x^{2/7}$ or until the bound becomes positive, whichever comes later. All common rows are checked for equality. The [input histograms](twin_coverage.csv) omit zero cells.
