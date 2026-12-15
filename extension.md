# Continuous count and moment bounds through 2^38

**Hans Han · Computational note · 15 December 2026**

The [cumulative ledger](wheel.csv) counts pairs with **both endpoints at most the stated bound**, including $(3,5)$. The net count from $6k-1,6k+1$ begins with $(5,7)$ and is smaller by one. For powers of ten through $10^{12}$ the computed totals agree with [OEIS A007508](https://oeis.org/A007508). These data are checks on this project's code. No computational record is claimed.

| Right endpoint limit | Cumulative twin pairs |
|---:|---:|
| 51,539,607,553 | 122,252,045 |
| 100,000,000,000 | 224,376,048 |
| 103,079,215,105 | 230,704,193 |
| 206,158,430,209 | 436,079,207 |
| 412,316,860,417 | 825,574,704 |
| 824,633,720,833 | 1,565,251,651 |
| 1,000,000,000,000 | 1,870,585,220 |
| **1,649,267,441,665** | **2,971,746,681** |

## Two independent counts

[wheel.cpp](wheel.cpp) sieves products in eight residue classes modulo 30, with direct handling of the first positions. It counts primes on each side and simultaneous successes. [extend.cpp](extend.cpp) instead follows the two modular inverses of $\pm6$ at every prime, activates each at its square threshold, and packs the two hit counts into a single byte. Small prime hits are processed in descending order to retain the smallest. The product of the first 16 primes starting at 5 exceeds the largest endpoint, so each four-bit count is safe.

The [joint counts](expansion_counts.csv) run through **every** block $2^{s-1}<k\le2^s$ from $s=8$ to $38$. These three counts per block agree exactly with successive differences of the wheel ledger. Its prefix through $k=128$ covers the beginning. The two implementations share the same counting convention. Their agreement checks the counts of primes and pairs. For the nonzero hit multiplicities the regression tests compare all overlapping blocks with [the previous implementation](twin_coverage.cpp).

## Did seven moments continue to work?

Each row here describes just **one** block. $D=L+R$ is the total number of distinct eligible prime divisors on the two sides. The joint column uses the two separate full histograms and mixed moments of total order at most 7, as in [the earlier analysis](coverage.md). The scalar columns retain only the first indicated moments of $D$, together with the total sample size and a size bound. All displayed lower bounds are rounded up, and upper bounds are rounded down.

| $s$ | Actual pairs | Joint order 7 lower | Scalar order 7 lower | Scalar order 9 lower | Scalar order 11 interval |
|---:|---:|---:|---:|---:|---:|
| 34 | 108,452,148 | 29,035,269 | 25,698,206 | 99,152,622 | 108,243,998 – 109,163,709 |
| 35 | 205,375,014 | 42,386,261 | 41,180,634 | 184,698,721 | 204,712,675 – 207,252,133 |
| 36 | 389,495,497 | 64,530,925 | 64,530,925 | 345,431,823 | 387,686,911 – 393,711,136 |
| 37 | 739,676,947 | 94,495,581 | 94,495,581 | 648,068,626 | 735,318,686 – 748,988,689 |
| 38 | 1,406,495,030 | 120,992,257 | 120,992,257 | 1,214,669,620 | 1,396,332,880 – 1,428,998,248 |

[Joint certificates](growth.csv) contain an integer table with no twin pairs through order six and a matching primal and dual certificate at order seven for each new block. This threshold is relative to the specified data and size constraints. At $s=38$ the initial rounding heuristic failed. For that block the integer witness holds all cells with $\max(L,R)>7$ fixed and changes the remaining $8\times8$ subtable. The optimizer still uses the full grid for the positive bound. The tests verify both outputs against the full original data. It is possible to re-pair observations in an abstract table without preserving their congruences.

**The fixed estimate broke down before the information did.** The earlier order-seven polynomial with roots $1,2,3,5,6,8,9$ was selected at $s=28$. It yielded positive sums through $s=33$ but a signed sum of $-24551293/27$ at $s=34$. It then only certified a lower bound of zero. Roots $1,3,4,6,7,8,9$ selected on $s=34$ gave a positive bound there and at $s=35,36,37$. At $s=38$ this second fixed polynomial has signed sum -35726824501/756, giving a lower bound of 0. The optimized bound in the table may use a different polynomial in each row. All candidates use only the retained moments to evaluate their sums. The fixed and optimized results are recorded in [envelope.csv](envelope.csv).

### Exact optimization from scalar moments

Let $M$ be the largest number of consecutive primes starting at 5 whose product does not exceed $(6\cdot2^s)^2-1$. Every observation has $D\le M$. For degree $r\le M$ optimize over polynomials of degree at most $r$ on that lattice. A lower polynomial has value 1 at 0 and is nonpositive at $1,\ldots,M$, with zero always available separately. An upper polynomial has value 1 at 0 and is nonnegative elsewhere. The normalization follows by scaling any useful minorant or majorant.

A vertex needs $r$ distinct positive roots. Otherwise perturbation preserving value 1 and all active constraints is possible in both directions. The polyhedron has no lines because the evaluation map is injective, and the objective is bounded by the actual zero count in the appropriate direction. Thus a finite optimum occurs at a vertex. Every such polynomial has the form

$$
P(d)=\prod_{u\in J}(1-d/u).
$$

For a lower bound the first root is 1. The remaining roots must come in consecutive pairs, with any unpaired last root at $M$. For an upper bound start directly with the consecutive pairs and use the same final-root convention. These rules follow by tracking the sign between simple roots. They give a short exhaustive enumeration. [envelope.py](envelope.py) evaluates each candidate from the moments alone,

$$
\sum_k P(D(k))=\sum_{j=0}^r \Delta^j P(0)\sum_k\binom{D(k)}j .
$$

The tests independently interpolate nonnegative weights on the roots and zero, recovering every raw power moment and attaining each real optimum in the table. The rounded bounds are valid for integers. Integer attainability of the rounded scalar endpoints is not asserted. These are information bounds for a measured dataset, with no assumption that the input moments are easy to estimate analytically.

## The two fixed cutoffs

Use $x=6\cdot2^s+1$. After sieving both sides through $z$, let $A$ be the number of retained candidates and $U,V$ their two prime counts. $G=U+V-A$ is the number of twins minus the number of retained double composites. Positive $G$ certifies at least $G$ twin pairs. The sign-change column gives the least prime cutoff with $G>0$. The two exponents had been selected before these five new blocks. Integer powers are compared directly in the tests.

| $s$ | First positive cutoff | $G(x^{0.275})$ | $G(x^{0.282})$ |
|---:|---:|---:|---:|
| 34 | 1,091 | -1,067,740 | 8,436,930 |
| 35 | 1,319 | -2,845,706 | 16,390,367 |
| 36 | 1,609 | -7,555,556 | 30,828,291 |
| 37 | 1,987 | -15,071,112 | 54,636,324 |
| 38 | 2,389 | -36,094,180 | 104,270,279 |

The full [cutoff sweep](expansion_sweep.csv) continues through the first prime above $x^{2/7}$ or the first positive score, whichever comes later. A negative score says only that this sufficient condition failed.

## What extends beyond the computation?

The [moment estimate](resolution.md) gives a theoretical error bound from a growing number of scalar moments. The leading order is $4\log\log x$. It does not imply that seven or eleven moments will suffice forever. The proof supplies no unconditional positive main term for the lower sum. The Poisson thresholds in the same note are exact statements about an auxiliary model.

## Reproduce

Run from the repository root with Python 3.9+ and a C++17 compiler supporting unsigned 128-bit integers. The complete scan is CPU intensive. The third argument to the segmented counter controls its thread count. For a small trial use a separate output prefix, for example `/tmp/twin-extend 8 20 2 /tmp/trial`.

~~~sh
c++ -O3 -std=c++17 -pthread wheel.cpp -o /tmp/twin-wheel
c++ -O3 -std=c++17 -pthread extend.cpp -o /tmp/twin-extend
/tmp/twin-wheel 38 > wheel.csv
/tmp/twin-extend 8 38 4 expansion
python3 envelope.py > envelope.csv
python3 growth.py > growth.csv
python3 poisson_edge.py
python3 -m unittest
~~~

The archived sweep was assembled from consecutive runs with four workers through $s=37$ and five at $s=38$. Counts are summed with integer arithmetic and do not depend on work partitioning.
