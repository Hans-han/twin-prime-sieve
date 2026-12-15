# How many moments does the count need?

**Hans Han · 15 December 2026 · Research draft**

## Public reference values

[OEIS A007508](https://oeis.org/A007508) and [MathWorld](https://mathworld.wolfram.com/TwinPrimes.html) tabulate twin pairs at powers of ten. Both endpoints are counted up to the limit here. At $10^{12}$ the [project ledger](wheel.csv) agrees at 1,870,585,220. It ends at $1,649,267,441,665$ with 2,971,746,681 pairs, including $(3,5)$. The public entry at $10^{19}$ is 7,237,518,093,734,545. That limit is about 6,063,298 times ours. Individual large pairs such as $2996863034895\cdot 2^{1290000}\pm1$ in the [Prime Pages](https://t5k.org/largest.html) have a different metric. No record in enumeration or individual prime size is claimed.

For a direct theorem-level comparison in the related **probability model**, see [limited independence](critical.md). Neither its hypotheses nor its conclusion supply an estimate for prime gaps.

## Comparing methods on actual integer data

In a block $N/2<k\le N$, $N=2^s$, put $x=6N+1$. Let $D(k)$ count distinct primes $p\ge5$ hitting either $6k-1$ or $6k+1$ with $p^2\le6k+1$. Write $h_d=\#\{k:D(k)=d\}$ and $M_j=\sum_d h_d\binom dj$. Then $T=h_0$ counts the twin pairs. Fix $M_0,\ldots,M_r$ and the same size cap from the product of distinct prime divisors used in [the computational note](extension.md). Compare the adjacent ordinary inclusion-exclusion sums of orders $r-1,r$, clipped to $[0,M_0]$, with the minimum and maximum over all nonnegative real histograms on this lattice. The ordinary sums do not use the cap beyond the total mass.

This linear program is a classical technique. See [Prékopa, Operations Research 36 (1988), 145–162](https://doi.org/10.1287/opre.36.1.145). We compare its answers with a simple baseline and measure two implementations of the same program. There is no improvement over the *optimal* real interval attainable from the same constraints.

For $s=38$ there are 137,438,953,472 candidates and **1,406,495,030** twin pairs. Endpoints below are rounded inward to integers. Width reductions are computed before rounding.

| Highest order | Ordinary lower | Ordinary upper | LP lower | LP upper | Width reduction |
|---:|---:|---:|---:|---:|---:|
| 7 | 0 | 137,438,953,472 | 120,992,257 | 3,008,250,250 | 97.90% |
| 9 | 0 | 14,544,975,135 | 1,214,669,620 | 1,790,897,614 | 96.04% |
| 11 | 1,388,806,696 | 1,655,169,983 | 1,396,332,880 | 1,428,998,248 | 87.74% |
| 12 | 1,388,806,696 | 1,407,230,067 | 1,402,579,309 | 1,407,230,067 | 74.76% |
| 13 | 1,406,479,438 | 1,407,230,067 | 1,406,479,438 | 1,406,656,056 | 76.47% |

The [55 comparisons](comparison.csv) use orders $7,9,11,12,13$ in every saved block from $s=28$ to $38$. In 54 cases the LP interval is strictly narrower. The remaining case has zero width already. For order 11 in the last block the raw LP width is $274879079714/8415$ and the adjacent width is 266,363,287. The improvement measures deterministic uncertainty given the aggregates. The inputs were computed from the full histograms, so this experiment does not give a faster way to count twins than the underlying sieve.

## The order cost of ordinary inclusion-exclusion

Set $\lambda=2\log\log x$ and $\epsilon_N=N e^{-\lambda}/\lambda$. Let $r_B$ be the smallest degree at which **all** ordinary Bonferroni bounds up to this degree, intersected with $[0,M_0]$, yield width at most $\epsilon_N$. This comparison allows the baseline to keep earlier bounds. Let $r_*$ be the smallest degree attaining that width over histograms with the retained moments and size cap. One may take real or integer masses.

**Proposition.** As $N\to\infty$,

$$
r_B=c\lambda+\frac{\log\lambda}{2\log c}+O(1),
\qquad c\log(c/e)=1,\qquad c=3.5911214766\ldots,
$$

$$
\lfloor1.045\lambda\rfloor<r_*\le (2+o(1))\lambda .
$$

In particular $\limsup r_*/r_B\le 2/c=0.556929\ldots$. The leading order required by the sufficient bound falls by about **44.31%** relative to unweighted truncation. This is a statement about the highest moment needed for a specified absolute width. It gives no bound on the cost of estimating the moments in analytic number theory.

**Proof.** The lower bound on $r_*$ follows from [the integer histogram construction](width.md), which even keeps the largest observed index as a cap. For the upper bound apply [the averaged Charlier estimate](resolution.md#2-an-averaged-polynomial-bound) with $a=1+3\sqrt{\log\lambda}$. This gives width $O(Ne^{-\lambda}\lambda^{-9/4})=o(\epsilon_N)$ with degree $2\lceil\lambda+a\sqrt\lambda\rceil+1$.

For the baseline first show, uniformly for $0\le j\le5\lambda$,

$$
M_j\asymp N\frac{\lambda^j}{j!}.
$$

The [local upper and exponential moment bounds](resolution.md#1-a-local-upper-bound-for-actual-factor-counts) give this upper estimate for the part $d\le32\lambda$ by summing the Poisson series. The rest is at most $8^{-32\lambda}\sum_d16^d h_d\ll N\exp((15-32\log8)\lambda)$ using $\binom dj\le2^d$. This is negligible uniformly, by Stirling at the endpoints and unimodality.

For the lower bound draw $j$ primes independently from $10000<p\le x^{0.001}$ with weights $2/p$ normalized by their sum $W=\lambda+O(1)$. The probability of repetition is at most $\binom j2(4/W^2)\sum_{n>10000}n^{-2}<1/4$ eventually. The mean log product is at most $(0.010+o(1))\log x$ by Mertens' estimates. Markov's inequality shows that distinct draws with product $b\le\sqrt x$ account for at least half the total weight. All selected primes meet the cutoff. Each unordered selection imposes $2^j$ distinct classes modulo $b$, each containing $\gg N/b$ positions. Summing their contributions to $M_j$ and dividing the ordered weight by $j!$ gives $\gg N W^j/j!\gg N\lambda^j/j!$, uniformly since $j=O(\lambda)$.

The ordinary sums are exactly

$$
S_j=\sum_{i=0}^j(-1)^i M_i=T+(-1)^j E_j,\qquad
E_j=\sum_{d\ge1}h_d\binom{d-1}j.
$$

For $0\le j\le4\lambda$, the same negligible tail bound gives

$$
E_j\ge\frac{j+1}{32\lambda}\sum_{d\le32\lambda}h_d\binom d{j+1}
\gg N\frac{\lambda^j}{j!}.
$$

After intersection the upper endpoint minus $T$ is at least a constant times $N\min(1,\lambda^r/r!)$ for $r\le4\lambda$, by unimodality and $T\ll Ne^{-\lambda}$. The lower endpoint never exceeds $T$. The adjacent pair bounds the width from above by $M_r$ for $r\ge1$. For $r=c\lambda+O(\log\lambda)$, Stirling gives

$$
\log(\lambda^r/r!)=-\lambda-(r-c\lambda)\log c-\tfrac12\log\lambda+O(1).
$$

Equating this to $-\lambda-\log\lambda$ up to a bounded error proves the assertion. The explicit comparison is asymptotic. Its constants are not a prescription for the small values of $\lambda$ in the data.

## Computation and replication

[fast_envelope.py](fast_envelope.py) enumerates the same vertices as [envelope.py](envelope.py). After multiplying a partial polynomial by $u-d$, replace the current moment vector by

$$
M'_j=(u-j)M_j-(j+1)M_{j+1}.
$$

This follows by multiplying $\binom dj$ by $d$. All descendant vertices share that update. Exact cross-products compare the candidate fractions. The tests compare both the rational endpoints and the selected roots, including ties.

On a single arm64 macOS system with Python 3.9.6, three alternating runs of the 110 endpoint evaluations gave medians of 0.21214 seconds for the earlier code and 0.03243 seconds for the shared-factor code, a ratio of **6.54**. These timings exclude reading the saved data and preparing moments. The two implementations agree exactly. This measures our own programs on small saved instances and provides no comparison with external hardware or optimized solvers.

Separately, rerunning just block $s=30$ with four worker threads counted 8,571,485 pairs among 536,870,912 candidates. Three wall times including startup and file output were 1.594, 0.556 and 0.549 seconds. The largest recorded child peak RSS was 3,866,624 bytes. Both output tables agreed byte for byte with the corresponding rows of the saved tables. No extrapolation of these measurements to the full ledger is assumed.

~~~sh
python3 -m unittest -v
python3 fast_envelope.py
python3 compare.py > /tmp/recomputed-comparison.csv
diff comparison.csv /tmp/recomputed-comparison.csv
python3 critical.py > /tmp/recomputed-critical.csv
diff critical.csv /tmp/recomputed-critical.csv
python3 beta_cert.py
c++ -std=c++17 -O3 -pthread extend.cpp -o /tmp/twin-extend
/usr/bin/time -p /tmp/twin-extend 30 30 4 /tmp/twin-block
~~~
