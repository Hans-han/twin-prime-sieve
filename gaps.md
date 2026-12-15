# A finite check on the proposed prime gap of 168

**Hans Han · 15 December 2026 · Computational note**

[Song and Yue, v1 of December 13](https://hexagonmath.org/2612.01611v1) report $H_1\le168$, where $H_1=\liminf_n(p_{n+1}-p_n)$. Their Theorem 3.704 uses 37 admissible shifts. We check the finite combinatorics and isolate a sufficient weighted estimate for further progress. This note does not verify the analytic claims of the preprint. The classical benchmark is [Polymath8b](https://doi.org/10.1186/s40687-014-0012-7), which also discusses narrow admissible tuples. The target for twins is $H_1=2$.

## What can a change of shifts accomplish?

A set of $k$ distinct integers is admissible when it misses at least one residue modulo every prime. Primes above $k$ need no check. Let $H(k)$ denote the least diameter. Subtracting the minimum fixes translation, and admissibility at 2 then forces every shift to be even.

The [exhaustive search](tuples.py) recovers $H(35)=158$, $H(36)=162$ and $H(37)=168$. There are exactly two normalized 37-sets at width at most 168, related by reflection. The one starting with $0,2$ agrees with [Song and Yue, page 298](https://hexagonmath.org/pdf/2612.01611v1#page=298), and its reflection agrees with [Li, equation (1)](https://hexagonmath.org/pdf/2612.01881v1#page=3). The minimum diameter is a replication. Lowering the diameter to 166 while keeping all 37 shifts is impossible.

For a target $D$, count all unordered pairs of shifts more than $D$ apart. The following minima hold over **all** admissible 37-sets, even when their diameter is unrestricted. The same two narrowest sets attain each minimum.

| Target $D$ | Fewest pairs farther than $D$ | Maximum diameter to check for a strict improvement | Normalized sets in that search |
|---:|---:|---:|---:|
| 166 | 1 | 166 | 0 |
| 164 | 2 | 170 | 6 |
| 162 | 2 | 166 | 0 |
| 160 | 4 | 168 | 2 |
| 158 | 6 | 176 | 276 |
| 156 | 7 | 176 | 276 |

**Why the search is finite.** Suppose the diameter is $L>D$ and at most $t$ pairs are too far apart. Let $a$ and $b$ be the numbers of these pairs incident to the left and right endpoints. The outer pair is their only overlap, so $a+b\le t+1$. At least $37-t-1$ shifts are within $D$ of both endpoints. They lie in $[L-D,D]$ and are still admissible. Therefore

$$
L\le2D-H(37-t-1).
$$

For the table we take $t$ one below the attained count. When $t=0$, check $L\le D$ directly. When $t>0$, $H(37-t-1)\le D$ in every row, so the cap includes $L\le D$ as well. The auxiliary widths used are $H(30)=136$, $H(31)=140$, $H(33)=152$ and $H(35)=158$. Each auxiliary search checks all smaller widths at once by retaining every admissible subset within its bound.

**Algorithm.** Represent possible half-shifts by a bit mask starting with $0,\ldots,\lfloor L/2\rfloor$. For each odd prime at most $k$, an omitted class must be nonzero since zero is retained. Multiplication by two permutes the residue classes. If a class is already absent, every submask inherits admissibility at that prime. Otherwise branch over every nonzero class and delete its elements. Prune when fewer than $k$ positions survive. After the last prime, emit every remaining $k$-subset containing zero and deduplicate. Every admissible set survives a branch at every stage by choosing one of its omitted classes. This proves completeness. Run the following to regenerate the [table](tuples.csv).

~~~sh
python3 tuples.py
python3 -m unittest test_tuples
~~~

## The extra estimate for 166

On the width-168 set starting with $0,2$, sample an integer $n\in[x,2x)$ from any probability law, for example normalized nonnegative sieve weights. Put $I_h=\mathbf1_{\{n+h\ \mathrm{prime}\}}$ and $Z=\sum_h I_h$. The only pair at distance greater than 166 is $\{0,168\}$. If there are no two primes within 166 in a sampled translate, pointwise

$$
Z-I_0 I_{168}\le1 .
$$

Consequently it suffices to show $\mathbb E_x Z>1+\mathbb E_x[I_0 I_{168}]$ along an unbounded sequence of scales. Two primes at distance at most 166 imply a consecutive gap at most 166. For a target of 162, the two exceptional pairs are $\{0,168\}$ and $\{2,168\}$. A single indicator $I_{168}\max(I_0,I_2)$ suffices in place of the product under the no-short-gap hypothesis. The statement for 162 then follows by the same contradiction.

For a numerical target, [Lemma 3.703 and the calculation before Theorem 3.704](https://hexagonmath.org/pdf/2612.01611v1#page=297) report a first-profile lower score exceeding $1.00001798563341895$. **Assuming that score for the stated weights**, a sufficient additional bound on the liminf of the endpoint product expectation for the **same weights** is $0.00001798563341895$ or less. Their [Lemma 4.1](https://hexagonmath.org/pdf/2612.01611v1#page=298) reports a different score exceeding $1.00043690624622275$ for a second profile. If this transfers to the actual weighted prime expectation as stated, that profile permits a corresponding allowance of $0.00043690624622275$. A score from one profile cannot pay a cost measured under another. Neither endpoint bound has been established here.

**An obstruction using only marginal probabilities.** An abstract law can have identical marginals and expected count $37/36$ while never giving two hits within 166. Put probability $1/36$ on the endpoint pair and $1/36$ on each of the 35 interior singletons. This score even saturates the upper bound under equal marginals and no short pair, since the 35 interior sites and either endpoint form a mutually exclusive set of 36 events. Mixing with the empty outcome realizes every smaller nonnegative mean. Thus even exactly equal one-site probabilities at the quoted scores leave room for the exceptional pair. A joint estimate or additional arithmetic structure is essential for this approach.
