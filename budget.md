# The fewest mixed moments on the largest stored block

**Hans Han · Exact finite results and a separate conditional estimate · 15 December 2026**

Use the [joint table](expansion_counts.csv) for $2^{37}<k\le 2^{38}$. There are 137,438,953,472 positions and $T=1,406,495,030$ twin pairs. A table entry $h_{ij}$ counts positions with $i$ distinct eligible prime factors on $6k-1$ and $j$ on $6k+1$. Eligibility means $p^2\le6k+1$. The count of interest is $h_{00}$.

Supply both one-sided histograms and the observed support cap $i+j\le15$, as in [the row and column problem](strips.md). The margins imply $i,j\le10$. **In addition** we may select arbitrary individual numbers

$$
M_{ab}=\sum_{i,j} h_{ij}\binom ia\binom jb,\qquad a,b\ge1,\quad (a,b)\in\mathcal G,
\quad \mathcal G=\{(a,b)\in\{0,\ldots,10\}^2:a+b\le15\}.
$$

There are 85 nontrivial mixed choices. The two axes are already known. No restriction is placed on the order of selection or the shape of the selected subset. A design is sufficient if **every** nonnegative integer table on this grid with the supplied observations meets the target. We minimize the number of mixed choices for the actual observations, not a worst case across all initial samples. Arbitrary linear combinations, modular labels or encodings with other information have different costs.

## 1. Five exact minima

| Goal | Minimum extra mixed moments | Certified interval using a minimizing design | Width of that enclosure |
|---|---:|---:|---:|
| Force a nonzero count | **18** | At least 86,264,921 | — |
| Width at most 52,046,007 | **42** | 1,385,405,763–1,427,903,932 | 42,498,169 |
| Width at most 17,633,015 | **44** | 1,400,931,095–1,416,979,231 | 16,048,136 |
| Width at most 43,635 | **63** | 1,406,473,994–1,406,516,999 | 43,005 |
| Determine the count exactly | **79** | 1,406,495,030 | 0 |

The minima are exact. The interval endpoints are guaranteed bounds and need not all be attained. The second target uses the integer part of $N/(2\log^2 x\log\log x)$ for $N=2^{38}$ and $x=6N+1$. For instance $28.1313<\log x<28.1314$ gives the scale, and one can check the last digit by the positive series for $\log z=2\operatorname{atanh}((z-1)/(z+1))$ after reduction to $1\le z\le2$. The checked number in the certificate is the exact integer target.

Each exhibited design takes $b=1,\ldots,l_a$ in successive rows $a=1,2,\ldots$, with trailing zero lengths omitted. A minimizer happens to exist in this form for all five goals. The lower certificates also exclude smaller designs with holes.

| Goal | Row lengths $l_a$ |
|---|---|
| Positivity | 4, 4, 4, 4, 2 |
| 52,046,007 | 7, 7, 7, 7, 6, 5, 3 |
| 17,633,015 | 7, 7, 7, 7, 6, 6, 4 |
| 43,635 | 9, 8, 8, 8, 8, 8, 7, 5, 2 |
| Exact count | 10, 10, 9, 9, 9, 9, 8, 7, 6, 2 |

For comparison the complete degree-seven triangle $a+b\le7$ uses 21 mixed moments and [already forces positivity](extension.md), even on a larger supporting grid. The 18-moment design uses a few moments of higher degree. Its guaranteed lower count is weaker. On the same cap of 15 the [two-strip observations](strips.md) at orders 5, 6 and 7 respectively use $75,82,85$ mixed numbers in addition to the margins. Their widths are the last three targets. The savings in mixed coordinates are therefore $41.33\%,23.17\%,7.06\%$. Counting coordinates does not measure running time.

## 2. Proving sufficiency with rational arithmetic

The [certificate](budget.json) stores pointwise values of minorants and majorants on the grid. For a table of values $P$ on $\mathcal G$, its mixed Newton coefficient at $(a,b)$ is

$$
\sum_{i\le a,\ j\le b}(-1)^{a+b-i-j}\binom ai\binom bjP(i,j).
$$

Because the grid is downward closed, the product binomial basis inverts this transform on the whole grid. The [verifier](budget.py) checks that the coefficient vanishes at every unselected mixed index. It also checks $P(0,0)=1$ and $P\le0$ elsewhere for the lower bound or $P\ge0$ elsewhere for the upper bound. The sum $\sum h_{ij}P(i,j)$ then has the same value on all alternatives. Round a lower bound up and an upper bound down to get integer bounds. For the 79-coordinate design, the real bounds $T-4/5$ and $T+1/2$ suffice.

## 3. Ruling out all smaller designs

Each witness is encoded as an integer change to the original table by the coefficients in $z,w$ of

$$
D(z,w)=\sum_{(a,b)\in S}q_{ab}(1-z)^a(1-w)^b ,
\qquad a,b\ge1.
$$

Its support stays inside the grid by downward closure. Both margins are preserved by setting one variable to one. The change of $M_{uv}$ is exactly $(-1)^{u+v}q_{uv}$ by Taylor expansion about $(1,1)$, with zero for absent terms. This holds even if the selected indices have holes.

For positivity, use one witness with zero at the origin. For each width target, use two witnesses with origin counts differing by more than the target, allowing one to be the input. The verifier tests nonnegativity and integrality after every change. Any successful design must meet the union of the changed index sets in each witness group. Otherwise it cannot distinguish the alternatives from the input. This converts the lower bound into a finite hitting-set problem.

The five lists have 229, 76, 51, 95 and 79 groups. To test a budget one below the proposed minimum, force every singleton, reject any branch with an empty group, and reject if a disjoint subfamily already exceeds the remaining budget. Otherwise branch on whether a chosen index is paid for or excluded. This recursion is exact regardless of branching order. All five budgets fail. The [tests](test_budget.py) also recompute the mixed moments directly and compare the branching algorithm against brute force on every family of nonempty subsets of three objects.

The search used rational linear optimization followed by rounding in the difference basis. When a candidate design failed, we restricted changes to successively smaller sets of missing indices and added the new witness group to the hitting-set problem. The reported proof requires only the saved rational functions, integer changes and finite verifier.

## 4. A conditional lower bound without restrictions on design shape

This section alone invokes the [conditional constant-scale joint estimate](constant.md) under [Hughes v1, Theorem 28](https://arxiv.org/pdf/2612.15815v1#page=28). Let $x=6N+1$, $\theta=\log\log x$, $B=Ne^{-2\theta}$, and allow all the margins and the actual maximum total as before. For the target width $B/(2\theta)$, let $m(N)$ denote the minimum number of individual mixed binomial moments. Then for some fixed $\delta>0$,

$$
\theta^2-O(\theta^{2-\delta})\le m(N)\le(4+o(1))\theta^2 .
$$

More precisely **all but $O(\theta^{2-\delta})$ entries of the square $1\le a,b\le\lfloor\theta\rfloor$ must be retained**, even if every index outside it is supplied. The upper bound follows from [the product majorant and minorant](lift.md). That note also gives the sharper leading constant 4 for downward closed designs. The exact leading constant without shape restrictions is open here.

To prove necessity assume $h_{ij}\ge cB\theta^{i+j}/(i!j!)$ for $t_0\le i+j\le 10\theta$ as in the referenced estimate. Set $s=\max(2,t_0)$ and $\delta=1/(4s)$. Suppose more than $\theta^{2-\delta}$ entries in the small square are omitted. At least $\theta^{1-\delta}/2$ rows have at least $\theta^{1-\delta}/2$ omissions each, by summing row counts. Choose $s$ such row indices $a$ spaced at least $\theta^{1-\delta}/(4s)$ apart. In each chosen row choose $s$ omitted column indices $b$ with the same spacing. This follows by taking evenly spaced ranks in each sorted list. These columns may depend on the row.

Write $L_a$ and $L_{b|a}$ for Lagrange weights evaluating at zero in these respective lists. Each is bounded by $(4s\theta^\delta)^{s-1}$. Define

$$
F(z,w)=\sum_a L_a(1-z)^a\sum_b L_{b|a}(1-w)^b.
$$

The constant term equals one. Among $i,j<s$, every coefficient except the origin vanishes by reproducing first $\binom bj$ and then $\binom ai$ at zero. All other coefficients are bounded in magnitude by

$$
O_s(\theta^{2\delta(s-1)})\frac{\theta^{i+j}}{i!j!},
$$

since every selected index is at most $\theta$. A common denominator $V$ is the product of the $s+1$ integer Vandermonde products, at most $\theta^{O_s(1)}$. Multiply $F$ by the least multiple of $V$ at least $B/\theta$. This is $(1+o(1))B/\theta$. Its negative coefficients can all be paid for because $2\delta(s-1)<1$, every changed cell away from zero has $i+j\ge t_0$, and the largest changed total is $\le2\theta$. The lower estimate guarantees that this support fits. The resulting integer table preserves both margins and every observed coordinate, yet increases the origin by more than $B/(2\theta)$. This contradiction proves the claim. The argument is for abstract count tables.

## Reproduction

~~~sh
python3 budget.py
python3 -m unittest -v test_budget
~~~

The commands use Python 3.9 or later, its standard library and the archived sample. The finite minima are independent of every analytic hypothesis in Section 4.
