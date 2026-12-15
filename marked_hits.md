# Sharp bounds for a short pair from marked one-site probabilities

**Hans Han · Research draft**

Let $\mathcal H$ be a finite set of distinct integer shifts. Under any probability law let $I_i\in\{0,1\}$ denote a hit at shift $i$. The target event $B_D$ is the occurrence of two hits at distance at most $D$. Let $s$ denote an observed mark, such as the residue data used in a sieve. Write $p_i(s)=\Pr(I_i=1\mid s)$. We retain the law of the mark and these conditional marginals. The conditional dependence among hits is otherwise free.

## 1. Exact value

Let $\mathcal C_D$ consist of every subset $C\subseteq\mathcal H$ with at least two members and $\max C-\min C\le D$. Define

$$
t(s)=\max\left(\{0\}\cup
\left\{\frac{\sum_{i\in C}p_i(s)-1}{|C|-1}:C\in\mathcal C_D\right\}\right).
$$

**Proposition.** Among all hit laws with the stated data,

$$
\min\Pr(B_D)=\mathbb E_s[t(s)].
$$

The maximum with zero is taken **inside** the expectation. This permits a positive lower bound when every unconditioned sum over a fixed $C$ is at most one. For example, for two nearby shifts take a fair binary mark. On one half both conditional probabilities are $3/4$, and on the other half both vanish. The minimum is $1/4$, despite each unconditional probability being only $3/8$.

**Lower bound.** For every $C\in\mathcal C_D$ the pointwise inequality

$$
\sum_{i\in C} I_i-1\le (|C|-1)\mathbf1_{B_D}
$$

follows by separating outcomes with at most one hit in $C$. Take the conditional expectation and maximize.

**Construction.** Fix a mark and write $t=t(s)$. Work on a unit interval with its uniform probability law. First put $a_i=(p_i-t)_+$. For every set $C$ of diameter at most $D$, including singletons, we have

$$
\sum_{i\in C} a_i\le 1-t .
$$

Indeed discard indices with $p_i\le t$. With at least two remaining, apply the defining inequality for $t$ to that subset. With one remaining, use $p_i\le1$.

On $[0,1-t)$ assign a set of length $a_i$ to each index in increasing shift order. Require disjointness from the assigned sets for all previous indices within distance $D$ of the new one. Those previous indices and the new one lie together in an interval of length $D$. The sum bound therefore guarantees enough free space. Selecting the leftmost available pieces makes the construction measurable, since finitely many intervals and comparisons of measurable endpoints suffice.

On $[1-t,1)$ assign to each index a set of length $\min(p_i,t)$, for example a common left endpoint and that length. The total marginal is exactly $p_i$ and the event $B_D$ is confined to this last interval. The lower bound proves equality. A fresh uniform variable conditional on the mark realizes these laws jointly. A zero conditional probability, including one forced by a known divisor, is always respected. No claim is made about respecting extra arithmetic constraints or agreement between distinct translates.

## 2. Dual tests using only weighted sums of single hits

Choose any nonnegative functions $\lambda_C(s)$ satisfying

$$
\sum_{C\in\mathcal C_D}(|C|-1)\lambda_C(s)\le1 .
$$

Then

$$
\Pr(B_D)\ge
\sum_{i\in\mathcal H}\mathbb E\!\left[I_i\sum_{C\ni i}\lambda_C(s)\right]
-\mathbb E\!\left[\sum_C\lambda_C(s)\right].
$$

Taking the supremum gives exactly $\mathbb E t(s)$, since one may put all the budget on a maximizing subset when $t(s)>0$ and abstain otherwise. Ties can be broken by a fixed ordering. Each chosen test can be certified using lower estimates on the individual weighted hit sums and an upper estimate on the last cost. Exact conditional probabilities are unnecessary for testing a proposed choice.

## 3. The exceptional endpoint pair at diameter 168

Use the 37 shifts of [the finite calculation](gaps.md) and $D=166$. Write $L=0$, $R=168$, and $J=\mathcal H\setminus\{L,R\}$. Every set of diameter at most 166 is a subset of $J\cup\{L\}$ or $J\cup\{R\}$. Each of these two maximal sets has 36 members. With measurable $0\le f(s),g(s)\le1$, testing only these two sets gives

$$
35\Pr(B_{166})\ge
\mathbb E\!\left[g(s)\left(\sum_{i\in J} I_i+ f(s)I_L+(1-f(s))I_R-1\right)\right].\tag{1}
$$

Their two multipliers are $gf/35$ and $g(1-f)/35$. Optimize $f$ to select the larger endpoint marginal and $g$ to skip strata with nonpositive score. The right-hand supremum is

$$
\mathbb E_s\left[\left(\sum_{i\in\mathcal H}p_i(s)-\min(p_L(s),p_R(s))-1\right)_+\right].\tag{2}
$$

Formula (2) detects strict positivity exactly whenever the full proposition does, since all other subsets have a nonnegative extension to one of the two maximal sets. Smaller subsets may improve the size of the bound through their denominators.

In particular write $P=\sum_i\mathbb E I_i$. Without skipping strata ($g=1$), (1) has optimized right-hand side

$$
P-1-\mathbb E_s\min(p_L,p_R).
$$

Its positive part is at most (2). Let $\nu_i(A)=\Pr(s\in A,I_i=1)$, and let $u_i=\nu_i(\text{all marks})$. The overlap cost is

$$
\mathbb E_s\min(p_L,p_R)
=\inf_A\{\nu_L(A^c)+\nu_R(A)\}
=\frac{u_L+u_R-\int |p_L-p_R|\,d\Pr_s}{2}.
$$

The minimizing set selects the left endpoint when $p_L\ge p_R$. If $u_L=u_R=u>0$, the cost is $u(1-\mathrm{TV})$, where $\mathrm{TV}$ is the supremum over measurable sets of the absolute difference of their probabilities under the two conditional mark laws $\nu_L/u$ and $\nu_R/u$.

**Numerical calibration.** If in addition $u=P/37$, it suffices for this particular test to have

$$
\mathrm{TV}>1-37(P-1)/P.
$$

For the two score floors quoted in [the earlier note](gaps.md), substitution gives thresholds of approximately $0.999334544$ and $0.983841529$, respectively. For the [revised score floor](profile37.md) of $1+1115068407/1000000000042$, the corresponding threshold is approximately $0.958788423$. Equal endpoint rates of $P/37$ are an additional hypothesis here. A lower bound for $P$ alone does not establish it. For unequal rates use the overlap formula directly. The right-hand side may be positive for a suitable choice of strata even when this global test fails.

## 4. A sieve-friendly choice of mark

Take any finite prime list whose members are smaller than all candidate numbers. Let $R_i$ indicate that $n+i$ survives the list, so $I_i\le R_i$ for genuine prime hits. In (1), the choice $g=1$, $f=1-R_R$ drops the right endpoint when it is known composite, and drops the left otherwise. The lost expectation is exactly $\mathbb E[I_L R_R]$. The opposite rule has cost $\mathbb E[I_R R_L]$. In particular

$$
35\Pr(B_{166})\ge P-1-\min\{\mathbb E[I_L R_R],\mathbb E[I_R R_L]\}.
$$

These two costs involve one prime indicator and one sieve test each. Each is at least $\mathbb E[I_L I_R]$. Alternatively use (1) directly with the retained single-hit weights. This can exploit cancellation between a prime score and the loss. Primes already excluded by a common preliminary sieve provide no discrimination between the endpoints.

For a claim about prime gaps, all averages must refer to the **same** probability law on translates. Strict positivity on an unbounded sequence of scales would imply a consecutive prime gap at most 166 infinitely often. The inequalities here isolate possible tests. They do not establish the required positivity for a specific arithmetic weight.

## 5. Exact rounding for finite data

Suppose a stratum consists of $N$ equally likely rows with prescribed integer column totals $c_i$ between 0 and $N$. An entry is a hit or a miss. Allow any joint arrangement inside the stratum. Let $t$ be the optimum from Section 1 with $p_i=c_i/N$. The **exact minimum number of rows with a short pair** is

$$
b=\lceil Nt\rceil.
$$

For several strata with fixed totals in each, sum the rounded minima separately. The unrestricted probability result of Section 1 rounds only if the law is required to have this finite grid of equally likely outcomes.

**Proof.** The lower bound follows from integrality. Set $M=N-b$ and $a_i=(c_i-b)_+$. For every distance window the sum of its $a_i$ is at most $M$, by the argument of Section 1 with $b/N\ge t$. In increasing shift order put consecutive arcs of lengths $a_i$ on a circle of $M$ row positions. Any two shifts within distance $D$ belong to a contiguous block of shifts of span at most $D$. The entire block uses at most one turn, so the arcs in the block do not intersect. For $M=0$ omit the circle. In the final $b$ rows place a prefix of length $\min(b,c_i)$ in each column. This gives the prescribed marginals and puts all short pairs in the final block. The lower bound proves attainment.

**Implementation.** [marked_hits.py](marked_hits.py) scans windows starting at a shift. In each window the largest sum for a fixed number of columns comes from the corresponding prefix after sorting counts in decreasing order. This gives an exact maximizing subset in $O(k^2\log k)$ comparisons for $k$ shifts. The circle has at most $k+1$ distinct arc boundaries before cutting it open. The last block uses at most $k$ prefix endpoints in addition to its own boundaries. Thus at most $2k+2$ runs of identical rows suffice regardless of $N$. The output includes both the unrestricted probability and the finite minimum, together with an attaining table encoded by runs.

~~~sh
echo '{"shifts":[0,2],"distance":2,"strata":[{"rows":4,"counts":[3,3]},{"rows":4,"counts":[0,0]}]}' > /tmp/marked-hits.json
python3 marked_hits.py /tmp/marked-hits.json
python3 -m unittest -v test_marked_hits
~~~

Here two of eight rows must have a short pair. Combining the totals into one stratum would give zero forced rows. For an example where rounding matters take three shifts in one distance window and two rows with column totals $1,1,1$. The unrestricted optimum is $1/4$ and the finite optimum is one row out of two. [Tests](test_marked_hits.py) compare the construction to exhaustive enumeration of binary tables and also check 37-column examples with $10^{20}$ rows in compressed form. This optimization uses only column totals and does not require rows of consecutive translates to agree.
