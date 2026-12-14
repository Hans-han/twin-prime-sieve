# How much can a table of overlaps forget?

**Hans Han · Research note.** This is an obstruction for a specific class of compressed data. No claim of priority or of a resolution of the twin prime conjecture is made.

Let $N/2<k\le N$ and $n_\pm=6k\pm1$. Write $A_\pm(k)$ for the sets of primes $p\ge5$ with $p^2\le n_+$ and $p\mid n_\pm$. The counts are $L=|A_-|,\ R=|A_+|$. The two sets are disjoint. Their simultaneous emptiness detects exactly the twin pairs in this interval.

## Statement

Set

$$
z=\exp(\sqrt{\log N}),\qquad \lambda=\tfrac12\log\log N,\qquad
r=\lfloor\lambda/40\rfloor .
$$

For every sufficiently large $N$, it is possible to **re-pair** the lists of left and right sets, with each list used exactly once, so that no pair consists of two empty sets. The re-pairing has the following properties.

1. The two sets in each new pair are disjoint.
2. The joint labels of all primes up to $z$ are preserved at each position.
3. Within every stratum specified by these joint small-prime labels and the **number** $L$ of left hits, all the sums of $\binom Rj$, $0\le j\le r$, are preserved. In particular all mixed moments of arbitrary left degree and right degree at most $r$ are preserved. Both complete one-sided distributions of sets are unchanged.

This result concerns an abstract matching of two lists. It does not enforce the original common integer $k$, the eligible size of a transferred prime at its new position, or individual mixed prime incidences above $z$. The conditional statistics in item 3 do not condition on the entire left set of large primes. An estimate using such additional information is outside the obstruction.

## 1. Available mass

All modifications take place where neither set contains a prime up to $z$. Let $h_{ij}$ be the table in that stratum. Put $w=N^{1/(10\lceil\lambda\rceil)}$, $y=N^{1/10}$ and $J=[0.8\lambda,1.2\lambda]\cap\mathbb Z$.

We use the dimension-one linear sieve and Bombieri–Vinogradov. For precise inputs see [Wu, Lemmas 2.2 and 2.3](https://arxiv.org/pdf/0705.1652#page=5), taking the coefficient in Lemma 2.3 supported at 1. We only use squarefree moduli a fixed power below the square-root level. In the following bounds all implicit constants are uniform over the indicated indices.

**Mass lemma.** We have $h_{00}\ll N e^{-4\lambda}$. For every integer $0\le i\le1.2\lambda$ and $t\in J$ there is a cell
$(i,b)$ with $t\le b\le t+10$ and

$$
h_{ib}\ge H=N e^{-3.1\lambda}.
$$

The same assertion holds with the axes interchanged.

For the upper bound sieve $p+2$ for primes $p=6k-1$ at limit $y$ with level $N^{0.30}$. The prime count before sifting is $O(N/\log N)$, and the product of the densities of avoiding primes $5\le q\le y$ is $O(1/\log N)$. The error estimate is the special case $d=e=1$ of the argument below.

For the lower bound write $6k-1=dP$, where $d$ is a product of $i$ distinct primes in $(z,w]$ and $P$ is prime. Force a product $e$ of $t$ distinct primes from the same range, coprime to $d$, to divide $dP+2$. Sieve out **all** other primes $\ell\le y$ from $dP+2$, skipping those dividing $de$ and 2, 3. Repeated factors of $e$ in the product are harmless. The left side has exactly $i$ hits since $d\le N^{0.12}$ and $P\asymp N/d$ is above the square cutoff. The right side has at least $t$ hits and at most $t+10$ since eleven further factors above $y$ already have product bigger than $6N+1$ for large $N$. Different $d,e$ count disjoint candidates, by uniqueness of the large prime $P$ on the left and of the set of small divisors on the right.

For fixed $d$ let $T=N/d$. With auxiliary squarefree sieve modulus $m$ coprime to $6de$, the conditions are

$$
dP\equiv-1\bmod 6,\qquad dP\equiv-2\bmod em.
$$

This is one reduced prime progression modulo $6em$. Its mass is the logarithmic integral over $((3N-1)/d,(6N-1)/d]$ divided by $\varphi(6em)$. The local densities at the sieve primes are $1/(\ell-1)$. Omitting primes dividing $de$ changes their product by $1+o(1)$ uniformly, by $O(\lambda/z)$ in the logarithm. Mertens' formula gives a product comparable to $1/\log y$ and the linear sieve product condition uniformly. Use level $N^{0.30}$, so the sieve argument is 3 and the lower function is positive. The main lower bound for each $e$, before deducting its remainder, is

$$
\gg \frac{N}{d\varphi(e)(\log N)^2}.
$$

Indeed $6em\le6N^{0.42}\le T^{0.48}$ for all sufficiently large $N$. For fixed $d$ sum the **absolute** progression errors over $e,m$ at both endpoints. A given modulus $v=6em$ occurs at most $2^{\omega(v)}$ times, covered by the squarefree weight $3^{\omega(v)}$ in Wu's Lemma 2.3. Thus this cost is $O_A(T/\log^A T)$ for arbitrarily large fixed $A$. The result with the two signs reversed follows by changing the two reduced residues accordingly.

By Mertens' formula, the sums over $(z,w]$ with weights $1/q$ or $1/(q-1)$ both equal $\lambda-\log(10\lceil\lambda\rceil)+o(1)$. Deleting the primes of $d$ costs $o(1)$. In expanding the powers of these sums, repetitions lose a relative $o(1)$, by the union bound over pairs of slots and $\sum_{q>z}(q-1)^{-2}\ll 1/z$. Hence summing the main terms gives at least

$$
\gg \frac{N}{(\log N)^2}\,
\frac{(\lambda-o(\lambda))^i}{i!}
\frac{(\lambda-o(\lambda))^t}{t!}.
$$

The logarithmic savings above absorb the summed errors. The first factorial ratio is at least $\exp(-o(\lambda))$, and the second is at least $\exp((0.978+o(1))\lambda)$ by Stirling, since $v(1-\log v)>0.978$ on $[0.8,1.2]$. Splitting into eleven cells proves the lemma.

## 2. Correcting moments with signed transfers

Use the rows $I=\{0\}\cup J$, and pick one central row $a\in J$ as an anchor. Inside $J$ choose $r+2$ disjoint ordered blocks $[t,t+10]$ of integers, possible because $11(r+2)<0.4\lambda-2$ eventually. Each active row has a cell of mass at least $H$ in every block.

For each $i\in I$ other than $a$, one can transfer between that row and the anchor, preserving every column sum, to change the row's polynomial sums by exactly $\sigma P(v)$ for all polynomials of degree at most $r$. Here $\sigma$ is any real scalar and $v$ is a target column in $J\cup\{0,\ldots,r+1\}$. The anchor receives the opposite changes. Every subtraction can be made from a heavy cell.

To see this, discard a block containing $v$ if necessary and choose $r+1$ remaining blocks. At a node $b_j$ in block $j$ the Lagrange coefficient is

$$
c_j=\prod_{m\ne j}\frac{v-b_m}{b_j-b_m},\qquad j=0,\ldots,r.
$$

Its sign is determined by the order of the blocks and $v$, independently of the choices inside them. When $\sigma c_j>0$, choose $b_j$ where the anchor is heavy and transfer $\sigma c_j$ to row $i$. For a negative sign choose a heavy cell of row $i$ and reverse the transfer. Compute the magnitudes **after** selecting all nodes. Interpolation proves the assertion. Integer spacing and $|v-b_m|\le1.2\lambda$ give

$$
\sum_j |c_j|\le (1.2\lambda)^r2^r/r! \le \exp(0.15\lambda)
$$

eventually, since $\log(2e\cdot1.2\cdot40)/40<0.15$.

First swap the entire mass $h_{00}$ and an equal amount at a heavy $(a,b)$ into $(0,b),(a,0)$. If $h_{00}=0$ we may use the original table throughout. Next put a reserve of at least $\lfloor N^{1/2}\rfloor$ in each active row at every column $j=1,\ldots,r+1$. For each such column there is a central donor row by the transposed mass lemma with $t=\lceil0.8\lambda\rceil$. Fill each deficit by a rectangle swap, taking the same amount from a heavy central column of the recipient row and giving it to the donor in that column. A donor starts far above the total reserve cost.

Undo the changes of polynomial sums of each non-anchor active row by the transfers just proved, one transfer construction for each signed entry of the initial swaps with its sign reversed. This preserves all column sums, so the anchor's moments are restored automatically. The total mass debited from heavy cells is at most

$$
O\big((h_{00}+|I|(r+1)\sqrt N)e^{0.15\lambda}\big)=o(H).
$$

The correction uses central columns only. The empty origin and the low-column reserves remain intact.

## 3. Integer counts and prime labels

Round the resulting real table within one unit per entry while preserving row and column totals. For completeness, the fractional entries form a bipartite graph with no vertex of degree one, by the integer sums. On an even cycle adjust alternately up and down until one more entry becomes integral without passing a floor or ceiling. Repeat. All previously integral cells remain unchanged.

For each non-anchor active row the discrepancies in the sums of $\binom Rj$ are integers of magnitude $N^{o(1)}$, since rounding affects only $O(\lambda)$ columns of size $O(\lambda)$. The matrix

$$
B_{ji}=\binom ij,\quad 0\le j\le r,\quad 1\le i\le r+1
$$

has determinant 1 by the Vandermonde formula on consecutive integers. Its inverse has entries $N^{o(1)}$ by the cofactor bound $r!\,2^{r(r+1)}$. Correct each non-anchor row using these columns and debit the opposite change in the anchor. The zeroth moment preserves each row sum. The changes, even summed over rows, fit inside the reserves. We now have a nonnegative integer table with the required statistics and empty origin.

Keep the original left sets at their positions. Reassign the right sets among active rows within the stratum according to the new table, using the unchanged column totals. For any one left or right set there are at most $B_*=O((N/z+1)\log N)$ instances of the opposite sets sharing a prime with it. Indeed its primes exceed $z$, each prime occurs at most $N/p+1$ times on the opposite side, and each set has $O(\log N)$ entries. Every active row contains at least $H>2B_*$ positions eventually. For a conflicting pair choose another position in the same row where exchanging the two right sets gives two disjoint pairs. At most $2B_*$ choices are excluded. Each swap decreases the number of conflicts and keeps the count table fixed. This proves the statement.

**Scope.** This is an asymptotic argument. The stated $r$ is extremely conservative and is zero at the numerical scales in this repository. The [finite certificates](coverage.md) are separate computations with their own definitions of order and support.
