# Transferring the original discrepancy estimates to a changed grid weight

**Hans Han · Conditional research draft · 15 December 2026**

The [band calculation](bands37.md) raised a question about using the analytic estimates after multiplying the trial by a function of its two endpoint indices. Here we reduce that question to the same ingredient estimates on the original modulus families, even for arbitrary fixed bounded multipliers on all 37 grid indices.

Assume [Li v1](https://hexagonmath.org/pdf/2612.01881v1) (52) for each legal test and layer rectangle needed in the [adaptive comparison](adaptive37.md), on the **original** nonzero coefficient families of §6.1, uniformly over the coherent colourings of §4.4. Keep the ordinary tensor and physical limits, rough-label estimates of §11 and the numerical premises needed in that comparison. We give a reduction conditional on these ingredients. The final scalar inequality for one witness by itself would be insufficient.

## 1. What must be covered

Use a fixed detection position and the arithmetic roots of [Li §§3.2–3.3](https://hexagonmath.org/pdf/2612.01881v1#page=7). Write $F$ for the original mother grid, $G$ for its upper-gated version and $Gw$ for the modified trial. A nonzero erased coefficient after the lower gates requires a 36-slot retained leg with

* squarefree product prime to the wheel, fragment cap $.1499$, all four upper gates and all 45 lower gates passing,
* slot lengths $t_a=\log_x d_a$, total $T=\sum t_a$ and $y=\sum\lfloor t_a/h\rfloor\le1421$, where $h=1/5000$.

These conditions follow from any contributing insertion. In particular the upper gates are monotone under deletion. The total satisfies $T<.2914$ and all layer indices are rounded up at scale $10^5$. The erased coefficient for $G$ could vanish by cancellation even when that for $Gw$ does not.

We claim that whenever $T\ge.16$, there is a reassignment of the primes among retained slots for which the **original** erased coefficient is nonzero. It preserves the entire product, all gates, and the exact layer. The gate conditions count prime fragments across slots, hence are independent of the assignment of each prime.

## 2. Collapsing a leg

If $.16\le T<1422h$, put all primes in one retained slot and write $j=\lfloor T/h\rfloor$. With insertion index $i$, the original grid value has the sign of

$$
\sum_k\theta_k(i+j)
\left(35\frac{p_k(0)}{p_0(0)}
+\frac{p_k(j)}{p_0(j)}+\frac{p_k(i)}{p_0(i)}\right).
$$

This follows by dividing the witness formula by the product of its positive zeroth basis values. The [integer check](support37.py) clears positive denominators and verifies strict negativity for all **193,753** choices with $800\le j\le1421$ and $0\le i\le1421-j$. Contributions outside this support vanish. Inserting divisor 1 passes all arithmetic restrictions and contributes strictly. All other contributions have the same weak sign.

## 3. The final grid slice

For $T\ge1422h$ a full collapse would leave the grid. Instead merge slots until $y=1421$. While $y<1421$, the fractional parts of $t_a/h$ sum to at least one. Choose the shortest initial block whose fractional parts sum to at least one. Their sum is less than two. Moving the whole block into a single slot and leaving its other positions empty raises $y$ by exactly one. This process terminates with the original product intact.

Only insertion index 0 is now available. Write $p_k$ and $\theta_k$ in integer witness units and define

$$
D(j)=\frac{\sum_k\theta_k(1421)p_k(j)}{p_0(j)},\qquad
d_j=\operatorname{denominator}(D(j))
$$

in lowest terms. An original grid zero would imply $\sum_{a=1}^{37}D(j_a)=0$. Let $m$ count the zero indices. The inserted index gives $1\le m\le37$. Multiplying the equality by $P=\prod_{j=1}^{1421}d_j$ makes all positive-index terms integral, even when indices repeat. Thus $d_0\mid mP$. But the [exact computation](support37.py) gives

$$
\frac{d_0}{\gcd(d_0,P)}=149856557>37.
$$

This rules out every such zero. All surviving insertions have the same value, and divisor 1 contributes. This proves the claim.

## 4. Moduli and labels

Take any compatible activation pattern from a modified pair of legs with both totals at least $.16$. Apply the claim to each leg separately. For each active prime select **one** hit on a reassigned leg containing it, using a constant on the other leg. All other primes use constants. This has nonzero amplitude and no owner conflicts. The same active set and hence the same modulus occur on original nonzero legs in exactly the same rectangle. No requirement is imposed on the colour used to witness membership. Indeed (52) sums over the modulus family uniformly for **each** coherent colouring. We may therefore use the original colours required by the modified amplitudes. The fibre bound in [Li (19)–(21)](https://hexagonmath.org/pdf/2612.01881v1#page=11) uses only a uniform bound on the mother coefficients, as explained in [the inner pair proof](innerpair37.md). This transfers the normalized discrepancy estimate.

If a leg has $T<.16$, it is inner and its assigned row is always zero since $.16+.29140<.524960$. Both the original schedule and the adaptive prefixes have this property. The resulting nonordinary pairings all reduce to the prime test. Indeed $U_0=P$, all other inner tests and the terminal agree with $P$ on primes, and $P\cdot V=\Pi$. The product of the two retained legs is below $x^{.4514}$, so after including the wheel each modulus is eventually below $x^{.46}$. Apply [the weighted Bombieri–Vinogradov estimate](hybrid37.md) to this part directly. Equivalently, split the sum of discrepancies by modulus at $x^{.46}$ for the prime test and use membership on the upper part. The centre on the entire rectangle is unaffected.

## 5. What remains unchanged

The centred kernel estimate [Li (53)](https://hexagonmath.org/pdf/2612.01881v1#page=36) is in absolute tensor norm. The bound on an erased coefficient is multiplied by at most $\|w\|_\infty$ when taken from the mother sup norm. Thus the estimate applies before taking the independent diagonal. The same observation covers ordinary pairings and failed lower gates, including the [projected arms](projected37.md). On the diagonal the physical integral now uses the modified profile. Expanding each erasure with its own inserted divisor gives a bounded integrand multiplied by fixed grid functions, with discontinuities only on the existing measure-zero cell boundaries. The same physical weak limits apply. The scalar rough-label factors are unchanged, and the auxiliary projection identities are pointwise.

This transfers the comparison method. All modified physical masses, insertion integrals and gate costs must still be evaluated or bounded separately. For the charge of a changed trial in [the tilted endpoint estimate](tiltedpair37.md), one also needs its stated amplitude bound $|w|\le1$.

## Replay

Use the [pinned witness](profile37.md) with the two exact integer checks and [tests](test_support37.py).
