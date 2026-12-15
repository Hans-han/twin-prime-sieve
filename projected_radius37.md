# Variable endpoint charges with the projected outer sieve

**Hans Han · Conditional numerical comparison · 15 December 2026**

Change the single-site prices in the [361-coefficient calculation](bands37.md) from [terminal repricing](tail37.md) to the [projected outer rates](projected37.md). All geometric definitions and the conservative gate accounting in the [radius comparison](radius37.md) are retained. We reoptimize the trial vectors.

## Results

For the fixed band family and $b=1/2$, before charging gates,

$$
0.9970584<
\max_{w\ne0}\frac{S(w)-C_{1/2}(w)}{I(w)}
<0.9970588.
$$

The full price still prevents this specific comparison from exceeding 1. In the table each interval is open. Its endpoints are strict bounds obtained from explicit feasible vectors and universal obstructions. Each column varies one parameter at a time.

| Auxiliary prices and costs | Critical radius at full price | Critical fraction of the $b=1/2$ price | Critical coefficient of the plain trace $Q$ |
|---|---:|---:|---:|
| Earlier rates, before gates | (0.98560, 0.98569) | (0.15960, 0.15963) | (3.010, 3.012) |
| Projected rates, before gates | (0.91139, 0.91148) | (0.19279, 0.19283) | (3.654, 3.655) |
| Earlier rates, with charges | (1.096, 1.100) | (0.1224, 0.1231) | previously tested at 2.317 |
| Projected rates, with charges | (1.0054, 1.0083) | (0.15018, 0.15110) | (2.855, 2.880) |

Smaller critical radii and larger affordable fractions or coefficients indicate improvement. For example, the affordable fraction of the $b=1/2$ price increases by more than 21.99% after gate charges, using the new lower bound against the old upper bound. The test would still need a price reduction of roughly 85%. The radius parameter is geometric. We have not established a distribution theorem for the larger range or a valid discount on the actual arithmetic charge.

The last column is a separate test of the unweighted double-erasure norm $Q=\|E_{ab}F_w\|^2/D$. For the projected trial named **trace_gated**, write $V=G w$ and $q(V)=\|E_{ab}V\|^2/\|V\|^2$ in the notation of the [band calculation](bands37.md). With the arithmetic hypotheses specified below,

$$
\liminf_{x\to\infty} P_x(V)\le 2.855\,q(V)
$$

would suffice for $H_1\le166$. An alternative sufficient condition is a strict probability bound below $0.14530\%$. This absolute threshold is lower than the approximately $0.17759\%$ for the unchanged arithmetic trial in the projection note. The two probability laws differ. No bound comparing the actual prime-pair probability to the integral has been proved.

## Why the gate accounting is unchanged

A multiplier on two of the existing grid indices does not enlarge the retained root range or alter the support restrictions on the rough labels. Under the projected auxiliary construction, the ordinary diagonal comparison still applies to bounded amplitudes. The projection identities on rough labels are pointwise. The original distribution and nonterminal mixed estimates must still be assumed for this modified trial, as in [the previous band argument](bands37.md). The single fixed-witness theorem would not give those assumptions by itself.

For the positive prices use the new nonincreasing values no greater than one. The negative prices are identical. The ordinary mass, previously used gate caps, and marked residual multiplier involving only $\max(1,(-\pi)_+^2)$ therefore retain their original bounds. The new $S$ is computed using precisely the same uniform residual distribution as before. The all-ones multiplier check encloses the separate [integer contraction](projected37.py).

## Checking the bounds

Both radius and discount tests are those of [the rank-one proof](radius37.md). The plain trace test before charges asks for $S-I>\beta Q$. With gate costs it asks for a bounded symmetric trial and anchors satisfying

$$
S-I> c_0+J_{\rm extra}+K_{\rm extra}
       +\beta\big(\sqrt{Q}+\epsilon\big)^2,\qquad
\epsilon=0.000200835.
$$

The last term bounds $\beta\|E_{ab}V\|^2/D$ by the same uniform gate perturbation estimate. In the rank-one obstruction take $L$ representing $\beta Q$ and $e$ a lower bound on $\sqrt{\beta}\epsilon$. The code uses the same checker with $b-s$ set to an upper enclosure of $\sqrt{2}$ solely to produce that lower bound. No radius interpretation is attached to this substitution. For all three obstructions we discard the two extra nonnegative costs and allow all real multipliers bounded by 1 in absolute value. Alternating components have zero pair trace and strictly negative $S-I$, verified separately.

The [coefficient vectors](projected_radius37.json) use the earlier lower-triangle order at scale $10^9$. The dual triples of test parameter, $\alpha$ and verified lower gap on the original run are

| Test parameter | $\alpha$ | Gap exceeding |
|---|---:|---:|
| $b=1.0054$ | 0.0116 | $7.20\cdot10^{-7}$ |
| $\sigma=0.15110$ | 0.0155 | $3.66\cdot10^{-7}$ |
| $\beta=2.880$ | 0.0100 | $1.86\cdot10^{-6}$ |

The bounded primal vectors pay both extra costs. At $b=1.0083$ the net gain is greater than $2.09\cdot10^{-7}$, and with $\sigma=0.15018$ at radius $1/2$ it is greater than $1.16\cdot10^{-7}$. The plain trace vector has ordinary mass above 0.85 before gating, so the reference denominator remains positive after gating. Its verified net surplus after all charges divided by $(\sqrt Q+\epsilon)^2$ exceeds 2.855. Dividing both sides by the same positive gated mass gives the stated sufficient condition on $P_x(V)$.

## Reproduction

Use the [pinned input](profile37.md#reproduction), existing [interval engine](bands37.cpp) and [replay](projected_radius37.py). The [regression test](test_projected_radius37.py) compiles the same engine and reruns all checks.

~~~sh
c++ -std=c++17 -O3 -ffp-contract=off bands37.cpp -o /tmp/bands37
python3 projected_radius37.py /tmp/prime37-input.json /tmp/bands37
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_projected_radius37
~~~
