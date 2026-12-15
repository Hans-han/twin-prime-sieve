# A projection of the outer Selberg tests for the 37-shift sieve

**Hans Han · Conditional research draft · 15 December 2026**

> The [fourth-gate refinement](gatemass37.md) further increases the continuous surplus to 0.001801713265. The results here isolate the projection alone.

## Result and assumptions

The auxiliary sieve used to bound an outer square can see a larger divisor range on layers whose other 36 coordinates use less support. We spread its harmonic coefficients over this unused range while fixing the auxiliary values on every integer that supports a rough label. This retains all the original nontrivial mixed tests. It also allows shorter intervals in the auxiliary square construction.

Use the notation and hypotheses of [the previous transfer](tail37.md), including the analytic limits in [Li v1 §§10–12](https://hexagonmath.org/pdf/2612.01881v1#page=35), the same price bounds for the rough labels and the [four gate rows](li_margin.md). The actual sieve square, hence its probability law on translates, stays fixed. We do not derive the external analytic inputs or claim a new prime-gap theorem.

| Offset convention | Author's surplus | Previous calculation | New surplus |
|---|---:|---:|---:|
| [40 subcells, §13.5](https://hexagonmath.org/pdf/2612.01881v1#page=43) | 0.000596362134 | 0.001152179235 | 0.001441394358 |
| [Continuous offsets, combined charges](https://github.com/Clrs17/PrimeGaps168/blob/8266961432afddb5f3d1d590947f21d868b82616/numerics/results/target168_rough_book.json) | 0.000926001041 | 0.001488475299 | **0.001775875616** |

The second row gains 19.31% over the previous calculation and 91.78% over the author's corresponding bound. All figures in this comparison are lower bounds in the same reference unit.

## 1. What must be preserved

Write $m=n+h_i$ for the detection site. For squarefree $d$ coprime to the wheel $W$, put

$$
H_d(m)=\prod_{p\mid d}\frac{1-p\mathbf1_{p\mid m}}{p-1},\qquad
G_x(s)=\sum_{d\le x^s}'\frac1{\varphi(d)},\qquad
S_s(m)=G_x(s)^{-1}\sum_{d\le x^s}'H_d(m).
$$

Primes on sums denote the squarefree and wheel restrictions. Let $B_x=(\varphi(W)/W)\log x$. Use the uniform harmonic limit $G_x(s)/B_x=s+o(1)$ on bounded intervals from Li §11.1. Take

$$
b=0.1028,\qquad s=0.208,\qquad s_0=0.089.
$$

Every nonzero nonterminal label $A_k$ in [Li §§2.2, 4.2–4.3](https://hexagonmath.org/pdf/2612.01881v1#page=5) requires that $m$ have no prime divisor at most $x^b$. Indeed the smallest cutoff in the table is $1-2(0.44858)=0.10284>b$, and the prime label itself satisfies the restriction. For

$$
v=(\sqrt{.996},\sqrt{.004}),\qquad V=(v_1 S_s,v_2 S_{s_0}),
$$

keep all inner tests exactly as given, in particular $U(A)=AV/\|V\|^2$ on its support and zero elsewhere. Keep the terminal $vS_{.237}$ as well. Only the **outer** vector paired with them is changed. The failed lower gates still use the original vector $V$.

## 2. Orthogonal projection on each large-prime part

For outer layer $26249\le j\le29140$ set $R=R_j=0.499999-j/10^5$. Then $s<R<2.5b$. Factor $d=an$ uniquely with $p>x^b$ on $a$ and $p\le x^b$ on $n$. Define

$$
U_x(t)=\sum_{\substack{n\le x^t\\p\mid n\Rightarrow p\le x^b}}'
\frac1{\varphi(n)}.
$$

For either $r=s$ or $r=s_0$ form the new arm

$$
S_{r,R}(m)=\frac1{G_x(r)}
\sum_{\substack{a\le x^r\\p\mid a\Rightarrow p>x^b}}'
H_a(m)\,\frac{U_x(r-z)}{U_x(R-z)}
\sum_{\substack{n\le x^{R-z}\\p\mid n\Rightarrow p\le x^b}}' H_n(m),
\qquad z=\log_x a .
$$

The denominator of the fraction is at least one. The coefficient before the normalization lies in $[0,1]$. When $m$ is free of prime factors at most $x^b$, $H_n(m)=1/\varphi(n)$, so **the new arm equals the old one exactly**. In particular, writing $V_j=(v_1 S_{s,R_j},v_2 S_{s_0,R_j})$ gives $U(A_k)\cdot V_j=A_k$ everywhere and $P\cdot V_j=\Pi(m)$ for $P=\Pi(m)v$.

At each fixed $a$, matching the sum of the coefficients weighted by $1/\varphi(n)$ is sufficient for this identity. Among such coefficient vectors supported on $n\le x^{R-z}$, the constant choice above minimizes the squared norm for those same weights by Cauchy–Schwarz. This is an exact finite projection with one constraint per $a$.

## 3. Ordinary pairings

The mixed nonterminal tests are unchanged pointwise. The ordinary pairings involving $V_j$ need a separate check since the new arm depends on more than total size.

On a single leg the product of the retained roots and the auxiliary root is bounded by $x^{.499999}$, since the retained layer contributes at most $x^{j/10^5}$. A terminal leg has exponent at most $.26248+.237=.49948$. The interval average over the wheel can therefore be replaced by the independent local means with negligible error. In detail, expand each factor $H_p$ into a constant and a divisibility test. Each divisibility pattern imposes one progression or is inconsistent. The cost of rounding its count is at most one before multiplying by the coefficients. The $\ell^1$ expansion factor on the two legs is at most $3^{O(\omega(d))}$ for their combined product $d$, since there are at most four copies at a prime. This is $x^{o(1)}$. The number of possible tuples per leg is bounded by $x^{.499999+o(1)}$ by the fixed-order divisor bound. After the $x^{-1+o(1)}$ normalization this gives $o(1)$ error. The constants arising from the finitely many layer coefficients are independent of $x$.

For completeness, at each prime outside the wheel one leg has 37 possibilities for the retained part (empty or one of 36 owners) and an independent auxiliary bit, giving 74 states. Against the uniform residue, the factor for an owner has mean zero and second moment $1/(p-1)$. The shifts are distinct modulo $p$ for large $x$. A product involving two or more different owners has mean $O(p^{-2})$ in absolute value. Indeed at most one owner hits in each residue, that residue has mass $1/p$, and each other factor then has magnitude $1/(p-1)$. Thus the sum of absolute local errors against the matrix diagonal in the two states, with one factor $1/(p-1)$ per selected owner, is $O(p^{-2})$ at each prime. This also covers states with both an auxiliary and a retained owner. By telescoping over primes the absolute error in the product is

$$
O\left(\prod_{p\le x,\ p\nmid W}(1+37/(p-1)+O(p^{-2}))
\sum_{p\nmid W}p^{-2}\right)=o(B_x^{37}).
$$

The product bound uses Mertens' theorem, and the smallest prime outside $W$ tends to infinity. This error is negligible because the erased coefficients before normalization are bounded, the two retained normalizers contribute $O(B_x^{-72})$, the two arm normalizers $O(B_x^{-2})$, and the prime normalization $O(B_x^{37})$. The expression also follows by taking the bounded multiplier through the absolute tensor estimate of Li §11.1.

In the independent diagonal, distinct retained layers are orthogonal. For a same-layer square, the arm contributes the scalar

$$
\frac{B_x}{G_x(r)^2}\sum_a'\frac{U_x(r-z)^2}{\varphi(a)U_x(R-z)},
$$

with the large-prime restriction as in Section 2. The retained diagonal is unchanged. The old scalar was $B_x/G_x(r)\to1/r$. For the saving, set $u=U_x(r-z)/B_x$ and $v'=(U_x(R-z)-U_x(r-z))/B_x$. Then the reduction is precisely

$$
\frac{B_x^2}{G_x(r)^2}\sum_a'\frac1{\varphi(a)}\,\frac{u v'}{u+v'}.
$$

A lower limit of the saving suffices, since the outer square is an expense. No evaluation of the unknown off-support joint prime probability enters this calculation.

## 4. Lower bounds for the saving

Define $D(t)=t$ for $0\le t\le b$ and $D(t)=2t-b-t\log(t/b)$ for $b<t\le .23752$. Uniformly for $0\le u\le v\le .23752$,

$$
\frac{U_x(v)-U_x(u)}{B_x}\ge D(v)-D(u)+o(1).
$$

To see this, begin with the full interval of harmonic mass $v-u+o(1)$ and subtract once for every possible prime factor $p>x^b$. Dropping the coprimality of the remaining part to $p$ only increases this subtraction. The uniform estimate for $G_x$ and reciprocal prime sums give a cost of at most

$$
\int_b^{.23752}\big((v-t)_+-(u-t)_+\big)\,\frac{dt}{t}+o(1)
=\int_u^v(\log(t/b))_+\,dt+o(1).
$$

Uniformity follows by a finite mesh since the clipped difference is uniformly Lipschitz in the endpoints and the mass on $[b,.23752]$ is bounded. Here $1/(p-1)$ may be replaced by $1/p$ at negligible cost. The uniform derivative lower bound on this range is positive since $.23752<eb$.

For the short arm $r=s_0<b$ only $a=1$ occurs. Its diagonal has upper limit at most $1/D(R)$. For the longer arm $r=s$ put $d=R-s$, $f(u,v)=uv/(u+v)$ for positive $u,v$ and set

$$
\begin{aligned}
g_0&=f(D(s),D(R)-D(s)),\\
g_1&=f\big(b-d,d(1-\log((R-b)/b))\big)\log((R-b)/b),\\
g_2&=\frac dR\big(s\log(s/(R-b))-d\log(b/d)\big).
\end{aligned}
$$

These lower bounds for three disjoint parts of the sum before dividing by $s^2$ follow by monotonicity of $f$.

- $g_0$ uses $a=1$.
- $g_1$ uses $a=p$ with $b<z<R-b$. Here $u\ge b-d+o(1)$ and $v'\ge d(1-\log((R-b)/b))+o(1)$.
- $g_2$ uses $a=p$ with $R-b\le z\le s$. Both small-part cutoffs are at most $b$. Thus $u=s-z+o(1)$ and $v'=d+o(1)$. The integral is $d\int_{R-b}^s(s-z)\,dz/(z(R-z))$.

The prime sums use the limiting measure $dz/z$. We have $2b<s<R<s+b$ and ignore the nonnegative saving from products of two large primes. Consequently an admissible upper bound for the outer diagonal is

$$
C_j=.996\left(\frac1s-\frac{g_0+g_1+g_2}{s^2}\right)+\frac{.004}{D(R)}.
$$

[The checker](projected37.py) computes rational upper bounds $\bar C_j$ in multiples of $10^{-14}$, using positive-series logarithm bounds. It checks $0<\bar C_j<C_*=.996/s+.004/s_0$ on all 2892 layers.

## 5. Turning the savings into inner credit

Set $J=26248$, $D_0=2^{28}$, and let $w_p$ be the integers of [the previous terminal repricing](tail37.md). Use an individual auxiliary interval length at every outer layer $j=J+1+p$, $0\le p<2892$,

$$
q_p=\max_{p\le v<2892}
\left\lceil w_{\lfloor v/2\rfloor}\bar C_{J+1+v}/C_*\right\rceil .
$$

Continue $q$ by zero afterwards. Then $0<q_p\le w_{\lfloor p/2\rfloor}$ on the active range, and $q$ is nonincreasing. The averaged squared outer coefficient times its diagonal is at most

$$
\bar C_j D_0/q_p\le C_*D_0/w_{\lfloor p/2\rfloor}.
$$

Use the latter bound, hence **exactly the previous negative prices**, throughout the calculation. All four upper-gate charges remain valid. The gain appears instead in the inner layers.

For inner $0\le i\le J$, replace the paired cutoff by $a_\ell(i)=10^5H_\ell-i-J$ and use $n_\ell(i)=q_{a_\ell(i)}$. The $a_\ell(i)$ are nonnegative integers by the fixed schedule. At $0\le t<q_0$ use $k=\#\{\ell:t<n_\ell(i)\}$ and outer coefficient $D_0\mathbf1_{t<q_p}/q_p$. When this coefficient is active and $k<18$, $q_{a_k(i)}\le t<q_p$ implies $a_k(i)>p$, hence $i+j\le10^5H_k$. The unchanged single test is therefore legal. For $k=18$ the ordinary pairing is covered in Section 3. The outer coefficient still sums to one after dividing by $D_0$. As in [the square argument](tail37.md), the inner price is

$$
\pi_i=\left(1+D_0^{-1}\sum_{\ell<18}(B_{\ell+1}-B_\ell)n_\ell(i)\right)^{-1}.
$$

These prices are nonincreasing, at most one and no smaller than before. The [lower-gate charge](lower37.md) is unchanged since it used only the bound by one for the inner prices and uses the original $V$ to control failed erasures.

## 6. Verification and remaining step

The integer interval replay gives the following lower integers at scale $10^{18}$, each with the next integer as upper endpoint.

| Signed sum | Lower integer |
|---|---:|
| 40 subcells | 1,001,695,022,107,208,710 |
| Continuous offsets | 1,002,029,503,365,176,314 |

In units of $10^{-12}$ the continuous net surplus is bounded below by

$$
1002029503365-1000000000042-253078316-220831-328560
=1775875616.
$$

Under the stated assumptions it suffices for $H_1\le166$ to show, under the same probability law proportional to Li's arithmetic sieve square, that

$$
\liminf_{x\to\infty}\Pr_x(n,\ n+168\text{ both prime})
<\frac{1775875616}{1000000000042}.
$$

This estimate remains unproved. The modified auxiliary diagonal improves the allowance for the true pair. It supplies no estimate for the pair itself.

Use the hash-pinned external witness from [the original replay instructions](profile37.md). Reproduce with

~~~sh
python3 projected37.py /tmp/prime37-input.json
PRIME37_WITNESS=/tmp/prime37-input.json python3 -m unittest -v test_projected37
~~~
