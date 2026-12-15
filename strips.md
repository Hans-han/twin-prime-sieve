# Exact integer endpoints from row and column moments

**Hans Han · Finite calculation · 15 December 2026**

We reuse the [sieved block](expansion_counts.csv) with $N=2^{38}$ and $N/2<k\le N$. It contains 137,438,953,472 positions and 1,406,495,030 genuine twin pairs. Let $h_{ij}$ count positions with $i$ distinct eligible prime factors of $6k-1$ and $j$ of $6k+1$. The eligibility cutoff is $p^2\le6k+1$. Supply the largest observed total $H=15$ as a support cap.

For each row separately retain the sums of $\binom jk$ through order $r$. For each column retain the sums of $\binom ik$ through order $r$. These are equivalent to the two strips in [the mixed-moment note](lift.md) by binomial inversion in the unrestricted index. They contain more observations than aggregate moments of $i+j$ through order $2r+1$. A table is feasible if it is nonnegative, integral, has support $i+j\le15$ and matches all the specified sums. Realization by consecutive integers is not required.

| Order in each row and column | Feasible low | Feasible high | Difference | Status |
|---:|---:|---:|---:|---|
| 4 | 1,314,522,420 | 1,531,122,642 | 216,600,222 | Witnesses only |
| 5 | 1,398,787,007 | 1,416,420,022 | 17,633,015 | Exact extrema |
| 6 | 1,406,487,119 | 1,406,530,754 | 43,635 | Exact extrema |
| 7 | 1,406,495,030 | 1,406,495,030 | 0 | Unique table |

Here $B/\lambda=N/(2\log^2 x\log\log x)$ with $x=6N+1$ is about 52,046,007. Hence **5 is the first order attaining the requested width**. For this comparison even $27<\log x<29$ and $3<\log\log x<4$ suffice. The sixth order shrinks the width by a factor above 404. We make no assertion that every intermediate integer is feasible.

## 1. All changes are polynomial multiples

Write $\Delta(z,w)=\sum(g_{ij}-h_{ij})z^iw^j$ for a second table. Taking derivatives at one in either variable separately shows that every feasible change is of the form

$$
\Delta(z,w)=(1-z)^n(1-w)^n C(z,w),\qquad n=r+1,\qquad \deg C\le15-2n .
$$

Indeed the two factors are relatively prime in the polynomial ring and division by each has integral quotient. The total degrees add. Conversely each such integer change preserves the data, subject only to nonnegativity of the new counts. Its change at zero is the constant coefficient of $C$. For $r=7$ the quotient must be zero.

The [program](strips.py) constructs the witness changes, checks nonnegativity and reevaluates the row and column moments as integers. At order 4 it supplies just two feasible examples. At orders 5 and 6 the following bounds certify optimality without relying on any solver.

## 2. Minimum at orders 5 and 6

Expanding the inverse of the two difference factors at infinity gives

$$
 C(0,0)=\sum_{i,j\ge n}\binom{i-1}{n-1}\binom{j-1}{n-1}(g_{ij}-h_{ij}).
$$

All coefficients are positive. Thus setting $g_{ij}=0$ on this upper corner would attain the lower bound. Solve for the coefficients of $C$ in decreasing order of total degree. In the equation for $g_{n+i,n+j}$ the coefficient of $[z^iw^j]C$ is one and all other terms use larger total degree. The computed tables satisfy every remaining constraint, giving changes $-7,708,023$ and $-7,911$ respectively.

## 3. Maximum at order 6

Write $C=a+bw+cz$. The cells $(6,8),(8,6),(7,6)$ in that order require

$$
b\le\lfloor3178/7\rfloor=454,\quad c\le\lfloor3198/7\rfloor=456,\quad
a\le\left\lfloor(218192+21b+49c)/7\right\rfloor\le35724 .
$$

The simultaneous upper choices give a feasible table.

## 4. Maximum at order 5

Write $C=a+bw+cw^2+dw^3+ez+fzw+gzw^2+jz^2+iz^2w+kz^3$. Here $g$ alone denotes a coefficient, and $g_{uv}$ a cell count. In the formulas below $[x]_q=\lfloor x/q\rfloor$. Nonnegativity gives the following successive bounds.

$$
\begin{aligned}
d&\le[h_{59}]_6,& k&\le[h_{95}]_6,\\
g&\le[h_{58}+6h_{68}]_{21},&i&\le[h_{85}+6h_{86}]_{21},\\
c&\le[h_{58}+36d+15g]_6,&j&\le[h_{85}+15i+36k]_6,\\
f&\le[h_{57}+6h_{67}+126g+70i]_{21},\\
b&\le[h_{57}+36c-90d+15f-90g-20i]_6,\\
e&\le[h_{75}+15f-20g+36j-90i-90k]_6,\\
a&\le[h_{34}+400b-300c+120d+225e-300f+225g-90j+120i+15k]_{300}.
\end{aligned}
$$

The single-cell inequalities follow by multiplication. For the other three use $g_{58}+6g_{68}$, $g_{85}+6g_{86}$ and $g_{57}+6g_{67}$, respectively. The [tests](test_strips.py) independently check all ten coefficient vectors.

To justify simultaneous substitution despite negative signs, start with the bounds on $b,e$ in the last numerator. Increasing $c,j,f$ by one separately raises that numerator by at least $6(400)-300$, $6(225)-90$, $2(400+225)-300$, respectively. Hence replace $c,j,f$ by their upper bounds. A unit increase of $d$ now increases $c$ by six and $b$ by 21, and increasing $k$ increases $j$ by six and $e$ by 21. Both raise the numerator. Increasing $g$ by one raises $c$ by two or three, $f$ by six, $b$ by at least twelve and $e$ by at least eleven. Increasing $i$ by one raises $j$ by two or three, $f$ by three or four, and $b,e$ each by at least four. Even the worst increments give a positive change in the last numerator. Thus substituting upper bounds successively is valid.

The resulting coefficient vector in the displayed monomial order is

$$
(9924992,962627,17170,31,962944,208314,3360,17226,3370,34).
$$

The table obtained by multiplication is feasible. Its origin change $9,924,992$ attains the universal integer upper bound.

## Reproduction

~~~sh
python3 strips.py
python3 -m unittest -v test_strips
~~~

Both commands use the saved joint counts and Python's standard library. The [segmented sieve](extend.cpp) and [counting note](extension.md) describe the underlying data. No recent analytic preprint is used in this finite calculation.
