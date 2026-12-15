"""Finite integer certificates for the N=2^38 block of expansion_counts.csv."""

from math import comb
from pathlib import Path
from overlap import read_blocks


def block():
    table = read_blocks(Path(__file__).with_name("expansion_counts.csv"))[38]
    if (max(i+j for i, j in table) != 15 or sum(table.values()) != 1 << 37
            or table[0, 0] != 1406495030):
        raise ValueError("Unexpected sample, support or origin")
    return table


def triangle(degree):
    return [(i, j) for i in range(degree+1) for j in range(degree+1-i)]


def difference(r, vector):
    """Coefficient table of (1-z)^(r+1)(1-w)^(r+1) C(z,w)."""
    basis = triangle(15-2*(r+1))
    if len(vector) != len(basis):
        raise ValueError("Wrong quotient degree")
    result = {}
    for (i, j), x in zip(basis, vector):
        for a in range(r+2):
            for b in range(r+2):
                p = i+a, j+b
                result[p] = result.get(p, 0)+x*(-1)**(a+b)*comb(r+1, a)*comb(r+1, b)
    return {p: v for p, v in result.items() if v}


def endpoint(h, r, vector):
    move = difference(r, vector)
    if any(i+j > 15 or h.get((i, j), 0)+v < 0 or type(v) is not int
           for (i, j), v in move.items()):
        raise ValueError("Not an integer alternative")
    for k in range(r+1):
        for fixed in range(16):
            if (sum(v*comb(i, k) for (i, j), v in move.items() if j == fixed)
                    or sum(v*comb(j, k) for (i, j), v in move.items() if i == fixed)):
                raise ValueError("A row or column moment changed")
    return h[0, 0]+move.get((0, 0), 0)


def upper_five(h):
    """Successive integer bounds in the order justified in strips.md."""
    d = h[5, 9]//6
    k = h[9, 5]//6
    g = (h[5, 8]+6*h[6, 8])//21
    i = (h[8, 5]+6*h[8, 6])//21
    c = (h[5, 8]+36*d+15*g)//6
    j = (h[8, 5]+15*i+36*k)//6
    f = (h[5, 7]+6*h[6, 7]+126*g+70*i)//21
    b = (h[5, 7]+36*c-90*d+15*f-90*g-20*i)//6
    e = (h[7, 5]+15*f-20*g+36*j-90*i-90*k)//6
    a = (h[3, 4]+400*b-300*c+120*d+225*e-300*f
         +225*g-90*j+120*i+15*k)//300
    return [a, b, c, d, e, f, g, j, i, k]


def upper_six(h):
    b, c = h[6, 8]//7, h[8, 6]//7
    return [(h[7, 6]+21*b+49*c)//7, b, c]


def lower(h, r):
    """Solve triangular trailing constraints by zeroing all high-high cells."""
    basis = triangle(15-2*(r+1))
    coeff = [0]*len(basis)
    for t in reversed(range(len(basis))):
        i, j = basis[t]
        p = i+r+1, j+r+1
        coeff[t] = -h.get(p, 0)-difference(r, coeff).get(p, 0)
    return coeff


def intervals():
    h = block()
    # At four these are only feasible witnesses, sufficient for the threshold.
    lows = [-91972610, -33452233, -1958960, -49373, -225, 0, -33453578,
            -7148538, -272380, -3498, -7, -1959099, -272249, -7707, -57,
            -49419, -3458, -45, -239, -7, 0]
    highs = [124627612, 56024830, 3816460, 93999, 490, 0, 56030544, 26173658,
             2350134, 50469, 136, 3818378, 2350856, 537659, 10593, 94234,
             50598, 10619, 492, 139, 0]
    for r, low, high in [(4, lows, highs), (5, lower(h, 5), upper_five(h)),
                         (6, lower(h, 6), upper_six(h)), (7, [], [])]:
        a, b = endpoint(h, r, low), endpoint(h, r, high)
        yield r, a, b, b-a


if __name__ == "__main__":
    for row in intervals():
        print(*row, "feasible only" if row[0] == 4 else "exact extrema")
