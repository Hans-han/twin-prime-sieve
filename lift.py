"""Exact signed changes of a two-way integer count table.

The keys are (left count, right count). A missing key has mass zero.
All routines are finite algebra. They do not test asymptotic prime estimates.
"""

from collections import defaultdict
from itertools import combinations
from math import comb, prod


def _integer(value, lower=0):
    if type(value) is not int or value < lower:
        raise ValueError(f"Expected an integer at least {lower}")


def _clean(table):
    return {ij: v for ij, v in table.items() if v}


def _nodes(nodes):
    ts = tuple(nodes)
    if not ts:
        raise ValueError("At least one interpolation node is required")
    for t in ts:
        _integer(t, 1)
    if any(x >= y for x, y in zip(ts, ts[1:])):
        raise ValueError("Nodes must be strictly increasing")
    return ts


def bulk_move(nodes, anchor):
    """Clear denominators, split each diagonal, then restore both margins.

    The value at (0,0) is 2**max(nodes) times the positive Vandermonde.
    Mixed moments vanish through total degree len(nodes)-1.
    """
    ts = _nodes(nodes)
    _integer(anchor, 1)
    scale = (1 << ts[-1]) * prod(y-x for x, y in combinations(ts, 2))
    change = defaultdict(int)
    change[0, 0] = scale
    for t in ts:
        numerator = prod(u for u in ts if u != t)
        denominator = prod(u-t for u in ts if u != t)
        coeff, rem = divmod(-scale * numerator, (1 << t) * denominator)
        if rem:
            raise ArithmeticError("Vandermonde failed to clear denominators")
        for i in range(t+1):
            change[i, t-i] += coeff * comb(t, i)

    # Take the row sums before applying either correction. Symmetry gives
    # the identical column sums. At (anchor,anchor) both terms contribute.
    rows = defaultdict(int)
    for (i, _), amount in change.items():
        rows[i] += amount
    for i, amount in rows.items():
        change[i, anchor] -= amount
        change[anchor, i] -= amount
    return _clean(change)


def _residual_coeffs(order, cutoff):
    _integer(order)
    _integer(cutoff, 1)
    coeffs = defaultdict(int)
    for k in range(cutoff):
        c = comb(order+k, k)
        for i in range(order+2):
            coeffs[i+k] += (-1)**i * comb(order+1, i) * c
    return {i: v for i, v in coeffs.items() if v}


def residual_move(order, cutoff):
    """Coefficients of (1-z)^(order+1) sum_{k<cutoff} C(order+k,k)z^k
    times (1-w^cutoff). The origin changes by one.
    """
    coeffs = _residual_coeffs(order, cutoff)
    return {(i, j): sign * value
            for i, value in coeffs.items() if value
            for j, sign in ((0, 1), (cutoff, -1))}


def transfer(nodes, anchor, cutoff, change):
    """Return a signed move with prescribed integer change at the origin.

    The signed quotient rounds toward zero. The signed residual has the
    same sign as change. The caller supplies donor counts to apply_move.
    """
    ts = _nodes(nodes)
    _integer(cutoff, 1)
    if min(ts[0], anchor) < cutoff:
        raise ValueError("The anchor and every node must reach the cutoff")
    if type(change) is not int:
        raise ValueError("The change must be an integer")
    bulk = bulk_move(ts, anchor)
    whole, tail = divmod(abs(change), bulk[0, 0])
    sign = -1 if change < 0 else 1
    result = defaultdict(int)
    if whole:
        for cell, amount in bulk.items():
            result[cell] += sign * whole * amount
    if tail:
        for cell, amount in residual_move(len(ts)-1, cutoff).items():
            result[cell] += sign * tail * amount
    return _clean(result)


def tensor_transfer(nodes, cutoff, change):
    """Tensor squares of two one-variable moves, with exact signed remainder.

    Each row and each column has null moments through len(nodes)-1.
    The bulk unit at the origin is the square of the Vandermonde.
    """
    ts = _nodes(nodes)
    _integer(cutoff, 1)
    if ts[0] < cutoff:
        raise ValueError("Every node must reach the cutoff")
    if type(change) is not int:
        raise ValueError("The change must be an integer")
    scale = prod(y-x for x, y in combinations(ts, 2))
    whole, tail = divmod(abs(change), scale**2)
    sign = -1 if change < 0 else 1
    result = defaultdict(int)

    def add_square(coeffs, multiplier):
        for i, a in coeffs.items():
            for j, b in coeffs.items():
                result[i, j] += multiplier*a*b

    if whole:
        bulk = {0: scale}
        for t in ts:
            numerator = prod(u for u in ts if u != t)
            denominator = prod(u-t for u in ts if u != t)
            bulk[t], rem = divmod(-scale * numerator, denominator)
            if rem:
                raise ArithmeticError("Vandermonde failed to clear denominators")
        add_square(bulk, sign*whole)
    if tail:
        add_square(_residual_coeffs(len(ts)-1, cutoff), sign*tail)
    return _clean(result)


def verify_tensor(move, order, cutoff, change, cap=None):
    """Verify strip moments by checking each separate row and column.

    For fixed i the sums over j against C(j,q) vanish for q <= order.
    Multiplying by C(i,p) and summing gives all p with no degree limit.
    The column checks give the transposed strip. cap limits i+j.
    """
    verify_move(move, order, cutoff, change, cap)
    for (i, j), v in move.items():
        if v and (0 < i < cutoff or 0 < j < cutoff):
            raise ValueError("Tensor move touched a protected coordinate")
    for k in range(order+1):
        rows, cols = defaultdict(int), defaultdict(int)
        for (i, j), v in move.items():
            rows[i] += v*comb(j, k)
            cols[j] += v*comb(i, k)
        if any(rows.values()) or any(cols.values()):
            raise ValueError(f"Nonzero row or column moment at order {k}")
    return True


def apply_move(table, move):
    """Apply a signed move without mutating the input. Reject shortfalls."""
    result = defaultdict(int)
    for source in (table, move):
        for (i, j), amount in source.items():
            _integer(i)
            _integer(j)
            if type(amount) is not int:
                raise ValueError("Nonintegral count")
            result[i, j] += amount
            if result[i, j] < 0:
                raise ValueError(f"Insufficient mass at {(i, j)}")
    return _clean(result)


def verify_move(move, order, cutoff, change, cap=None):
    """Verify all moments and margins directly. Raise ValueError on failure."""
    _integer(order)
    _integer(cutoff, 1)
    if cap is not None:
        _integer(cap)
    if type(change) is not int or move.get((0, 0), 0) != change:
        raise ValueError("Wrong change at the origin")
    rows, cols = defaultdict(int), defaultdict(int)
    for (i, j), v in move.items():
        _integer(i)
        _integer(j)
        if type(v) is not int:
            raise ValueError("Nonintegral change")
        if v and (0 < i+j < cutoff or (cap is not None and i+j > cap)):
            raise ValueError(f"Change outside allowed diagonals at {(i, j)}")
        rows[i] += v
        cols[j] += v
    if any(rows.values()) or any(cols.values()):
        raise ValueError("A marginal changed")
    for p in range(order+1):
        for q in range(order-p+1):
            if sum(v * comb(i, p) * comb(j, q) for (i, j), v in move.items()):
                raise ValueError(f"Nonzero mixed moment of orders {(p, q)}")
    return True


def demo():
    """A synthetic example with a nonzero remainder in each direction."""
    nodes, anchor, cutoff = (3, 5, 6, 9, 11), 4, 3
    scale = bulk_move(nodes, anchor)[0, 0]
    origin = 2*scale+17
    table = {(i, t-i): 10**16 for t in range(1, 16) for i in range(t+1)}
    table[0, 0] = origin
    for target in (0, 5*scale+30):
        diff = target-origin
        move = transfer(nodes, anchor, cutoff, diff)
        verify_move(move, len(nodes)-1, cutoff, diff, cap=15)
        other = apply_move(table, move)
        print(f"Origin {origin} -> {other.get((0, 0), 0)}, "
              f"{len(move)} cells changed, margins and moments verified")


    # A tensor example preserves two infinite strips of mixed moments.
    unit = prod(y-x for x, y in combinations(nodes, 2))**2
    table = {(i, j): 10**20 for i in range(12) for j in range(12)}
    table[0, 0] = 2*unit+17
    for target in (0, 5*unit+30):
        diff = target-table[0, 0]
        move = tensor_transfer(nodes, cutoff, diff)
        verify_tensor(move, len(nodes)-1, cutoff, diff, cap=22)
        other = apply_move(table, move)
        print(f"Tensor origin {table[0, 0]} -> {other.get((0, 0), 0)}, "
              f"{len(move)} cells changed, row and column moments verified")


if __name__ == "__main__":
    demo()
