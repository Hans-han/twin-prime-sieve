"""Evaluate the lattice moment LP by sharing polynomial factors across vertices."""
from fractions import Fraction as Q


def multiply(data, root):
    """Moments of the measure reweighted by (root - d), one order shorter."""
    return tuple((root-i)*v-(i+1)*data[i+1] for i, v in enumerate(data[:-1]))


def extremum(limit, data, lower):
    """Return the same (rational endpoint, lexicographically last roots) as envelope."""
    k = len(data)-1
    if not 1 <= k <= limit:
        raise ValueError("invalid degree")
    first = (1,) if lower else ()
    last = (limit,) if (k-len(first)) % 2 else ()
    stop = limit-len(last)
    denom = 1
    for node in first+last:
        data = multiply(data, node)
        denom *= node

    best = (0, 1, ()) if lower else None

    def visit(lo, values, scale, roots):
        nonlocal best
        if len(values) == 1:
            if best is not None:
                delta = values[0]*best[1]-best[0]*scale
                # Vertices are traversed in increasing lexicographic order.
                # Max takes the last tie, min the first.
                if (lower and delta < 0) or (not lower and delta >= 0):
                    return
            best = (values[0], scale, roots+last)
            return
        for node in range(lo, stop-len(values)+3):
            child = multiply(multiply(values, node), node+1)
            visit(node+2, child, scale*node*(node+1), roots+(node, node+1))

    visit(1+len(first), data, denom, first)
    return Q(best[0], best[1]), best[2]


def timings(repeats=3):
    from pathlib import Path
    from statistics import median
    from time import perf_counter
    import envelope as e
    import overlap

    inputs = []
    for s, joint in overlap.read_blocks(Path(__file__).with_name("expansion_counts.csv")).items():
        if s >= 28:
            h = e.total_hist(s, joint)
            for order in (7, 9, 11, 12, 13):
                for lower in (True, False):
                    inputs.append((len(h)-1, e.moments(h, order), lower))

    elapsed = {f: [] for f in (e.extremum, extremum)}
    reference = None
    for i in range(repeats):
        for fn in list(elapsed)[::1 if i % 2 == 0 else -1]:
            start = perf_counter()
            out = [fn(*args) for args in inputs]
            elapsed[fn].append(perf_counter()-start)
            if reference is None:
                reference = out
            elif reference != out:
                raise ArithmeticError("endpoint or root mismatch")
    print(len(inputs), "endpoints verified")
    for fn, times in elapsed.items():
        print(fn.__module__, "seconds", times, "median", median(times))
    print("median ratio", median(elapsed[e.extremum])/median(elapsed[extremum]))


if __name__ == "__main__":
    timings()
