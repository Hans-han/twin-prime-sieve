"""Exhaustive small admissible tuples. Normalize the least shift to zero."""
from itertools import combinations
from math import isqrt


def primes(k):
    return [p for p in range(2,k+1) if all(p % i for i in range(2,isqrt(p)+1))]


def admissible(h):
    return len(h) == len(set(h)) and all(len({x%p for x in h}) < p for p in primes(len(h)))


def search(k, length):
    """Return every normalized k-set of diameter at most length. For k >= 2."""
    if k < 2 or length < 0:
        raise ValueError("expected k >= 2 and nonnegative length")
    # Admissibility at 2 forces every shift to be even. Work with half-shifts.
    size = length//2+1
    masks = [[sum(1 << j for j in range(a,size,p)) for a in range(1,p)]
             for p in primes(k) if p>2]
    answers = set()
    visits = 0

    def visit(pool, step):
        nonlocal visits
        visits += 1
        if bin(pool).count("1") < k:
            return
        while step < len(masks):
            cuts = [pool & m for m in masks[step]]
            step += 1
            if 0 in cuts:
                continue
            for cut in cuts:
                visit(pool ^ cut, step)
            return
        elements = [2*j for j in range(1,size) if pool & (1<<j)]
        for tail in combinations(elements,k-1):
            answers.add((0,)+tail)

    visit((1<<size)-1,0)
    return sorted(answers), visits


def distances(h):
    return sorted((y-x for x,y in combinations(h,2)), reverse=True)


def certify():
    """Bound the span of any strict improvement before searching."""
    # Avoid enumerating large sets of supersets when k is small.
    small = {30:136, 31:140, 33:152, 35:158, 36:162, 37:168}
    for k, length in small.items():
        rows, _ = search(k,length)
        if not rows or any(h[-1]!=length or not admissible(h) for h in rows):
            raise ArithmeticError("minimum width not confirmed")
    smallest, _ = search(37,168)
    h = smallest[0]
    if smallest != [h,tuple(168-x for x in h[::-1])]:
        raise ArithmeticError("unexpected minimizers")
    yield ("target","minimum_long_pairs","span_to_exclude","sets_checked","nodes")
    for target in range(166,154,-2):
        a = sum(gap>target for gap in distances(h))
        t = a-1
        cap = 2*target-small[37-t-1] if t else target
        rows, visits = search(37,cap)
        for v in rows:
            if not admissible(v) or sum(gap>target for gap in distances(v)) < a:
                raise ArithmeticError("counterexample")
        yield (target,a,cap,len(rows),visits)


if __name__ == "__main__":
    import csv
    import sys
    csv.writer(sys.stdout,lineterminator="\n").writerows(certify())
