"""Two exact checks for the support transfer of support37.md."""
from fractions import Fraction
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
import json
import sys

from profile37 import N, DIGEST
from li_margin import check


def signs(w):
    """One occupied retained position and one insertion."""
    values = w["p0"][0]
    h = values[0]
    check(len(values) == 9 and N == 1422 and min(h) > 0, "zeroth basis")
    count = 0
    for j in range(800,N):
        for i in range(N-j):
            v = sum(t*(35*g[0]*h[j]*h[i]+g[j]*h[0]*h[i]+g[i]*h[0]*h[j])
                    for g,t in zip(values,w["theta"][i+j]))
            check(v < 0, "collapsed profile not strictly negative")
            count += 1
    return count


def obstruction(w):
    """Divisibility condition on the number of zero indices at sum 1421."""
    values = w["p0"][0]
    check(min(values[0]) > 0, "zeroth basis")
    row = w["theta"][N-1]
    den = [Fraction(sum(t*g[j] for t,g in zip(row,values)),
                    values[0][j]).denominator for j in range(N)]
    ob = den[0]//gcd(den[0],prod(den[1:]))
    check(ob > 37, "zero-index obstruction too small")
    return ob


def certificate(payload):
    check(sha256(payload).hexdigest() == DIGEST, "wrong witness")
    w = json.loads(payload)
    return dict(count=signs(w),obstruction=obstruction(w))


if __name__ == "__main__":
    print(certificate(Path(sys.argv[1]).read_bytes()))
