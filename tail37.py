"""Reprice the terminal outer layers without changing an actual sieve weight."""
INTERVALS = {
    'grid40':[1001405806984721732,1001405806984721733],
    'continuous':[1001742103048353413,1001742103048353414],
}
KNOTS = (12594860,11207203,9988473,8895747,7878701,6885079,5870846,
         4815978,3738479,2698368,1779525,1054369,552322,251792,98285,
         32275,8736,1901,322,41,4)


def reprice(w):
    """Return a copy of the original witness with adjusted auxiliary prices."""
    old = w["price"]
    if len(old)!=1446 or w["op"]!=2**28:
        raise ValueError("unexpected price grid")
    q = list(old)
    for p in range(1180,1446):
        i,r = divmod(p-1180,10)
        cap = KNOTS[-1] if i>=20 else ((10-r)*KNOTS[i]+r*KNOTS[i+1])//10
        q[p] = min(old[p],cap)
    if min(q)<1 or any(a<b for a,b in zip(q,q[1:])):
        raise ArithmeticError("nonpositive or increasing price")
    if q[:1180]!=old[:1180] or 26249+2*1180<=20*(1421-45+36):
        raise ArithmeticError("marked-insertion price altered")
    return dict(w,price=q)


def evaluate(payload):
    """Enclose the two signed lower sums and check the modified transfer."""
    import json
    from hashlib import sha256
    import profile37 as pr
    from li_margin import C,check
    check(sha256(payload).hexdigest()==pr.DIGEST,"unexpected input")
    w = reprice(json.loads(payload))
    prices = w["price"]
    D0 = w["op"]
    check(C*D0 < 2**31*min(prices),"price range")
    # The original proof uses floor((10^6 H - 10i - 262480)/20).
    # For each nonzero cutoff k, every permitted pair with n_k(i)<w_p
    # must satisfy 10(i+j) <= 10^6 H_k. The integer index comparison
    # below is independent of ties and includes the larger layer j in p.
    check(w["T"] == sorted(w["T"]) and len(w["T"])==18, "levels")
    check(w["b"] == sorted(w["b"]) and len(w["b"])==19 and
          w["b"][0]==0 and w["b"][-1]==76300000,"errors")
    for level in w["T"]:
        for i in range(26249):
            k = (level-10*i-262480)//20
            check(k>=0, "negative index")
            if k:
                j = 26248+2*min(k,len(prices))
                check(10*(i+j)<=level, "illegal pairing")
    basis = [pr.Box.of(v,w["scale"]) for v in w["p0"][0]]
    theta = [pr.Box.of(v,w["scale"]) for v in zip(*w["theta"])]
    mu = pr.cell_weights()
    single = pr.erase(basis,mu,theta,36)
    z = pr.grams(basis,mu,{36:single})[36]
    rates = pr.prices(w)
    return {key:pr.interval(z.prod(pr.price_weights(rates,exact)).total(36*pr.H))
            for key,exact in [("grid40",False),("continuous",True)]}


if __name__ == "__main__":
    from pathlib import Path
    import sys
    result = evaluate(Path(sys.argv[1]).read_bytes())
    if result != INTERVALS:
        raise ArithmeticError("unexpected signed lower sums")
    print(result)
