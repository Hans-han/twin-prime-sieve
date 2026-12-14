"""Rigorous positive savings from two successive Buchstab decompositions."""
from fractions import Fraction as Q
from functools import lru_cache
from verify import evaluate
from twin_cert import tables, D, value
from pair_bound import integral_lower, tail_upper, lower, upper

K = 10**18
MESH = 12000


def ceil(n,d):
    return -(-n//d)


@lru_cache(None)
def table():
    # Order in each row: lower f0, upper f0, lower F0, upper F0.
    m = MESH
    tab = [(0,0,K,K)]*(2*m+1)
    for i in range(2*m,12*m):
        j = i-m
        f,g,F,G = tab[i]
        tab.append((f+tab[j][2]//(j+1),g+ceil(tab[j+1][3],j),
                    F+tab[j][0]//(j+1),G+ceil(tab[j+1][1],j)))
    return tab


def gains(a_milli, scale=8000):
    """Enclose R gains from below. Include A gains only at 118 and 120."""
    assert scale % 1000 == 0 and a_milli in (70,118,120,125)
    if a_milli == 70:
        return Q(0), Q(0)
    a = scale*a_milli//1000
    # Express exponents in units 1/(14*scale).
    def residual(i):
        if 7*i <= scale:
            return 8*scale-14*i
        if 4*i <= scale:
            return 7*(scale-i)
        return 14*scale-35*i

    T = table()
    totals = [0]*4
    end = a if a_milli == 125 else 180*scale//1000
    for i in range(60*scale//1000,end):
        for j in range(40*scale//1000,min(a,i,260*scale//1000-i)):
            if i+j+2 > 260*scale//1000:
                continue
            # Largest old argument and smallest new argument on the cell.
            old = ceil((residual(i)-14*j)*MESH,14*j)
            new = residual(i+j+2)*MESH//(14*(j+1))
            if new <= old:
                continue
            assert 2*MESH < old < new <= 12*MESH
            # For f0(s)/s increasing and F0(s)/s decreasing.
            dl = T[new][0]*old-T[old][1]*new
            du = T[old][2]*new-T[new][3]*old
            factor = (2 if i<a else 1)*scale*MESH
            denom = (i+1)*(j+1)**2*new*old
            k = 0 if i<a else 2
            totals[k] += max(0,dl)*factor//denom
            totals[k+1] += max(0,du)*factor//denom
    return tuple(Q(x,K) for x in (totals if a_milli in (118,120) else totals[:2]))


def binary():
    f,F,B=tables(16)
    def level(i):
        a=Q(i,1000)
        d,e=gains(i)
        return (2/D*value(f,D/a)[0]+d, 2/D*value(F,D/a)[1]-e,
                [x-1 for x in value(B,1/a)], value(f,1/a))
    s,H,ma,fa=level(70)
    t,J,mb,fb=level(125)
    assert s>J and H>=s and J>=t and t>0
    p=Q('.558')
    return dict(control=(mb[0]/ma[1],mb[1]/ma[0]),
                even=(fb[0]/fa[1],fb[1]/fa[0]),
                bounds=(t/H,J/s), margin=(t-p*H)/(1-p),
                fallback= value(f,D/Q('.125'))[0]/value(F,D/Q('.070'))[1])


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O to enable arithmetic checks.')
    for a in (118,120):
        r=evaluate(Q(a,1000),Q(221 if a==118 else 257,1000))
        d,e,g,h=gains(a)
        print(a, list(map(lower,(d,e,g,h))))
        mass = r['M'][1] if a==118 else r['M23'][1]
        L=r['S'][0]+d-r['U_mark'][1]+g-(0 if a==118 else Q(7,2)*r['M4'][1])
        assert L/mass>Q('1.362')
        print('threshold',lower(L/mass),'4/3 margin',lower(L-Q(4,3)*mass),'1.36 margin',lower(L-Q('1.36')*mass))
        if a==118:
            U=r['H'][1]-e-r['V_mark'][0]-h+Q(7,2)*(r['J'][1]+tail_upper())-integral_lower()/6
            assert U/r['M'][0]<Q('1.536140')
            print('upper', upper(U/r['M'][0]))
    result=binary()
    for k in ('control','even','bounds'):
        lo,hi=result[k]
        print(k,lower(lo),upper(hi))
    print('binary margin at 0.558',lower(result['margin']))
    print('binary threshold without refinement',lower(result['fallback']))
    assert result['control'][1] < Q('.498')
    assert result['bounds'][0] > Q('.55852')
    assert result['bounds'][1] < Q('.56147')
    assert result['bounds'][0] < result['even'][0] <= result['even'][1] < result['bounds'][1]
    assert result['margin'] > Q('.01017')
    assert result['fallback'] > Q('.55701')
