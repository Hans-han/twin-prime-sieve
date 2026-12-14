"""Certified enclosures. Run with Python 3.8+ using no third party modules."""
from fractions import Fraction as Q

import pair_bound as pair
from twin_cert import D, F, f, certify, integral, down, up, fixed


def marked(T, a, b):
    cut = Q(1, 7)
    pivot = Q(1, 4)
    assert Q('.11') <= a < cut < b <= Q('.26')
    # h(t)-t is s*(A-t). Each integral is 1/s times the base primitive.
    pieces = [(a, cut, D, Q(1)), (cut, min(b, pivot), Q(1), Q(1, 2))]
    if b > pivot:
        pieces.append((pivot, b, Q(2, 5), Q(5, 2)))
    bounds = [0, 0]
    for left, right, A, s in pieces:
        assert s * (A - right) > 2*a
        term = integral(T, A, a/s, left, right)
        for i in (0, 1):
            bounds[i] += term[i]/s
    return bounds


def log_bounds(y, terms=128):
    assert 1 <= y <= 10
    z = (y-1)/(y+1)
    acc = 0
    power = z
    for j in range(terms):
        acc += 2*power/(2*j+1)
        power *= z*z
    return acc, acc + 2*power/((2*terms+1)*(1-z*z))


def two_three(a, b, r):
    assert a + 4*b > 1 and 5*b > 1 and a + b < 1
    la = log_bounds((1-a)/a)
    lb = log_bounds((1-b)/b)
    two = [(la[i]+lb[i])/2 for i in (0, 1)]
    four = [r['M_even'][i]-two[1-i] for i in (0, 1)]
    assert four[0] > 0
    mass = [r['M'][i]-four[1-i] for i in (0, 1)]
    bound = [r['S'][i]-r['U_mark'][1-i]-Q(7, 2)*four[1-i] for i in (0, 1)]
    assert mass[0] > 0 and bound[0] > 0
    return dict(M2=two, M4=four, M23=mass,
                threshold23=[bound[i]/mass[1-i] for i in (0, 1)],
                margin23_at_27_20=[bound[i]-Q(27, 20)*mass[1-i] for i in (0, 1)],
                margin23_at_4_3=[bound[i]-Q(4, 3)*mass[1-i] for i in (0, 1)])


def evaluate(a, b):
    a, b = Q(a), Q(b)
    r = certify(a, b)
    r['U_mark'], r['V_mark'] = marked(F, a, b), marked(f, a, b)
    low = [r['S'][i]-r['U_mark'][1-i] for i in (0, 1)]
    r['threshold_mark'] = [low[i]/r['M'][1-i] for i in (0, 1)]
    r['margin_mark_at_4_3'] = [low[i]-Q(4, 3)*r['M'][1-i] for i in (0, 1)]
    r.update(two_three(a, b, r))
    return r


def display(label, interval, digits=16):
    x, y = interval
    assert 0 < x <= y and y-x < Q(1, 10**22), label
    print(f'{label:24s}', fixed(down(x*10**digits), digits),
          fixed(up(y*10**digits), digits))


def main():
    if not __debug__:
        raise SystemExit("Run without -O to enable all checks.")
    print("Fixed sample   a = 0.118   b = 0.221")
    base = evaluate(pair.a, pair.b)
    for key in ('S','H','U','V','M','J','M_even','K_even','threshold','ceiling',
                'U_mark','V_mark','threshold_mark','margin_mark_at_4_3'):
        display(key, base[key], 22 if key == 'K_even' else 16)
    assert base['threshold_mark'][0] > Q('1.35308061')
    assert base['margin_mark_at_4_3'][0] > Q('.04615600')
    I, E = pair.integral_lower(), pair.tail_upper()
    gain = I/6 - Q(7, 2)*E
    print('Pair integral at least    ', pair.lower(I))
    print('Excess mass at most       ', pair.upper(E))
    print('Net improvement at least  ', pair.lower(gain))
    assert gain > Q('.0089921841')
    for key, ceiling in [('V', '1.559533'), ('V_mark', '1.546083')]:
        bound = (base['H'][1]-base[key][0]+Q(7, 2)*base['J'][1]-gain)/base['M'][0]
        assert 0 < bound < Q(ceiling)
        print(f'Upper using {key:6s} + pairs ', pair.upper(bound))
    print()
    print('Two and three factors only   a = 0.120   b = 0.257')
    short = evaluate('0.120', '0.257')
    for key in ('S','U_mark','M','M2','M4','M23','threshold23',
                'margin23_at_27_20','margin23_at_4_3'):
        display(key, short[key])
    assert short['threshold23'][0] > Q(27, 20)
    assert short['margin23_at_27_20'][0] > 0
    assert short['margin23_at_4_3'][0] > Q('.033')
    alpha_hi = short['M2'][1]/short['M23'][0]
    assert Q('1.19') + Q('.21')*alpha_hi < Q('1.35')
    print('All rational comparisons passed.')


if __name__ == '__main__':
    main()
