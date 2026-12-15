"""Rational checks for the grid obstruction in the endpoint note."""
from fractions import Fraction as F
from math import factorial


def check_constants():
    k = F('3.66')
    eta = F('.47')
    h = F(1, 5000)
    S = 1458*h
    delta = F('.4999')-S
    c = F('.1499')
    d = F('.0099')
    a = 1440*h - 1/k
    r = F('.084')
    def exp_lower(z):
        return sum(z**i / factorial(i) for i in range(21))
    assert exp_lower(k * 34 / 35) > 35
    assert 0 < d < a < 2*d < r < c < S
    assert delta**2/2-(d+h)/eta > F('.0002')
    z = F('2.63')
    assert exp_lower(z) > (r-a)/(2*d-a)
    g = (delta+r)**2/2-(d+h)/eta-(r-2*d+(a-d)*z)/k
    slope = delta+r-(r-d)/(k*(r-a))
    assert g-slope**2/2 > F('.00018')
    assert delta+c > c/(k*(c-a))


if __name__ == "__main__":
    check_constants()
    print("Grid obstruction checked for eta=0.47, b>=0.4999.")
