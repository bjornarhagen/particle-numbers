"""479. Integrate each monomial by recurrence and refine the reading one bit at a time."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
T = Q(1, 100)
PAD = Q(1, 10**52)  # Absolute arithmetic uncertainty on a scaled exposure.
ALLOW = Q(3, 10000)  # Separate proven error of the two-term wave model.


def pi():
    def arc(d):
        low = sum(Q((-1)**r, (2*r+1)*d**(2*r+1)) for r in range(100))
        return low, low+Q(1, 201*d**201)

    a, b = arc(5)
    c, d = arc(239)
    unit = 10**105
    cell = (16*a-4*d)*unit//1
    assert cell == (16*b-4*c)*unit//1
    return Q(cell, unit)


PI = pi()


def guards():
    k, u = 400000, 4000
    assert 2+Q(5, 16)+Q(1, 16)+Q(1, 4)+Q(81000, k) < 3
    p = Q(1, 4)
    h, i, j = Q(5, 1000), Q(1, 10000), Q(1, 10**6)
    assert 2*p*T <= h and (2*p+2*p**2)*T**2 <= i and (2*p+6*p**2)*T**3 <= j
    z, zz = Q(54, 10000), Q(2, 10**5)
    assert 17*T/32 <= z and 3*T**2/16 <= zz
    first, second = Q(1216, 100), Q(121, 10)
    assert 12+12*h+3*i+18*h+9*i+j < first
    assert 6+3*(h+z)+6+6*h+i+2*z*(3+h)+zz < second
    assert 3*T**2 == ALLOW
    assert first/(16*u)+second/(4*k)+ALLOW < Q(5, 10000)
    low, high = Q(7345, 10000), Q(7355, 10000)
    assert Q(3, 4)-3*T/2 == (low+high)/2
    assert Q(1009, 1000)**2*high < Q(3, 4) < Q(1011, 1000)**2*low
    assert 11*high < 9*low*(Q(1107, 1000)-Q(1, 10**6))**2
    assert high < 2*Q(368, 1000)
    assert Q(1, 200)**37/factorial(37) < Q(1, 10**115)
    # Endpoint uncertainty <10^-84 in magnitude. The recurrence keeps
    # each moment error below 2*10^-84/v since r<=3 and v>=8000.
    # Coefficients have absolute sum <50 and u^2/v<=u.
    assert 1+Q(3*2, 8000) < 2
    assert 50*10**19*Q(2, 10**84) < PAD


def trim(x):
    return Q(x*10**95//1, 10**95)


def endpoint(v, j, sign):
    # Subtract the nearest signed quarter turn after 2^j whole turns.
    # The phase error is <10^-85, including the error of PI.
    angle = v-(2**(j+1)+Q(sign, 2))*PI
    assert abs(angle) < Q(1, 200) and 2**(j+2) < 10**20
    c = sum((-1)**r*angle**(2*r)/factorial(2*r) for r in range(19))
    s = sum((-1)**r*angle**(2*r+1)/factorial(2*r+1) for r in range(18))
    decay = sum((-T/2)**r/factorial(r) for r in range(37))
    return (-sign*trim(s), sign*trim(c)), trim(decay)


def moments(a, v, end):
    # Integral of s^r exp((a+iv)s) on [0,1], in real and imaginary parts.
    def divide(x, y):
        den = a*a+v*v
        return (a*x+v*y)/den, (a*y-v*x)/den

    re, im = end
    out = [divide(re-1, im)]
    for r in range(1, 4):
        x, y = out[-1]
        out.append(divide(re-r*x, im-r*y))
    return out


def centers(u, j, sign):
    assert 4000 <= u < 10**19
    end, decay = endpoint(2*u, j, sign)
    main = moments(0, 2*u, end)
    damped = moments(-T/2, 2*u, tuple(v*decay for v in end))

    def term(r):
        push = -7*main[r][1]/4+17*T*main[r+1][1]/32+3*damped[r][1]/4
        return u*u*main[r][0]/2+u*T*push

    f, a, b = (term(r) for r in range(3))
    return 3*(f-2*a+b), f


def positive(x):
    assert abs(x) > PAD, 'ambiguous arithmetic'
    return x > 0


def display(x, scale=10**9):
    d = (x-PAD)*scale//1
    assert d == (x+PAD)*scale//1
    return d


def classify(x):
    if positive(x-ALLOW):
        return 1
    return -1 if positive(-x-ALLOW) else 0


def read(n, u, center, stress):
    for b in range(1, 200):
        radius = u*u/2**b
        assert ALLOW <= radius/10
        scaled = center+9*stress*radius/10
        if positive(scaled-10*radius):
            # Ceiling applied to the unrounded estimate. Certify the
            # integer result over the full arithmetic enclosure.
            def bound(y):
                ratio = Q(7355*n*n, 9000)/y
                return 1+isqrt((ratio.numerator-1)//ratio.denominator)

            cap = bound(scaled-PAD)
            assert cap == bound(scaled+PAD)
            return b, max(cap, 2000000)
        assert 11*radius > Q(7345, 10000)
    raise AssertionError('finite menu exceeded planned bit budget')


def write(name, fields, rows):
    with (HERE/name).open('w', newline='', encoding='ascii') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(fields.split())
        w.writerows(rows)


def main():
    guards()
    tests, controls, misses = [], [], []
    for j in (11, 12, 16, 17, 18, 19, 20, 24, 40, 60):
        for sign in (-1, 1):
            n = display(125*(2**(j+1)+Q(sign, 2))*PI+Q(1, 2), 1)
            u = Q(n, 250)
            weighted, flat = centers(u, j, sign)
            for e in (-1, 0, 1):
                b, cap = read(n, u, weighted, e)
                tests.append((j, sign, n, e, display(weighted), b, cap))
                lower, upper = [(1079, 1082), (1053, 1056), (1007, 1010)][e+1]
                size_ok = cap == 2000000 if j == 11 else lower*n < 1000*cap < upper*n
                if not (positive(weighted-Q(7348, 10000)) and positive(Q(7352, 10000)-weighted)
                        and b == 2*j+(7 if e == 1 else 8) and size_ok and n <= cap <= 2*n):
                    misses.append((j, sign, e))
            mixed = weighted+(flat-weighted)/10**6
            sf, sm = classify(flat), classify(mixed)
            controls.append((j, sign, n, display(flat/u), display(mixed), sf, sm))
            if not (positive(sign*flat/u-Q(24, 100)) and positive(Q(26, 100)-sign*flat/u)
                    and sf == sign and sm == (1 if j < 20 else sign)):
                misses.append(('control', j, sign))
    assert len(tests) == 60 and len(controls) == 20
    write('tests.csv', 'j sign n e weighted b N', tests)
    write('controls.csv', 'j sign n flat mix flat_sign mix_sign', controls)
    print('479 certified', len(tests), 'refinements and', len(controls), 'shutter controls')
    print('479 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
