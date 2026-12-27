"""481. Form the displayed times, divide, and recover the count from the two drops."""
import csv
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
COUNTS = (10**6, 1346269, 102334155, 10**12, 10**18)
R = Q(5, 2)
SCALE = 10**135
PAD = Q(1, 10**50)


def pi():
    def arc(d):
        low = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(110))
        return low, low+Q(1, 221*d**221)

    a, b = arc(5)
    c, d = arc(239)
    cell = (16*a-4*d)*SCALE//1
    assert cell == (16*b-4*c)*SCALE//1
    return Q(cell, SCALE)


PI = pi()
ROOT = Q(isqrt(2*SCALE**2), SCALE)


def trim(x):
    return Q(x*SCALE//1, SCALE)


def constants(alpha, cot, sin2):
    # Expand the amplitude first, with F'(alpha)/sin(alpha) expressed
    # in terms of cotangent. sin2 here is the square of the sine.
    a = 1+alpha*cot/4
    g = cot*(-a*a/2+5*a/4+alpha**2/32-sin2/8)-alpha*a/4+13*alpha/32
    return alpha, trim(a), trim(g)


LOW = constants(PI/8, 1+ROOT, (2-ROOT)/4)
HIGH = constants(PI/4, 1, Q(1, 2))
D = trim(4/PI+ROOT/4)
H = trim(HIGH[2]/HIGH[0]-LOW[2]/LOW[0]+HIGH[1]/HIGH[0]*D)


def above(x):
    assert abs(x) > PAD, 'ambiguous arithmetic'
    return x > 0


def between(x, left, right, scale=1000):
    return above(x-Q(left, scale)) and above(Q(right, scale)-x)


def guards():
    h = Q(2501, 10**9)
    assert 1 < h*(400000-Q(1, 4))
    assert (1+h/4)*796 < 800 and 796*h < Q(2, 1000)
    assert between(LOW[0], 392, 393) and between(HIGH[0], 785, 786)
    assert all(between(a, 0, 1250) and between(g, 0, 2000) for _, a, g in (LOW, HIGH))
    assert between(D, 1620, 1630) and between(H, -1320, -1270)
    assert between(HIGH[1]/HIGH[0], 0, 1530) and between(HIGH[2]/HIGH[0], 0, 1100)
    # sin(2q) bounded from below with the smaller endpoint, after reflection.
    x = Q(76, 100)
    assert x-x**3/6-6*h > Q(68, 100) and 1+6*h < Q(1001, 1000)
    assert 2*HIGH[0]+Q(2, 100) < PI-x
    assert 8*h**3+(2+h+h*h)*(h+h*h/4)+h/2 < Q(2, 10**5)
    assert Q(2, 10**5)+2*h*h < Q(68, 10000)
    assert Q(1, 5)**3/6+Q(1, 50)+Q(1, 20) < Q(1, 10)
    a = Q(1251, 1000)
    assert Q(125, 100)+2*h < a and a*h+38*h*h < Q(1, 10000)
    assert a**3/6+Q(25, 10)+2*h+Q(29, 10)+Q(85, 100)*a*a+3*a/2 < 10
    assert 8*Q(4, 5)**3+Q(201, 100)*Q(101, 10) < 25
    assert 25*100 < 37*68
    e = (25*h+Q(64, 100000))/Q(68, 100)+Q(512, 10**6)
    assert e < Q(16, 10000)
    assert above(41*LOW[0]-16) and above(21*HIGH[0]-16)
    d, d1, b, c = Q(162, 100), Q(163, 100), Q(153, 100), Q(132, 100)
    u = Q(11021, 10000)
    assert 1-b*h > Q(99999, 100000)
    err = (Q(62, 10000)+(c*b+d1*u)*h+c*u*h*h)/Q(99999, 100000)
    assert err < Q(63, 10000)
    assert (err+c*(c+err)*h/d)/(d-(c+err)*h) < Q(4, 1000)
    assert R*(Q(185, 1000)+Q(5, 4000)+Q(4, 1000)) < Q(476, 1000)
    assert 2*4 < 16
    # Bound the true gap over all pure adjacent inputs.
    scale = 1+h/R
    diff = c*(1-1/scale**2)+2*err
    assert d/(R*scale)-diff > Q(63, 100) and d1/R+diff < Q(68, 100)
    assert Q(4, 5)*Q(68, 100)*scale**2/2 < Q(273, 1000)
    bottom = Q(38, 100)
    assert 6*bottom**3 > Q(273, 1000)
    assert Q(1001, 1000)*Q(273, 1000) < 2*bottom**2
    assert 25*h/bottom**2+Q(1001, 1000)**2*Q(3, 10000) < Q(1, 1000)
    assert 74*(1+Q(403, 775))/Q(775, 1000) < 150
    # PI and ROOT are each within 10^-135. Products in the crossing
    # coefficients (all factors <5) and the single trims above give
    # errors <10^-130 there. Each displayed time is within 10^-128.
    # The shortest is >10^-20, so ratio errors are <10^-105.
    # Dividing by z twice, or propagating through move, fits PAD.
    assert 10**42*Q(1, 10**105) < PAD


def times(p, rate=Q(1), s=0, w=0):
    h = 1/p
    out = []
    for sign, (alpha, a, g) in zip((1, -1), (LOW, HIGH)):
        u = h*(alpha+h*(g*h-a))
        stamp = trim(u+sign*s*Q(3, 10000)*h*u*u)
        assert Q(38, 100)*h < stamp < Q(796, 1000)*h
        out.append(trim(rate*(stamp+sign*w*Q(8, 10000)*stamp**3)))
    assert min(out) > Q(1, 10**20)
    return out


def ratio(t):
    z = 1-2*t[0]/t[1]
    assert z > Q(1, 10**19)
    return z


def floor(x, unit=10**9):
    v = (x-PAD)*unit//1
    assert v == (x+PAD)*unit//1
    return v


def nearest(x):
    return floor(x+Q(1, 2), 1)


def stress(n, j, s, w):
    v = (0, Q(52, 100), Q(-52, 100), Q(3, 10), Q(-3, 10))[j]
    other = -v/2 if j in (1, 2) else v
    observed = [times((n+v)/R, Q(1, 7), s, w),
                times((n+other)/R, Q(1), s, w),
                times((n+other)/R, Q(19, 3), s, w)]
    raw = [R*D/ratio(t) for t in observed]
    offset = R*H/D
    avg = sum(raw)/3
    result, first = avg+offset, raw[0]+offset
    call, alone, omit = nearest(result), nearest(first), nearest(avg)
    row = (n, j, s, w, floor(result-n), floor(first-n), call, alone, omit)
    return row, (call == n and between(result-n, -302, 302)
                 and alone == n+(0, 1, -1, 0, 0)[j] and omit == n+2)


def controls(n, predicted):
    k = n/R
    x, y = times(k), times((n+1)/R)
    l = x[1]/y[1]
    rate = k*(l-1)
    gap = k*k*(ratio(x)-ratio(y))
    move = (y[0]-x[0]/l)/y[0]**3
    naive = 4/(PI*k*ratio(x))
    bits = 0
    tol = (Q(38, 100)*R/(n+1))**3/1000
    while tol*2**bits < 1:
        bits += 1
    row = (n, floor(rate), floor(gap), floor(move), floor(naive), bits)
    ok = (between(rate, 399, 401) and above(gap-300/k-Q(649, 1000))
          and above(Q(652, 1000)-gap-300/k) and between(move, 4200, 4240)
          and between(naive, 780, 790) and bits == predicted)
    return row, ok


def write(name, fields, rows):
    with (HERE/name).open('w', encoding='ascii', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    guards()
    tests, pairs, misses = [], [], []
    for n, bits in zip(COUNTS, (70, 72, 91, 130, 190)):
        for j in range(5):
            for s in (-1, 0, 1):
                for w in (-1, 0, 1):
                    row, ok = stress(n, j, s, w)
                    tests.append(row)
                    if not ok:
                        misses.append(row[:4])
        row, ok = controls(n, bits)
        pairs.append(row)
        if not ok:
            misses.append(('control', n))
    assert len(tests) == 225 and len(pairs) == 5
    write('tests.csv', 'n j s w shift first call alone omit', tests)
    write('controls.csv', 'n rate gap move naive bits', pairs)
    print('481 certified', len(tests), 'reports and', len(pairs), 'controls')
    print('481 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
