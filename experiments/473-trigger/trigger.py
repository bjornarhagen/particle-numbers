"""473. First half-height events by direct series and bisection in k*t."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
COUNTS = (10**6, 1346269, 102334155, 10**12, 10**18)
R = Q(5, 2)
W = 10**115
GUARD = Q(1, 10**95)
PAD = Q(1, 10**40)
HALF = Q(1, 2)


def quarter_turn():
    def atan(d):
        lo = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(100))
        return lo, lo+Q(1, 201*d**201)

    p, q = atan(5)
    u, v = atan(239)
    cell = (4*p-v)*W//1
    assert cell == (4*q-u)*W//1
    return Q(cell, W)


A = quarter_turn()
D = 1/A+Q(1, 4)


def guards():
    t = Q(2, 10**6)
    q = Q(801, 1000)
    assert 3*W < factorial(111)
    assert 1+t+Q(55, 100)*t*t < Q(1001, 1000)
    assert Q(17, 16)*Q(1001, 1000) < Q(11, 10)
    assert Q(1, 8)+t/24+Q(55, 100) < Q(68, 100)
    assert Q(68, 100)*2*Q(1001, 1000) < 2
    assert Q(1, 4)+q/8+t/8+Q(11, 10) < Q(3, 2)
    assert 2*(Q(1001, 1000)**2+Q(1001, 1000)*q)+Q(1001, 1000)**2/2+q/2 < 6
    assert 2+1+1+Q(1, 8) < 5
    assert Q(7853, 10000) < A and A+GUARD < Q(7854, 10000)
    for x in (A-Q(78, 100)-t/4, Q(79, 100)-A-t/4-GUARD):
        assert x-2*x**3/3 > Q(4, 1000)
    assert 3*t < Q(4, 1000)
    assert Q(5, 1000)+5*t+Q(1000, 779)+HALF < Q(19, 10)
    assert 1-Q(2, 3)*Q(6, 1000)**2 > Q(999, 1000)
    assert Q(400000)-Q(1, 4) > 100
    assert (400000-Q(1, 4))*(1-2*Q(6, 1000)**2) > 6+Q(21, 100)
    assert 5+Q(16, 3)*t+8*t/Q(779, 1000)+2/(Q(779, 1000)*A)+1 < 10
    assert Q(5, 1000)*(A+GUARD)/(1-Q(5, 1000)*t) < Q(4, 1000)
    assert R*(Q(185, 1000)+Q(5, 1000)+10*t+Q(4, 1000)+Q(5, 4000)) < Q(49, 100)
    assert 20*t < Q(16, 1000)
    assert D+Q(2, 10) < 2
    assert A/(1+(D+Q(1, 5))/400000) > Q(78, 100)
    assert 1+t*(Q(1, 5)+10*t)/A < Q(1001, 1000)
    assert Q(1001, 1000)*(Q(1, 5)+10*t)/A < Q(26, 100)
    assert Q(1, 5)+10*t < Q(21, 100)
    assert Q(4, 1000)+2*t < Q(5, 1000)


def series(x, mode):
    # |x|<=1. Floor input and every term in units of 1/W.
    # Each dropped unit contributes <3 in total. Tail <1/W.
    assert 0 <= x <= 1
    arg = (x*W)//1
    term, real, imag = W, W, 0
    for i in range(1, 111):
        term = term*arg//(W*i)
        if term == 0:
            break
        if mode == 'decay':
            real += term if i % 2 == 0 else -term
        elif i % 2:
            imag += term if i % 4 == 1 else -term
        else:
            real += term if i % 4 == 0 else -term
    return Q(real, W), Q(imag, W)


def raw(time, omega):
    c, s = series(omega*time, 'angle')
    return series(time/2, 'decay')[0]*(c-s/omega)**2


@lru_cache(maxsize=128)
def event(n, slope, sign):
    assert 10**6 <= n < 10**19 and abs(slope) <= Q(1, 4)
    k = n/R
    omega = k+slope

    def residual(arg):
        time = Q(arg, W)/k
        return raw(time, omega)+sign*time/250-HALF

    low, high = 78*W//100, 79*W//100
    assert residual(low) > GUARD and residual(high) < -GUARD
    # Absolute evaluation error <10^4/W<GUARD. The absolute derivative
    # with respect to k*t exceeds .9 in the entire bracket by (1).
    for _ in range(260):
        mid = (low+high)//2
        diff = residual(mid)
        if abs(diff) <= GUARD:
            return Q(mid, W)/k
        if diff > 0:
            low = mid
        else:
            high = mid
    assert high-low < W//10**78
    return Q(low+high, 2*W)/k


def floor_cell(x, scale=10**9):
    # Error in k*t <10^-78. Even reciprocal time and count shifts
    # magnify this by <10^21. The t* brightness tilts divide by t*,
    # which is >10^-19, so PAD covers all displayed quantities.
    value = (x-PAD)*scale//1
    assert value == (x+PAD)*scale//1, 'unresolved cell'
    return value


def trial(n, j, s, b):
    slopes = [(Q(0),)*3, (Q(26, 125), Q(-13, 125), Q(-13, 125)),
              (Q(-26, 125), Q(13, 125), Q(13, 125)),
              (Q(3, 25),)*3, (Q(-3, 25),)*3][j]
    estimates = []
    for slope in slopes:
        time = event(n, slope, s)
        stamp = time+b*time*time/250
        estimates.append(R*(A/stamp-D))
    mean = sum(estimates)/3
    shift = mean-n
    row = (n, j, s, b, floor_cell(shift), floor_cell(estimates[0]-n),
           floor_cell(mean+HALF, 1), floor_cell(estimates[0]+HALF, 1),
           floor_cell(mean+R*D+HALF, 1))
    assert abs(abs(shift)-Q(319, 1000)) > PAD
    expected = n, n+int(j == 1)-int(j == 2), n+4-int(j == 4 and s == 1 and b >= 0)
    return row, abs(shift) < Q(319, 1000) and row[6:] == expected


def control(n):
    k = n/R
    stamp = A/(k+D+Q(1, 5))
    gap = 1/event(n+1, Q(0), 0)-1/event(n, Q(0), 0)
    tilts = [(HALF-raw(stamp, m/R))/stamp for m in (n, n+1)]
    tolerance = (Q(78, 100)/((n+1)/R))**2/200
    bits = 0
    while Q(1, 2**bits) > tolerance:
        bits += 1
    tests = [gap-Q(509, 1000), Q(510, 1000)-gap,
             Q(1, 1000)-abs(tilts[0]+Q(1, 5)), Q(1, 1000)-abs(tilts[1]-Q(1, 5))]
    assert all(abs(x) > PAD for x in tests)
    passed = min(tests) > 0 and (n != 10**18 or bits > 120)
    return (n, floor_cell(stamp, 10**25), floor_cell(gap), *map(floor_cell, tilts), bits), passed


def write(file, names, rows):
    with (HERE/file).open('w', encoding='ascii', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(names.split())
        writer.writerows(rows)


def main():
    guards()
    tests, controls, misses = [], [], []
    for n in COUNTS:
        for j in range(5):
            for s in (-1, 0, 1):
                for b in (-1, 0, 1):
                    row, ok = trial(n, j, s, b)
                    tests.append(row)
                    if not ok:
                        misses.append(row[:4])
        row, ok = control(n)
        controls.append(row)
        if not ok:
            misses.append(('control', n))
    assert len(tests) == 225 and len(controls) == 5
    write('tests.csv', 'n j s b shift first call alone naive', tests)
    write('controls.csv', 'n stamp gap left right bits', controls)
    print('473 certified', len(tests), 'event sets and', len(controls), 'pairs')
    print('473 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
