"""469. Directly compute the three synthetic readings and invert their ratios."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 10**84
TINY = Q(1, 10**45)
PAD = Q(1, 10**22)
R = Q(5, 2)
INDICES = (31, 32, 35, 36, 40, 41)
FIB = [0, 1]
for _ in range(40):
    FIB.append(sum(FIB[-2:]))


def pi():
    def arc(a):
        first = sum(Q((-1)**j, (2*j+1)*a**(2*j+1)) for j in range(90))
        return first, first+Q(1, 181*a**181)

    x, y = arc(5)
    u, v = arc(239)
    p = (16*x-4*v)*W//1
    assert p == (16*y-4*u)*W//1
    return Q(p, W)


def root(x):
    return Q(isqrt(x*W**2//1), W)


assert 3**5*5**131*W < factorial(131)


@lru_cache(maxsize=8192)
def series(x, angle=True):
    """Taylor terms with each magnitude rounded down in units of 1/W."""
    assert abs(x) <= 5
    a, b = abs(x.numerator), x.denominator
    term, real, imag = W, W, 0
    for j in range(1, 131):
        term = term*a//(j*b)
        if not term:
            break
        if angle:
            if j % 2:
                imag += term if j % 4 == 1 else -term
            else:
                real += term if j % 4 == 0 else -term
        else:
            real += term if x >= 0 or j % 2 == 0 else -term
    return Q(real, W), Q(imag if x >= 0 else -imag, W)


PI = pi()
GAMMA = PI*(3-root(Q(5)))/2
TIME = R*GAMMA
C = -1+17*TIME/32-3*(1-series(-TIME/2, False)[0])/4
CG, SG = series(GAMMA)
C4, S4 = series(4*GAMMA)
RESIDUE = 89*GAMMA-34*PI
MASK = -RESIDUE/S4


def guards():
    # PI and sqrt(5) within 1/W. Each dropped unit in the series contributes
    # less than exp(5)/W over all subsequent terms. Analytic tail <1/W.
    assert 2 < TIME < Q(299996, 100000)-TINY
    assert PI*R/8 < 1-TINY and abs(C) < Q(1, 64)-TINY
    assert series(Q(3, 2), False)[0]+TINY < Q(9, 2)
    assert 1+Q(5, 16)+Q(1, 16)+Q(1, 4)+Q(81001, 400000) < 2
    assert Q(1, 4)+Q(17*5, 16) < 6
    assert Q(106, 2000000)+Q(8, 1000) < Q(81, 10000)
    assert PI/8-Q(1, 4000000) > Q(39, 100)+TINY
    assert PI/4+Q(1, 4000000) < Q(79, 100)-TINY
    assert series(Q(39, 100))[1]-TINY > Q(38, 100)
    assert series(Q(79, 100))[0]-TINY > Q(70, 100)
    assert Q(501, 1000)**2 < Q(1, 2) and Q(86, 100)**2 < Q(3, 4)
    assert 4 < 11*Q(38, 100) and 2 < 3*Q(86, 100)
    assert 44*Q(81, 10000)/(PI-TINY) < Q(114, 1000)
    assert Q(114, 1000)+R*(PI*R/64+abs(TIME-3*PI*R/8)/4)+TINY < Q(46, 100)
    assert Q(2901, 10**6)+Q(100002, 1000*2000000) < Q(4, 1000)
    assert Q(39, 10000)+Q(53, 2000000) < Q(4, 1000)
    assert abs(RESIDUE)+TINY < Q(16, 1000) and abs(S4)-TINY > Q(99, 100)
    assert abs(MASK)+TINY < Q(162, 10000)
    assert 89/R+Q(1, 4)+Q(996, 2000000) < 36
    for amp, order in ((Q(162, 10000), 4), (Q(1, 4), 1)):
        a, b, c, d = (amp*(order/R)**l for l in range(1, 5))
        assert max(a, b+a*a, c+3*a*b+a**3,
                   d+4*a*c+3*b*b+6*a*a*b+a**4) < Q(1, 4)


@lru_cache(maxsize=256)
def ideal(n, N, case, site):
    assert 2000000 <= N < 10**9 and N <= 2*n <= 2*N
    delta = slope = Q(0)
    if case == 3:
        weight = (1, 0, -1, 0)[site]
        delta, slope = weight*SG/4, weight*CG/(4*R)
    if case == 4:
        delta, slope = MASK*S4, 4*MASK*C4/R
    k = n/R
    turns = (n*GAMMA+PI/2)//PI
    assert 0 <= turns <= n
    alpha = 2*(n*GAMMA-turns*PI+delta-C/k)
    beta = PI*R*(k+slope)/(4*N)
    return tuple(series(alpha+j*beta)[0] for j in (-1, 0, 1))


@lru_cache(maxsize=1024)
def invert(target, sine):
    """Monotone bisection. All finite examples have interior solutions."""
    lo, hi = 39*W//100, 79*W//100
    index = int(sine)
    direction = 1 if sine else -1
    assert direction*(target-series(Q(lo, W))[index]) > TINY
    assert direction*(series(Q(hi, W))[index]-target) > TINY
    for _ in range(120):
        mid = (lo+hi)//2
        difference = direction*(series(Q(mid, W))[index]-target)
        if abs(difference) < TINY:
            return Q(mid, W)
        if difference < 0:
            lo = mid
        else:
            hi = mid
    return Q(lo+hi, 2*W)


def report(n, N, case, site, stress):
    left, middle, right = ideal(n, N, case, site)
    assert abs(middle) > Q(7, 100)+TINY
    noise = (1 if middle > 0 else -1)*Q(78*stress, 10000*N)
    x, y, z = left+noise, middle-noise, right+noise
    assert abs(abs(y)-Q(1, 2)) > TINY
    via_sum = invert((x+z)/(2*y), False)
    if abs(y) >= Q(1, 2):
        return 1, via_sum, via_sum
    via_difference = invert(abs(x-z)/(2*root(1-y*y)), True)
    return 0, via_difference, via_sum


# With n<10^9 the reduced angles err by <10^-65, and all ratios by
# <10^-60 (|middle|>.07, and the other denominator exceeds .86).
# Bisection gives an angle error <10^-35 including early termination
# by the derivative guards. Multiplying by 4N/pi thus costs <PAD.
def cell(value, scale=10**9):
    x = (value-PAD)*scale//1
    assert x == (value+PAD)*scale//1
    return x


def trial(j, case, stress):
    f = FIB[j]
    N = 2*f
    n = f+(0, 1, 2, 2, 89, f)[case]
    rows = [report(n, N, case, i, stress) for i in range(4)]
    flags, angles, sums = zip(*rows)
    shift = sum(angles)*N/PI-n
    only = sum(sums)*N/PI-n
    if stress == 0 and case != 4:
        assert max(abs(shift), abs(only)) < PAD
        display = 0
    else:
        display = cell(shift)
    return (j, case, stress, n, sum(flags), display,
            cell(n+shift+Q(1, 2), 1), cell(n+only+Q(1, 2), 1))


def control(j):
    f = FIB[j]
    N = 2*f
    pure = ideal(f, N, 0, 0)
    mask = ideal(f+89, N, 4, 0)
    values = [f*abs(x-y) for x, y in zip(pure, mask)]
    error = Q(106, N)+PAD
    passed = (values[1]+error < Q(1, 1000)
              and all(13+error < values[i] < 14-error for i in (0, 2)))
    return (j, N, *map(cell, values)), passed


def write(file, title, rows):
    with (HERE/file).open('w', encoding='ascii', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(title.split())
        writer.writerows(rows)


def main():
    guards()
    tests, controls, misses = [], [], []
    for j in INDICES:
        for a in range(6):
            for t in (-1, 0, 1):
                row = trial(j, a, t)
                tests.append(row)
                n = row[3]
                if (row[4] != (4, 4, 0, 1, 4, 4)[a] or row[6] != n
                        or row[7] != n-t*int(a == 2)):
                    misses.append((j, a, t, row[4:]))
        row, passed = control(j)
        controls.append(row)
        if not passed:
            misses.append(('mask', j))
    assert len(tests) == 108 and len(controls) == 6
    write('tests.csv', 'j a t n sum shift call only', tests)
    write('controls.csv', 'j N left middle right', controls)
    print('469 certified', len(tests), 'frame sets and', len(controls), 'gaps')
    print('469 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
