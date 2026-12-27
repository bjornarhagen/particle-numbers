"""488. Compute individual raw peak intervals at the three candidate returns."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**110
PAD = Q(1, 10**55)
R = Q(5, 2)


def trim(x):
    return Q(x*UNIT//1, UNIT)


def pi():
    def arc(d):
        lo = sum(Q((-1)**i, (2*i+1)*d**(2*i+1)) for i in range(100))
        return lo, lo+Q(1, 201*d**201)
    a, b = arc(5)
    c, d = arc(239)
    assert trim(16*a-4*d) == trim(16*b-4*c)
    return trim(16*a-4*d)


def fade(t):
    assert 0 <= t <= Q(3001, 1000)
    y = Q(1)
    for i in range(110, 0, -1):
        y = trim(1-y*t/(2*i))
    return y


def kappa(t, value):
    c = -1+17*t/32-3*(1-value)/4
    return 1+5*(1-value)/16-c/2+Q(1, 16)


PI = pi()
ALPHA = (3-Q(isqrt(5*UNIT**2), UNIT))/2
T = PI*R*ALPHA
F = fade(T)


def positive(x):
    assert abs(x) > PAD, 'arithmetic did not separate comparison'
    return x > 0


def cell(x, scale=10**9):
    y = (x-PAD)*scale//1
    assert y == (x+PAD)*scale//1
    return y


def guards():
    # Direct PI and root errors <10^-110. Each exponential loses <10
    # units by truncation and the accumulated trims. Before the score
    # all continuous inputs to comparisons are within 10^-100. With
    # height spacing above 10^-10 even a 10^34 factor fits PAD.
    assert 2**111*UNIT < factorial(111)
    assert Q(10**34, 10**100) < PAD
    k, m, t = 40000, Q(1001, 1000), Q(3001, 1000)
    assert positive(t-T-2*PI/k)
    assert positive(T-Q(2999, 1000)) and positive(3-T)
    assert positive(fade(t)-Q(222, 1000))
    assert positive(kappa(T, F)-Q(129, 100)) and positive(Q(131, 100)-kappa(T, F))
    assert 1+17*m*t/16 < Q(42, 10)
    assert m**3*(t+17*m*t*t/32)+Q(9, 64) < 9
    assert 1+m/4+Q(12, k) < Q(1251, 1000)
    assert positive(2-Q(1251, 2000)*PI)
    v = Q(1, k)
    assert 12+8*v/6+(Q(34, 32)+2)*v+(Q(42, 10)+2*v)/4 < 14
    assert (9+Q(10, 32)*v+2*v)/(1-v*v) < 10
    assert 7+v < 8 and 18+4*v < 20
    assert (m+1)*Q(42, 10)*v+Q(1, 10**10) < Q(23, 10**5)
    assert (1-v*PI/4)*(Q(15, 100)-Q(23, 10**5)) > Q(5, 100)+Q(23, 10**5)
    assert 2+20*v+1/(R*R*Q(222, 1000)) < 3
    assert positive((1+PI*v/4)*(1-3*v*v)-1)
    assert positive(1+PI*v/4-(1+3*v*v))
    assert positive(Q(1, 10001)-3*PI*v/4)
    low = Q(9999, 10000)*(PI/2-PI**2*v/8)-Q(601, 100)*v
    high = Q(10001, 10000)*PI/2+Q(601, 100)*v
    assert positive(low**2-Q(246, 100)) and positive(Q(248, 100)-high**2)
    error = Q(335, 10)*v*v+Q(10001, 10000)*20*v+1/(10*R**2*F)
    assert positive(Q(74, 1000)-error)
    assert positive(Q(566, 1000)-Q(45, 100)*PI/R)
    assert positive(Q(178, 100)*PI/R-Q(22, 10))
    assert 1290-283-74 > 930 and 1310+283+74 < 1670
    assert 930*4 > 2480 and 1670*5 < 2460*4
    assert 2*501 < 11*99 and max(1984-1290, 1310-615)+74 < 775


@lru_cache(maxsize=128)
def peak(k, j):
    t = j*PI/k
    a = fade(t)
    return a*(1+kappa(t, a)/(k*k)), 20*a/k**3


def score(n, bias):
    assert 100000 <= n < 10**8
    m = cell(n*ALPHA+Q(1, 2), 1)
    heights = []
    for j in range(m-1, m+2):
        center, error = peak(n/R, j)
        center += Q(bias)/n**2
        heights.append((center-error, center+error))
    assert positive(heights[0][0]-F) and positive(F-heights[2][1])
    if positive(heights[1][0]-F):
        idx = 1
    elif positive(F-heights[1][1]):
        idx = 0
    else:
        return '', '', '', -1
    (a, b), (c, d) = heights[idx:idx+2]
    assert a-d > Q(1, 10**10)
    lo = F*(a-F)/(b-c)**2
    hi = F*(b-F)/(a-d)**2
    if positive(lo-Q(1, 4)) and positive(Q(4, 5)-hi):
        call = 1
    elif positive(Q(1, 4)-hi) or positive(lo-Q(4, 5)):
        call = 0
    else:
        call = -1
    return idx-1, lo, hi, call


def display(values):
    i, low, high, call = values
    if i == '':
        return values
    return i, cell(low), -cell(-high), call


def forecast(i, d, n, values):
    off, low, high, call = values
    if call != int(d == 1) or off != (-1 if i % 2 and d == 3 else 0):
        return False
    ranges = [(60, 68), (94, 103), (151, 160)] if i % 2 == 0 else [(37, 46), (3, 11), (63, 65)]
    x, y = ranges[d-1]
    scale = n/R if i % 2 and d == 3 else Q(1)
    return positive(low-x*scale/100) and positive(y*scale/100-high)


def bits(n):
    b = 0
    while 2**b < 10*n*n:
        b += 1
    return b


def write(filename, header, rows):
    with (HERE/filename).open('w', encoding='ascii', newline='') as out:
        w = csv.writer(out, lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)


def main():
    guards()
    fib = [0, 1]
    while len(fib) <= 40:
        fib.append(fib[-1]+fib[-2])
    tests, controls, misses = [], [], []
    for i in range(26, 38):
        for d in (1, 2, 3):
            n = d*fib[i]
            assert (n in fib) == (d == 1)
            for b in (-1, 0, 1):
                v = score(n, Q(b, 10))
                tests.append((i, d, n, b, *display(v)))
                if not forecast(i, d, n, v):
                    misses.append((i, d, b))
            if i in (26, 27, 36, 37) and d <= 2:
                for u in (-1, 1):
                    v = score(n, u)
                    controls.append((i, d, n, u, *display(v), bits(n)))
                    expected = -1 if i % 2 and d == 2 and u == -1 else 0
                    if not (v[0] == expected and v[3] == int(u != (-1)**i)
                            and bits(n) == bits(fib[i])+2*(d-1)):
                        misses.append(('bias', i, d, u))
    assert len(tests) == 108 and len(controls) == 16
    write('tests.csv', 'i d n b offset low high call', tests)
    write('controls.csv', 'i d n u offset low high call bits', controls)
    print('488 certified', len(tests), 'pairs and', len(controls), 'bias controls')
    print('488 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
