"""484. Predict maxima, compare inferred elapsed times and average the local rates."""
import csv
from fractions import Fraction as Q
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
R = Q(5, 2)
UNIT = 10**110
PAD = Q(1, 10**53)


def trim(x):
    return Q(x*UNIT//1, UNIT)


def pi():
    def arc(d):
        lo = sum(Q((-1)**r, (2*r+1)*d**(2*r+1)) for r in range(98))
        return lo, lo+Q(1, 197*d**197)
    a, b = arc(5)
    c, d = arc(239)
    assert trim(16*a-4*d) == trim(16*b-4*c)
    return trim(16*a-4*d)


def limit():
    # T=4 atanh(1/3). Bound the remaining terms geometrically.
    s = sum(Q(4, (2*i+1)*3**(2*i+1)) for i in range(124))
    assert trim(s) == trim(s+Q(5, 249*3**249))
    return trim(s)


PI = pi()
T = limit()


def sine(x):
    assert abs(x) < 2
    y = Q(1)
    for i in range(55, 0, -1):
        y = trim(1-x*x*y/(2*i*(2*i+1)))
    return trim(x*y)


def fade(t):
    assert 0 < t <= Q(3, 2)
    y = Q(1)
    for i in range(90, 0, -1):
        y = trim(1-t*y/(2*i))
    return y


def greater(x):
    assert abs(x) > PAD
    return x > 0


def cell(x, unit=10**9):
    d = (x-PAD)*unit//1
    assert d == (x+PAD)*unit//1
    return d


def guards():
    # The series remainders and accumulated truncations are <10^-105.
    # At most 10^19 copies of PI are used. All reported estimates,
    # floors and stopping decisions except exact zero are padded by
    # 10^-53, allowing for another factor of 10^19 and constants.
    assert 2**113*UNIT < factorial(113) and UNIT < factorial(91)
    assert Q(10**45, 10**105) < PAD
    k = 400000
    assert 1000000*(Q(1, 4)+Q(17, 32*k)) < k
    assert greater(fade(Q(3, 2))-Q(46, 100))
    assert Q(2, k*k)+Q(1, 10000) < Q(11, 100000)
    assert Q(46*29989, 10**7) > Q(10011, 100000)
    assert 2*999999*51 > 10**8 and greater(4/PI**2-Q(4, 10))
    assert Q(51, 100)**2/(4*Q(46, 100)*Q(4, 10)) < Q(1, 2)
    assert greater(fade(Q(138, 100))-Q(501, 1000))
    assert greater(Q(497, 1000)-fade(Q(14, 10)))
    assert greater(fade(Q(1401, 1000))-Q(49, 100))
    assert greater(Q(1, 1000)-3*PI*10**6/(2*999999*k))
    assert greater(Q(138, 100)*Q(999999, 10**6)-Q(43, 100)*PI)
    assert greater(Q(46, 100)*PI-Q(1401, 1000)*Q(1000001, 10**6)-Q(1, k*k))
    assert Q(5, 2*k)+Q(1, 4300) < Q(25, 100000)
    assert Q(2, 489)*1000*Q(25, 100000) < Q(11, 10000)
    assert Q(11, 10000)*Q(1000002, 10**6)/Q(1379, 1000) < Q(1, 1000)
    assert Q(1, k)*Q(100, 138) < Q(2, 10**6)
    assert R*(Q(185, 1000)+Q(5, 4000)+Q(11, 8000)+Q(1002, 10**6)) < Q(472, 1000)
    assert Q(184, 1000)*(Q(46, 100)*Q(1000001, 10**6)/R+Q(1, 10**6)) < Q(5, 100)
    for amp, freq in [(Q(3, 5), 1), (Q(1, 10), 3)]:
        v = freq/R
        d = amp*v
        pairs = [(0, d), (d**2, v*d), (3*v*d*d, v*v*d+d**3),
                 (d**4+4*v*v*d*d, v**3*d+6*v*d**3)]
        assert all(16*(x*x+y*y) < 1 for x, y in pairs)
    assert greater(Q(1387, 1000)-T) and greater(T-Q(1386, 1000))
    assert greater(PI-Q(1387+347+1400, 1000)-Q(1, k))
    assert greater(Q(49, 10)-PI-Q(1387+347, 1000)-Q(1, 5000))
    assert Q(1, 5000)+Q(89, 40*k) < Q(21, 100000)*Q(999999, 10**6)
    assert (Q(105, 10**6)+Q(5, 2*k))*(Q(46, 100)+Q(1, k)) < Q(1, 10000)
    assert greater(Q(26, 100)-fade(Q(138, 100))/2-Q(11, 10**5))


def estimate(n, cap, delta, stress):
    k = n/R
    assert 10**6 <= n < 10**19
    assert greater(k*T-cap*PI+Q(1387, 1000)) and greater(Q(278, 1000)-k*T+cap*PI)
    for j in (cap, cap+1):
        wait = (j*PI-delta+Q(stress, 5000))/k
        assert greater(Q(49, 10)-abs(k*(wait-T)))
        assert greater(wait-Q(138, 100)) and greater(Q(1401, 1000)-wait)
        if greater(wait-T):
            return j, R*j*PI/wait
    raise AssertionError('no stop at either proposed swing')


def trial(n, cap, r, a, s, d):
    j, x = estimate(n, cap, d, s)
    l, y = estimate(n, cap, -d/2 if a in (1, 2) else d, s)
    result = (x+y+y)/3
    # Pure, unperturbed reports invert to the exact count algebraically.
    if a == s == 0:
        assert result == x == n
        shift = first = 0
    else:
        shift, first = cell(result-n), cell(x-n)
    call, alone = cell(result+Q(1, 2), 1), cell(x+Q(1, 2), 1)
    ok = ((a != 1 or j == cap+1) and (a != 2 or j == cap)
          and greater(Q(181, 1000)-abs(result-n)) and call == n
          and alone == n+(0, 1, -1, 0, 0)[a])
    return (r, n, a, s, j, l, shift, first, call, alone), ok


def controls(n, cap, r):
    j, x = estimate(n-1, cap, 0, 0)
    l, y = estimate(n-2, cap, 0, 0)
    call0, call1 = cell(x+Q(1, 2), 1), cell(y+Q(1, 2), 1)
    gap = n*(fade(cap*PI*R/(n-1))-fade(cap*PI*R/(n-2)))
    guard = 6*n*R**2/(n-2)**2
    bits = 0
    while 2**bits < 10000*(cap+1):
        bits += 1
    passed = (j == l == cap and call0 == n-1 and call1 == n-2
              and greater(gap-guard-Q(346, 1000)) and greater(Q(347, 1000)-gap-guard)
              and bits == r+14)
    return (r, n, j, l, call0, call1, cell(gap), bits), passed


def write(filename, fields, rows):
    with (HERE/filename).open('w', encoding='ascii', newline='') as out:
        writer = csv.writer(out, lineterminator='\n')
        writer.writerow(fields.split())
        writer.writerows(rows)


def main():
    guards()
    p, q = 3*sine(T/R)/5, sine(3*T/R)/10
    tests, pairs, misses = [], [], []
    for r in (18, 24, 32, 40, 58):
        cap = 2**r
        n = cell(R*cap*PI/T+Q(1, 2), 1)
        for a, d in enumerate((Q(0), p, -p, q, -q)):
            for s in (-1, 0, 1):
                row, passed = trial(n, cap, r, a, s, d)
                tests.append(row)
                if not passed:
                    misses.append(row[:4])
        row, passed = controls(n, cap, r)
        pairs.append(row)
        if not passed:
            misses.append(('control', r))
    assert len(tests) == 75 and len(pairs) == 5
    write('tests.csv', 'r n a s j0 j1 shift first call alone', tests)
    write('controls.csv', 'r n j0 j1 call0 call1 gap bits', pairs)
    print('484 certified', len(tests), 'reports and', len(pairs), 'pairs')
    print('484 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
