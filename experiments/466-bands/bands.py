"""466. Explicit separation costs and two-harmonic masks, by direct phase reduction."""
import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 10**320
R = Q(5, 2)
PAD = Q(1, 10**80)


def pi():
    def arc(d):
        lower = sum(Q((-1)**r, (2*r+1)*d**(2*r+1)) for r in range(240))
        return lower, lower+Q(1, 481*d**481)

    a, b = arc(5)
    x, y = arc(239)
    value = (16*a-4*y)*W//1
    assert value == (16*b-4*x)*W//1
    return Q(value, W)


def root(q):
    return Q(isqrt((q*W*W)//1), W)


def exp_negative(x):
    # Floor each Taylor magnitude. Sum of errors from each floor
    # is at most exp(2)/W. The analytic tail is below 10^-110.
    assert 0 < x < 2 and 9*2**101*10**110 < factorial(101)
    term = total = W
    for j in range(1, 101):
        term = term*x.numerator//(j*x.denominator)
        total += (-1)**j*term
    return Q(total, W)


PI = pi()
ALPHA = (3-root(5))/2
T = R*PI*ALPHA
A = exp_negative(T/2)
B = 1+5*(1-A)/16
C = -1+17*T/32-3*(1-A)/4
assert PAD < C < Q(1, 64)-PAD and T+PAD < 3
assert Q(222, 1000)+PAD < A < Q(224, 1000)-PAD
assert Q(1242, 1000)+PAD < B < Q(1244, 1000)-PAD


def preliminaries():
    """Numerical guards used before the polynomial comparison."""
    assert Q(45, 100)*(PI+PAD)/R < Q(566, 1000)
    assert Q(566, 1000)+Q(1, 64) < Q(582, 1000)
    assert Q(22, 10)-Q(1, 64) > Q(218, 100)
    assert Q(1242, 1000)-Q(582, 1000)**2 > Q(9, 10)
    assert Q(218, 100)**2-Q(1244, 1000) > Q(9, 10)
    assert Q(218, 300)-Q(582, 1000) > Q(14, 100)
    assert Q(1244, 1000)+Q(224, 16000)+Q(4, 1000) <= Q(1262, 1000)
    assert Q(1244, 1000)+Q(224, 4000)+Q(8, 1000) < Q(131, 100)
    x, y = Q(751, 1000), Q(8, 10)
    assert x-x**3/6+x**5/120 < Q(69, 100)
    assert y-y**3/6 > Q(71, 100)
    assert x+y < (PI-PAD)/2 and Q(71**2-69**2, 10**4) > Q(3, 10**16)
    extra = Q(162002, 10**8)+Q(3, 10000)
    assert 2*Q(1262, 1000)+extra < 3 and 3*(PI+PAD)**2/4 < 8
    height = Q(1242, 1000)*(1-x*x/2)**2-Q(224, 16000)-Q(4, 1000)
    assert height > Q(62, 100)
    assert Q(62, 100)-Q(1262, 9000)-extra > Q(47, 100)
    # exp(2) < 7.5 by summing through degree ten and a geometric tail.
    assert sum(Q(2**i, factorial(i)) for i in range(11))+Q(2**12, factorial(11)) < Q(15, 2)
    assert 15*(PI+PAD)**2/(2*100**2) < Q(75, 10000)
    assert Q(8, 1)/(1-Q(75, 10000)) < 9
    assert Q(47, 100)-9*Q(75, 10000) > Q(4, 10) > Q(582, 1000)**2
    assert Q(9, 1)/Q(14, 100) < 65 and Q(14, 100)**2 > Q(2, 1000)
    assert Q(105, 100)**2*(Q(1244, 1000)+Q(1, 8000)) < Q(1244, 1000)+Q(9, 10)


def bits(error):
    b = 0
    while Q(1, 2**b) > error:
        b += 1
    return b


def costs(d):
    sites = 100*d
    q = 65*16**d
    rho = Q(1, 1000*16**d)
    eps = rho/(8*(4*d+1)*sites**(2*d))
    eta = eps/100
    floor = (10**6+10*q*q)/eps
    assert eta < Q(1, 10000) and floor >= 10**8
    assert (2*q**4/(3*floor**2)+Q(262, 100)*(q+Q(16, 1000))/floor
            + 162002/floor+3*eta < eps)
    assert Q(sites+1, sites-1)**(2*d) < Q(105, 100)
    j, prior, n = 1, 0, 1
    while n/R < floor:
        j, prior, n = j+1, n, prior+n
    row = d, sites, j, bits(eta), bits(eta/(2*n)**2)
    return row, prior, n, eta


def display(value):
    cell = (value-PAD)*10**12//1
    assert cell == (value+PAD)*10**12//1
    return cell


def masks(d, j, before, n, eta):
    # PI, ALPHA differ by <1/W, so direct phase subtraction costs
    # <10^-110 on these counts. The exponential and c err by <10^-100.
    # The root argument is >1. Each product uses bounded operands,
    # leaving PAD=10^-80 for D and both displayed gaps.
    assert n < 10**100
    k = n/R
    p = k*PI*(n*ALPHA-(n-before))
    assert Q(55, 100)+PAD < abs(p) < Q(566, 1000)-PAD
    sign = 1 if p > 0 else -1
    rad = 3*B/4+(4*p-C)**2/4
    assert rad > 1+PAD
    shift = C-p+sign*root(rad)
    assert abs(shift)+PAD < 2
    h = 4*d**5/k
    assert h+7*h**2+6*h**3+h**4 < Q(1, 4)
    error = Q(9*81001, 8)/k
    target = (B-(4*p-C)**2)/4

    def gap(s):
        assert abs(p+s*shift)+PAD < Q(23, 10) and 4*abs(p)+PAD < Q(23, 10)
        return B-(p+s*shift-C)**2-target

    assert abs(gap(1)) < PAD  # The exact match is algebraic.
    for l in (1, 2, 3):
        t = Q(l, 4)
        first, second = gap(1-2*t), gap(t-1)
        margin = error+PAD
        passed = (error < eta/25 and first-margin > 1 and second-margin > Q(19, 10)
                  and (second-first if l < 3 else first-second) > 2*margin)
        yield (d, j, l, display(shift), display(first), display(second)), passed


def write(file, names, values):
    with (HERE/file).open('w', encoding='ascii', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(names.split())
        writer.writerows(values)


def main():
    preliminaries()
    tests, controls, misses = [], [], []
    for d in range(1, 9):
        row, old, n, eta = costs(d)
        if row[2] <= 75 or (controls and row[3]-controls[-1][3] < 19):
            misses.append(('costs', d))
        controls.append(row)
        if d % 2 == 0:
            for j in (row[2], row[2]+1):
                for trial, passed in masks(d, j, old, n, eta):
                    tests.append(trial)
                    if not passed:
                        misses.append(trial[:3])
                old, n = n, old+n
    assert len(tests) == 24 and len(controls) == 8
    write('tests.csv', 'd j l D first second', tests)
    write('controls.csv', 'd sites j bits noise', controls)
    print('466 certified', len(tests), 'masks and', len(controls), 'costs')
    print('466 missed forecasts', misses)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    main()
