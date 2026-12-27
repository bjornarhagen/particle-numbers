"""Reconstruct 534 on a binary grid, bounding centers and comparing all decisions."""

import argparse
import csv
from functools import lru_cache
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
G = 1 << 470
TOL = Q(1, 10**55)
R = Q(5, 2)
K = 4*10**6
A = 40000


def grid(x):
    return floor(x*G)


def series(x, kind):
    a = grid(x)
    assert abs(x) <= 2
    if kind == "exp":
        term = value = G
        for j in range(1, 111):
            term = term*a//(G*j)
            value += term
    else:
        sine = int(kind == "sin")
        term = value = a if sine else G
        for j in range(2+sine, 112, 2):
            term = -term*a*a//(G*G*j*(j-1))
            value += term
    return Q(value, G)


def log(ratio):
    # Twice atanh, including negative inputs.
    z = grid((ratio-1)/(ratio+1))
    assert abs(z) < G//6
    val = term = z
    for j in range(1, 100):
        term = term*z*z//G**2
        val += term//(2*j+1)
    return Q(2*val, G)


PI = Q(grid(4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                  for d in (2, 3) for j in range(245))), G)
T = 5*PI/4
F = 1/series(T/2, "exp")


def safe(x):
    assert abs(x) > TOL
    return x > 0


def cut(x):
    assert floor(x-TOL) == floor(x+TOL)
    return floor(x)


def margins():
    assert factorial(111) > 2**111*G and 6**201 > G
    assert Q("3.14159") < PI < Q("3.14160")
    bound = Q("4.5")
    damp = series(bound/4, "exp")**-2
    assert Q(".105") < damp < Q(".106")
    assert -1+17*bound/32-3*(1-damp)/4 < Q(".73")
    assert 3*Q("1.01")**2-Q(17, 16) < 2
    source = 1+12*bound+64*(1+(bound**2-1)/2)
    assert source == 735
    u = 2*bound**2
    assert u/(42*41) < Q(1, 2)
    assert sum(u**i/factorial(2*i) for i in range(20))+2*u**20/factorial(40) < 300
    assert Q("2.02")*(source*300+1)+4+Q(4, K) < 446000
    assert Q("1.875")+Q(446005, K) < 2
    assert Q("2.71")-72/PI**2+6*Q(".52") < -1

    noise = 1/Q(".105")+2*R**2/3162
    assert 2*noise/(1-noise/(3162*10**7)) < Q("19.1")
    assert Q(".2")*(bound-T)/R < Q(".05")
    assert Q(".121") < bound-T

    first = 600000
    assert threshold(first) < 10**7
    assert threshold(640000) == 10342400
    assert threshold(660000) == 10942800
    more = 1+Q(1, first)
    assert 198**2*more*(more/A+Q(".16")/first) < 1
    assert 202**2*(Q(1, A)-Q(".16")/first) > 1
    assert Q("30.8") < 198
    assert 3162**2 < 10**7
    eta = Q("19.1")/(3162*10**7)
    assert Q(".12")+eta < Q(".121")
    assert T+Q(".02")+eta+PI*R*202/(3162*(1-Q(1, 4*K)))+Q(2, K) < bound
    assert PI*R/(1+Q(".05")/10**7)-Q("38.2")/(198*10**7) > Q("7.85")
    assert Q("38.2")*(1+Q(".05")/10**7)/(Q("7.85")*198) < Q(".025")
    assert Q(".075")*A/first == Q(".005")
    assert more+Q(".235")*A/first < Q("1.016")
    assert 2*Q(".52") > Q("1.016")+Q(".005")
    assert Q(".16")-2*Q("1.016")/A > Q(".15")


def perturb(i, u):
    if i == 0:
        return Q(0)
    if i in (1, 2):
        return Q((-1)**i, 40)*series(2*u/R, "sin")
    return Q((-1)**(i-3), 5)*series(u/R, "cos")


@lru_cache(maxsize=128)
def peak(n, j, case):
    k = n/R
    target = PI*(j-Q(n, 2))
    u = target/k
    y = (target-perturb(case, u))/k
    left, right = y-1/k**2, y+1/k**2
    assert safe(target-k*left-perturb(case, left))
    assert safe(k*right+perturb(case, right)-target)
    assert safe(Q("4.5")-T-right-2/k)
    # Enclose the actual center, then apply the extension through 4.5.
    low = F*series(-right/2, "exp")*(1+Q(".4")/k**2)
    high = F*series(-left/2, "exp")*(1+2/k**2)
    return F*series(-y/2, "exp"), low, high


def feasible(peak_data, report, error):
    _, low, high = peak_data
    assert safe(error-max(abs(report-low), abs(report-high)))


def budget(n):
    return Q(G, n*isqrt(n*G*G))


def wait(j):
    return floor(60000*Q(9, 8)**j)+1500


def pilot(b, near):
    value = PI/(2*log(b/near))
    j = 0
    while safe(value-K*Q(81, 64)**(j+1)):
        j += 1
    return j


def decode(n, i, b, far, bit, exact_p=None):
    x = -2*log(b/F)
    gap = -2*log(far/F)-x
    assert safe(x+Q(".12")) and safe(Q(".02")-x) and safe(gap)
    ids = []
    j = bit
    while True:
        u = 2000*Q(9, 8)**j
        mark = PI*wait(j)
        if safe(gap-mark/(u-2)**2):
            break
        if safe(gap-mark/(9*u/8+2)**2):
            ids.append(j)
        j += 2
    assert len(ids) == 1
    idx = ids[0]
    s = PI*wait(idx)/gap
    if exact_p is not None:
        assert abs(x) < TOL and abs(gap-PI*R/exact_p) < TOL
        assert exact_p*wait(idx) == n
        s = Q(n)/R
        trials = [n]
    else:
        trials = range(max(10**7, -cut(1-R*s)), cut(R*s+1)+1)
    valid = []
    for N in trials:
        phase = s*x+N*PI/2
        dist = abs(phase-PI*cut(phase/PI+Q(1, 2)))
        if safe(PI/4+Q(".236")-dist-Q("1.18")*abs(s-N/R)):
            valid.append(N)
    assert valid == [n]
    rank = cut(Q(valid[0], 2)+valid[0]*x/(R*PI)+Q(1, 2))
    assert rank == i
    return idx, valid[0], rank


def show(*heights):
    return tuple(cut(b*10**30) for b in heights)


def threshold(q):
    # Minimum candidate N for this wait, before rounding up to an integer.
    j = q % A
    return Q(q*(25*(q-j)+13*j+4*A*(1+2*j//A)), 25*A)


def camera(n):
    lo = max(1, isqrt(A*n)-A)
    hi = lo+2*A
    while hi > lo+1:
        mid = (hi+lo)//2
        if n < threshold(mid):
            hi = mid
        else:
            lo = mid
    assert threshold(lo) <= n < threshold(hi)
    return lo


def endpoints(b0, b):
    x = -2*log(b0/F)
    gap = -2*log(b/F)-x
    X = PI*R/gap
    lo, hi = floor(X*A)-A, floor(X*A)+A
    while hi-lo > 1:
        mid = (lo+hi)//2
        if safe(threshold(mid)-mid*X):
            hi = mid
        else:
            lo = mid
    matches = []
    for q in range(hi-3, hi+2):
        N = cut(q*X+Q(".075"))
        if N >= 10**7 and threshold(q) <= N < threshold(q+1):
            if safe(N+Q(".075")-q*X):
                i = cut(Q(N+1, 2)+N*x/(PI*R))
                matches.append((q, N, i))
    assert len(matches) == 1
    return matches[0]


def tests():
    for n in (10000000, 10000001, 10342399, 10342400, 10942799, 10942800, 102334155):
        noise = budget(n)
        for case in range(5):
            for a in (-119, 0, 19):
                i = n//2 if a == 0 else cut(Q(n+1, 2)+n*Q(a, 1000)/(R*PI))
                for sign in (-1, 1):
                    bias = sign*9*noise/10
                    b0 = peak(n, i, case)[0]+bias
                    b1 = peak(n, i+1, case)[0]-bias
                    j = pilot(b0, b1)
                    m = wait(j)
                    temp = peak(n, i+m, case)[0]-bias
                    idx, known, _ = decode(n, i, b0, temp, j % 2)
                    assert idx == j
                    q = camera(known)
                    assert q > m and 198**2*n < q*q < 202**2*n
                    b = peak(n, i+q, case)[0]-bias
                    for offset, h in ((0, b0), (1, b1), (m, temp), (q, b)):
                        feasible(peak(n, i+offset, case), h, noise)
                    result = endpoints(b0, b)
                    assert result == (q, n, i)
                    yield (n, case, a, sign, i, m, known, q, *show(b0, b1, temp, b),
                           *result)


def controls():
    for p in (16, 18, 20, 32):
        b = F*series(-PI*R/(2*p), "exp")
        for q in (p*A-1, p*A):
            n = p*q
            i = n//2
            b1 = F*series(-PI*R/(2*n), "exp")
            j = pilot(F, b1)
            m = wait(j)
            temp = F*series(-PI*R*m/(2*n), "exp")
            idx, known, _ = decode(n, i, F, temp, j % 2, Q(n, m))
            assert idx == j and m < q
            assert q*q <= A*known < (q+1)**2
            for offset, h in ((0, F), (1, b1), (m, temp), (q, b)):
                feasible(peak(n, i+offset, 0), h, budget(n))
            yield (p, n, m, known, q, *show(F, b1, temp, b))


def verify(filename, columns, expected, count, verbose):
    with (ROOT/filename).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == columns.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == len(expected) == count
    for row, result in zip(rows, expected):
        assert row == result, (row, result)
        if verbose:
            print(filename, *row)
    print("534", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case a sign i m pilot q b0 b1 temp b wait count index",
           list(tests()), 210, args.details)
    verify("controls.csv", "p n m pilot q b0 b1 temp b",
           list(controls()), 8, args.details)
