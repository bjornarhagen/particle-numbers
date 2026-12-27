"""Compare three saved maxima, using a binary grid and bracketing the centers."""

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
COEFF = (1216551769, -277703047, 68527752, -3033167, -6830557, 2037167,
         316385, 135028, -56896, -266555, 37618, 84503)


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
    assert abs(z) < G//30
    val = term = z
    for j in range(1, 52):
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
    assert factorial(111) > 2**111*G
    assert 30**105 > G
    assert PI > Q("3.14159") and PI < Q("3.14160")
    v, a = Q(1, 2000), Q(1, 4*K)
    assert 1/series(Q(2), "exp") > Q(".135")
    assert Q("3.95")**2 < R**3
    noise = Q(".001")+1/(Q(".135")*Q("3.95"))
    assert 2*noise/(1-noise*v/K) < Q("3.78")
    width = Q("3.78")*v
    eta = width/K
    assert PI/(1+a)-2*width > Q("3.13")
    assert PI/(1-a)+2*width < Q("3.15")
    assert Q(".14")/Q("3.15")-1/Q(K) > Q(".044")
    assert Q("7.56")*(1+a)/Q("3.13")+v/4 < Q("2.42")
    assert 1-Q("2.42")*v > Q(".99")**2 and Q("2.42") < Q("1.5")*Q("1.99")
    assert Q("26.6")*Q(9, 8) < 30 and 1499 > 2*Q("26.6")
    assert Q(61500, 1998) < Q("30.8")
    span = PI*Q("30.8")*v/(1-a)
    assert T+Q(".02")+eta+span+2/K < 4
    assert PI/(1+a)-Q("7.56")/(Q("26.6")*K) > Q("3.14")
    far = Q(".12")+eta
    drift = (far+span/2)/4
    assert drift+Q("7.56")*(1+a)/(Q("26.6")*Q("3.14")) < Q(".127")
    assert (1+Q(".377")/K)*width+Q(".127")*far+far*far/8 < Q(".0191")
    assert Q(".0191")+Q("1.18")*Q(".127") < Q(".177")
    assert T/4+width < PI/2
    assert Q(".377")*v < Q(".001")

    r = Q(9, 8)
    A = r*r*(1499*r*r-1500-120-120*r)
    B = 120*(1-r*r)-4*1499*r*r-4*1500*r
    assert A > 179 and B > -14371 and 179*2000-14371 > 4
    assert 190*60000/(R*r*K) > 1 and 192*61500/(R*K) < r*r


def perturb(i, u):
    if i == 0:
        return Q(0)
    if i in (1, 2):
        return Q(13*(-1)**i, 50)*series(2*u/R, "sin")
    coeff = zip(range(1, 24, 2), COEFF)
    return sum(Q((-1)**(i-3+m//2)*c, 1600000000*m)*series(m*u/R, "cos")
               for m, c in coeff)


@lru_cache(maxsize=128)
def peak(n, j, case):
    k = n/R
    target = PI*(j-Q(n, 2))
    u = target/k
    y = (target-perturb(case, u))/k
    left, right = y-1/k**2, y+1/k**2
    assert safe(target-k*left-perturb(case, left))
    assert safe(k*right+perturb(case, right)-target)
    assert safe(4-T-right-2/k)
    # Enclose the actual center, then apply 510's peak estimate.
    low = F*series(-right/2, "exp")*(1+Q(".55")/k**2)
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


def tests():
    for n in (10**7, 10**7+1, 12656250, 102334155, 1134903170):
        noise = budget(n)
        for case in range(5):
            for a in (-119, -60, 0, 19):
                i = n//2 if a == 0 else cut(Q(n+1, 2)+n*Q(a, 1000)/(R*PI))
                for sign in (-1, 1):
                    bias = sign*9*noise/10
                    b = peak(n, i, case)[0]+bias
                    near = peak(n, i+1, case)[0]-bias
                    j = pilot(b, near)
                    if n == 12656250:
                        assert j == int(sign < 0)
                    m = wait(j)
                    far = peak(n, i+m, case)[0]+bias
                    for order, h in ((0, b), (1, near), (m, far)):
                        feasible(peak(n, i+order, case), h, noise)
                    bit = j % 2
                    result = decode(n, i, b, far, bit)
                    assert result[0] == j
                    yield (n, case, a, sign, i, j, m, *show(b, near, far), bit, *result)


def controls():
    for pair in (0, 1, 2, 4, 6, 10, 20, 40):
        p = 2*floor(96*Q(9, 8)**pair)
        far = F*series(-PI*R/(2*p), "exp")
        for j in (pair, pair+1):
            m = wait(j)
            n = p*m
            near = F*series(-PI*R/(2*n), "exp")
            assert n >= 10**7 and pilot(F, near) == j
            for order, h in ((0, F), (1, near), (m, far)):
                feasible(peak(n, n//2+order, 0), h, budget(n))
            bit = j % 2
            result = decode(n, n//2, F, far, bit, exact_p=p)
            assert result[0] == j
            yield (pair, n, j, m, *show(F, near, far), bit, *result)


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
    print("531", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case a sign i j m b0 b1 b2 bit decoded_j count index",
           list(tests()), 200, args.details)
    verify("controls.csv", "pair n j m b0 b1 b2 bit decoded_j count index",
           list(controls()), 16, args.details)
