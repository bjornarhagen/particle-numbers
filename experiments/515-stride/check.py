"""Reconstruct reports on a binary grid. Check center brackets and the uniform bounds."""

import argparse
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
G = 1 << 390
TOL = Q(1, 10**53)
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
    assert abs(z) < G//50
    val = term = z
    for j in range(1, 40):
        term = term*z*z//G**2
        val += term//(2*j+1)
    return Q(2*val, G)


PI = Q(grid(4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                  for d in (2, 3) for j in range(200))), G)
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
    assert 50**81 > G
    assert PI > Q("3.14159") and PI < Q("3.14160")
    v, a = Q(1, 2000), Q(1, 4*K)
    assert 1/series(Q(2), "exp") > Q(".135")
    assert Q("3.95")**2 < R**3
    noise = Q(".001")+1/(Q(".135")*Q("3.95"))
    assert 2*noise/(1-noise*v/K) < Q("3.78")
    width = Q("3.78")*v
    lo, hi = PI/(1+a)-width, 2*PI/(1-a)+width
    assert lo > Q("3.139") and hi < Q("6.286")
    assert (lo-width)/2-(hi+width)**2/(8*K) > Q("1.568")
    assert (hi+width)/2 < Q("3.145")
    assert 20*PI/Q("3.145")-v > Q("19.8") and 20*PI/Q("1.568") < Q("40.5")
    span = PI*Q("40.5")*v/(1-a)
    assert T+hi/K+span+2/K < 4
    assert PI/(1+a)-2*width > Q("3.13")
    assert PI/(1+a)-Q("7.56")/(Q("19.8")*K) > Q("3.14")
    drift = (hi/K+span/2)/4
    assert drift+Q("7.56")*(1+a)/(Q("19.8")*Q("3.14")) < Q(".132")
    assert ((1+Q(".382")/K)*width+Q(".132")*hi/K+hi**2/(8*K*K)) < Q(".002")
    assert T/4-2*Q(".318")**2+Q(".002") < PI/4
    assert 2*R*Q(".382") < 2


def perturb(i, u):
    if i == 0:
        return Q(0)
    if i in (1, 2):
        return Q(13*(-1)**i, 50)*series(2*u/R, "sin")
    coeff = zip(range(1, 24, 2), COEFF)
    return sum(Q((-1)**(i-3+m//2)*c, 1600000000*m)*series(m*u/R, "cos")
               for m, c in coeff)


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


def initial(n, j, case):
    _, first, _ = peak(n, j-2, case)
    _, _, low = peak(n, j-1, case)
    assert safe(first-F) and safe(F-low)


def feasible(peak_data, report, error):
    _, low, high = peak_data
    assert safe(error-max(abs(report-low), abs(report-high)))
    assert safe(F-report)


def stride(b, g):
    raw = 40000**4*(PI/(K*(1-b/F)))**g
    value = isqrt(isqrt(floor(raw)))
    if g:
        assert safe(raw-value**4) and safe((value+1)**4-raw)
    return value


def noise(n, g):
    if g == 2:
        return Q(G, n*isqrt(n*G**2))
    q = Q(isqrt(10**7*G**2), G)
    return q/n**2 if g == 0 else 1/(n*q)


def read(n, b, c, m):
    x, y = -2*log(b/F), -2*log(c/F)
    assert safe(y-x-Q(1, 10**5))
    r = m*PI/(y-x)
    first = max(10**7, -cut(R*(Q(".382")-r)))
    last = cut(R*(r+Q(".382")))
    assert first <= n <= last and last-first <= 1
    hits, trials = [], []
    for N in range(first, last+1):
        phase = x*r+N*PI/2
        miss = abs(phase-PI*cut(phase/PI+Q(1, 2)))
        trials.append((miss, N))
        lower = max(Q(".25"), abs(r-N/R)+Q(".118"))
        if safe(T/4+Q(".002")-2*lower**2-miss):
            hits.append(N)
    if len(trials) == 2:
        assert abs(trials[0][0]-trials[1][0]) > TOL
    assert hits == [n]
    return first, last, hits[0], cut(R*r+Q(1, 2)), min(trials)[1], R*r*(m+1)/m


def tests():
    for n in (10000000, 10000001, 10000000000, 10000000001):
        for g in (0, 2, 4):
            eps = noise(n, g)
            for case in range(5):
                j = n//2+1+int(n % 2 == 1 or case != 4)
                initial(n, j, case)
                saved = peak(n, j, case)
                for sign in (-1, 1):
                    offset = sign*eps*9/10
                    b = saved[0]+offset
                    m = stride(b, g)
                    late = peak(n, j+m, case)
                    c = late[0]-offset
                    feasible(saved, b, eps)
                    feasible(late, c, eps)
                    row = read(n, b, c, m)
                    yield (n, g, case, sign, j, m, cut(b*10**30), cut(c*10**30), *row[:5])


def controls():
    for p in (1, 2, 10):
        n = 10**7*p**4
        j = n//2+2
        k = n/R
        initial(n, j, 0)
        saved = peak(n, j, 0)
        for g in (2, 3, 4):
            eps = noise(10**7, 0)/p**(8-g)
            for xi in (-1, 0, 1):
                b = F*(1-(PI-xi/k)/k)
                m = 40000*p**g-int(xi == -1)
                if xi:
                    assert m == stride(b, g)
                else:
                    assert 40000**4*(PI/(K*(1-b/F)))**g == m**4
                late = peak(n, j+m, 0)
                c = late[0]
                feasible(saved, b, eps)
                feasible(late, c, eps)
                row = read(n, b, c, m)
                gap = cut(abs(row[-1]-n))
                assert gap >= 1
                yield n, g, xi, m, cut(b*10**30), cut(c*10**30), row[2], gap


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
    print("515", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n g4 case sign j m b bprime first last answer rounded phase",
           list(tests()), 120, args.details)
    verify("controls.csv", "n g4 xi m b bprime answer wrong_gap",
           list(controls()), 27, args.details)
