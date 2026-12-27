"""Compare three saved maxima, using a binary grid and bracketing the centers."""

import argparse
import csv
from functools import lru_cache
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
    assert Q("19.8")-v > Q("19.79") and Q("40.5")+v < Q("40.51")
    span = PI*Q("40.51")*v/(1-a)
    assert T+hi/K+span+2/K < 4
    assert PI/(1+a)-2*width > Q("3.13")
    assert PI/(1+a)-Q("7.56")/(Q("19.79")*K) > Q("3.14")
    drift = (hi/K+span/2)/4
    assert drift+Q("7.56")*(1+a)/(Q("19.79")*Q("3.14")) < Q(".132")
    assert ((1+Q(".382")/K)*width+Q(".132")*hi/K+hi**2/(8*K*K)) < Q(".002")
    assert T/4-2*Q(".318")**2+Q(".002") < PI/4
    assert 2*R*Q(".382") < 2
    m = 39600
    linear = (1+Q(1, m-1))*(2*width+span**2/(32*(1-a)))/Q("3.14")
    assert linear < Q(".001245")
    assert linear+Q(2, m-1) < Q(".0013")
    assert R*2000/Q("40.51")-R*Q(".382") > 122
    f0, f1 = 0, 1
    for i in range(1, 46):
        f0, f1 = f1, f0+f1
        if i in (40, 45):
            assert f0 == {40: 102334155, 45: 1134903170}[i]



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


def initial(n, j, case):
    _, first, _ = peak(n, j-2, case)
    _, _, low = peak(n, j-1, case)
    assert safe(first-F) and safe(F-low)


def feasible(peak_data, report, error):
    _, low, high = peak_data
    assert safe(error-max(abs(report-low), abs(report-high)))
    assert safe(F-report)



def budget(n):
    return Q(G, n*isqrt(n*G*G))


def verify_count(n, w, x, z):
    assert z-x > Q(1, 10**4)
    r = PI*w/(z-x)
    first = max(10**7, -cut(R*(Q(".382")-r)))
    last = cut(R*(r+Q(".382")))
    answers = []
    for N in range(first, last+1):
        a = N*PI/2+r*x
        dist = abs(a-PI*cut(a/PI+Q(1, 2)))
        b = max(Q(".25"), abs(r-N/R)+Q(".118"))
        if safe(T/4-2*b*b+Q(".002")-dist):
            answers.append(N)
    assert answers == [n]
    return answers[0], R*r


def show(heights):
    return tuple(cut(b*10**30) for b in heights)


def tests():
    for n in (10**7, 10**7+1, 102334155, 1134903170):
        err = budget(n)
        for case in range(5):
            j = n//2+1+int(n % 2 == 1 or case != 4)
            initial(n, j, case)
            for i, z in ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)):
                for pattern in range(4):
                    s = 1 if pattern % 2 else -1
                    offset = 9*err*s/10
                    b = peak(n, j, case)[0]+offset
                    value = 400*PI/(1-b/F)
                    m = isqrt(floor(value))
                    assert safe(value-m*m) and safe((m+1)**2-value)
                    q = m//3
                    results = [peak(n, idx, case) for idx in (j, j+q+i, j+m+i+z)]
                    triple = (b, results[1][0]-offset,
                              results[2][0]+offset*(1-2*(pattern//2)))
                    for r, y in zip(results, triple):
                        feasible(r, y, err)
                    x, y, t = [-2*log(h/F) for h in triple]
                    L = (m*(y-x)-q*(t-x))/(t-x)
                    code = cut(3*L+Q(1, 2))
                    assert safe(Q(".0013")-abs(L-Q(2*i-z, 3)))
                    assert code == 2*i-z
                    ans, estimate = verify_count(n, m+i+z, x, t)
                    raw = cut(abs(estimate*m/(m+i+z)-n))
                    assert raw >= 122 if code else raw == 0
                    yield (n, case, i, z, pattern, j, m, *show(triple),
                           cut(10**9*L), code, ans, raw)


def controls():
    for p in (1, 2, 3, 10):
        n, m = 10**7*p**4, 40000*p*p
        k = n/R
        j = n//2+2
        initial(n, j, 0)
        first = F*(1-PI/k)
        assert 400*PI/(1-first/F) == m*m
        for sig in (-1, 1):
            for i, z in ((sig, 0), (0, -sig)):
                w = m+i+z
                x = -2*log(first/F)
                y = PI*(w+2)/k
                exponent = ((m-sig)*x+(m+sig)*y)/(4*m)
                hs = (first, F*series(-exponent, "exp"), F*series(-y/2, "exp"))
                costs = []
                eps = budget(n)
                for h, l in zip(hs, (0, m//2+i, w)):
                    record = peak(n, j+l, 0)
                    feasible(record, h, eps)
                    costs.append((abs(record[0]-h)+2*record[0]/k**2)/eps)
                assert safe(Q(".025")-max(costs))
                x, y, t = [-2*log(h/F) for h in hs]
                twice = 2*m*(y-x)/(t-x)-m
                assert abs(twice-sig) < TOL
                direction = i+z
                inferred = (direction, 0) if sig == direction else (0, direction)
                assert inferred == (i, z)
                answer, _ = verify_count(n, m+direction, x, t)
                yield n, i, z, m, *show(hs), sig, -cut(-max(costs)*10**9), answer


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
    print("519", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case e1 e2 pattern j m b0 b1 b2 L code answer uncorrected",
           list(tests()), 400, args.details)
    verify("controls.csv", "n e1 e2 m b0 b1 b2 twiceL cost answer",
           list(controls()), 16, args.details)
