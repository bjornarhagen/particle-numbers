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
    assert abs(z) < G//50
    val = term = z
    for j in range(1, 45):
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
    assert 50**91 > G
    assert PI > Q("3.14159") and PI < Q("3.14160")
    v, a = Q(1, 2000), Q(1, 4*K)
    assert 1/series(Q(2), "exp") > Q(".135")
    assert Q("3.95")**2 < R**3
    noise = Q(".001")+1/(Q(".135")*Q("3.95"))
    assert 2*noise/(1-noise*v/K) < Q("3.78")
    width = Q("3.78")*v
    lo, hi = PI/(1+a)-width, 4*PI/(1-a)+width
    assert lo > Q("3.139") and hi < Q("12.569")
    assert (lo-width)/2-(hi+width)**2/(8*K) > Q("1.568")
    assert (hi+width)/2 < Q("6.286")
    assert (Q("21.1")+v)**2 < 900*PI/Q("6.286")
    assert Q("42.5")**2 > 900*PI/Q("1.568")
    span = PI*Q("42.5")*v/(1-a)
    assert T+hi/K+span+2/K < 4
    assert PI/(1+a)-2*width > Q("3.13")
    assert PI/(1+a)-Q("7.56")/(Q("21.1")*K) > Q("3.14")
    drift = (hi/K+span/2)/4
    assert drift+Q("7.56")*(1+a)/(Q("21.1")*Q("3.14")) < Q(".132")
    assert ((1+Q(".382")/K)*width+Q(".132")*hi/K+hi**2/(8*K*K)) < Q(".002")
    assert T/4-2*Q(".318")**2+Q(".002") < PI/4
    assert 2*R*Q(".382") < 2
    # Whenever the peak is used to recover an index, the phase error is <.002.
    assert width+hi/(4*K) < Q(".002")
    assert T/4+Q(".002") < PI/2
    assert 2*PI-5*T/4-7*Q(".002") > 0
    # For the pure wave of 489, j>=2k gives peak upper <.10.
    assert (1+4/Q(K*K-2)) < Q(".10")*sum(PI**i/factorial(i) for i in range(5))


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
    return tuple(cut(b*10**55) for b in heights)


def wait(report):
    square = 900*PI*F/(F-report)
    m = isqrt(floor(square))
    assert safe(square-m*m) and safe((m+1)**2-square)
    return m


def decode(n, j, s, h, b, late):
    x, xend = -2*log(b/F), -2*log(late/F)
    num, _ = verify_count(n, wait(b), x, xend)
    phase = x*num/R+num*PI/2
    index = cut(phase/PI+Q(1, 2))
    Z = index*PI-phase
    assert index == j
    # Compare the two log distances by exponentiating the inequality.
    bit = int(safe((h/F)**6-b/F))
    J = num//2
    choices = [a for a in ((J+1,) if num % 2 else (J, J+1))
               if 1 <= index-a <= 3]
    assert choices
    options = list(choices)
    if len(choices) == 2:
        choices = [J+1-bit]
        if safe(abs(Z)-Q(".004")):
            options = [J+int(Z > 0)]
    plain = index-options[0]-2 if len(options) == 1 else 9
    decoded = index-choices[0]-2
    assert decoded == s and plain in (9, s)
    return bit, num, index, plain, decoded


def tests():
    for n in (10000000, 10000001, 102334155, 1134903170):
        err = budget(n)
        for case in range(5):
            first = n//2+int(n % 2 or case != 4)
            assert safe(peak(n, first-1, case)[1]-F)
            for s in (-1, 0, 1):
                j = first+2+s
                for sign in (-1, 1):
                    d = sign*9*err/10
                    h = peak(n, first, case)[0]+d
                    b = peak(n, j, case)[0]-d
                    m = wait(b)
                    late = peak(n, j+m, case)[0]+d
                    reports = h, b, late
                    for idx, val in zip((first, j, j+m), reports):
                        feasible(peak(n, idx, case), val, err)
                    yield (n, case, s, sign, first, j, m, *show(reports),
                           *decode(n, j, s, *reports))


def controls():
    for p in (1, 2, 10, 100):
        n = 10**7*p*p
        k = n/R
        J = n//2
        for j in (J+2, J+3):
            b = peak(n, j, 0)[0]
            m = wait(b)
            late = peak(n, j+m, 0)[0]
            labels = []
            for first in (J, J+1):
                assert safe(peak(n, first-1, 0)[1]-F)
                s = j-first-2
                h = F*(1-PI/k**4) if first == J else peak(n, first, 0)[0]
                if first == J:
                    assert 400*PI*F/(F-h) == (20*k*k)**2 and 20*k*k > 2*k
                for idx, value in ((first, h), (j, b), (j+m, late)):
                    feasible(peak(n, idx, 0), value, budget(n))
                result = decode(n, j, s, h, b, late)
                assert result[-2] == 9
                labels.append(result[0])
                yield (n, j, first, s, *show((h, b, late)), m, *result)
            assert labels == [1, 0]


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
    print("527", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case s sign first j m h b later bit count index plain decoded",
           list(tests()), 120, args.details)
    verify("controls.csv", "n j first s h b later m bit count index plain decoded",
           list(controls()), 16, args.details)
