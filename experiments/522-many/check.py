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
    c = Q(".362")
    assert (Q("19.98")+v)**2 < 400*PI/Q("3.145")
    assert Q("28.32")**2 > 400*PI/Q("1.568")
    assert Q("19.98")*2000 > 199**2 and 199*c > 72
    assert Q("19.98")*(1-2*c/199) > Q("19.90")
    assert Q("28.32")*(1+2*c/199) < Q("28.44")
    span = PI*Q("28.44")*v/(1-a)
    assert T+hi/K+span+2/K < 4
    assert PI/(1+a)-2*width > Q("3.13")
    assert PI/(1+a)-Q("7.56")/(Q("19.90")*K) > Q("3.14")
    drift = (hi/K+span/2)/4
    assert drift+Q("7.56")*(1+a)/(Q("19.90")*Q("3.14")) < Q(".132")
    assert ((1+Q(".382")/K)*width+Q(".132")*hi/K+hi**2/(8*K*K)) < Q(".002")
    assert T/4-2*Q(".318")**2+Q(".002") < PI/4
    assert 2*R*Q(".382") < 2
    # Multiply interpolation error by sqrt(k) to get a uniform constant.
    assert (Q("7.56")+span**2/(32*(1-a)*v))/Q("3.14") < Q("2.45")
    h = Q("2.45")*v
    first = (c*(1+c)+(1+c/199)*h)/(1-(1+c)/199-h/199**2)
    assert first < Q(".499")
    assert Q(".119")**2 > Q("28.32")*v
    second = (1+2*c/199)*Q("2.45")*Q(".119")/(1-c-(1+h)/199)
    assert second < Q(".47")
    # Uniform controls for t>=100.
    assert Q("1.732")**2 < 3 < Q("1.733")**2
    assert 640+400*PI/100 < 700
    assert 70000**2/400 >= 3500**2 and Q(370, 371) > Q(".9971")
    assert Q("1.003")*20*PI < 64
    assert Q(".9971")-Q(1, 4*3500**2) > Q(".997")
    c2 = 2/Q(".997")**2+PI*64**2/(2*371*R*R*Q(".997"))
    assert 4*c2/3500 < Q(".006")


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
    return tuple(cut(b*10**40) for b in heights)


def tests():
    for n in (10000000, 10000001, 102334155, 1134903170):
        err = budget(n)
        for case in range(5):
            j = n//2+1+int(n % 2 == 1 or case != 4)
            initial(n, j, case)
            for pattern in range(4):
                offset = 9*err*(2*(pattern % 2)-1)/10
                first = peak(n, j, case)
                b0 = first[0]+offset
                feasible(first, b0, err)
                value = 400*PI/(1-b0/F)
                m = isqrt(floor(value))
                assert safe(value-m*m) and safe((m+1)**2-value)
                q = isqrt(m)
                H = isqrt(floor(Q(".362")**2*m))
                assert H >= 72
                for sign1, sign2 in ((1, 1), (1, -1), (-1, 1), (-1, -1), (0, 0)):
                    i, z = sign1*H, sign2*H
                    mid = peak(n, j+q+i, case)
                    end = peak(n, j+m+i+z, case)
                    b1 = mid[0]-offset
                    b2 = end[0]+offset*(1-2*(pattern//2))
                    feasible(mid, b1, err)
                    feasible(end, b2, err)
                    heights = b0, b1, b2
                    x, y, t = [-2*log(h/F) for h in heights]
                    assert y-x > Q(1, 10**7)
                    u = (t-y)/(y-x)
                    f = (m-q)/u-q
                    d1 = cut(f+Q(1, 2))
                    g = (q+d1)*u-(m-q)
                    d2 = cut(g+Q(1, 2))
                    assert (d1, d2) == (i, z)
                    assert safe(Q(".499")-abs(f-i)) and safe(Q(".47")-abs(g-z))
                    answer, _ = verify_count(n, m+d1+d2, x, t)
                    yield (n, case, pattern, m, q, i, z, *show(heights), cut((f-i)*10**9),
                           cut((g-z)*10**9), d1, d2, answer)


def bracket(z, k, target, amp, radius, b, eps):
    left = z-radius
    right = z+radius

    def residual(y):
        return k*y+amp*series(y/R, "cos")-target

    assert safe(-residual(left)) and safe(residual(right))
    assert safe(4-T-right-2/k)
    lower = F*series(-right/2, "exp")
    upper = F*series(-left/2, "exp")*(1+2/k**2)
    assert safe(eps-max(abs(b-lower), abs(upper-b)))


def controls():
    for t in (74, 100, 1000, 10000, 100000):
        A = 2*t+(isqrt(12*t*t)-1)//2
        m = A*(2*t+1)+1
        q = isqrt(m)
        assert q+t == A+1 and m-q+t == 2*(A+1)*t
        assert m-q-t == 2*A*t
        # (1+sqrt(3))^2 t^2 < m, checked without roots.
        assert m > 4*t*t and (m-4*t*t)**2 > 12*t**4
        unit = 2*(A+1)
        N = unit*floor((m+Q(1, 2))**2/(160*unit)+Q(1, 2))
        n = N*A//(A+1)
        assert n >= 10**7 and n % 2 == N % 2 == 0
        k, K = n/R, N/R
        amp = 2*PI/(A+1)
        assert amp < Q(".023")
        eps = budget(N)
        heights = []
        for lower_leg, upper_leg in ((0, 0), (q+t-1, q+t), (m-1, m+2*t)):
            z = PI*(upper_leg+2)/K
            b = series(-(T+z)/2, "exp")
            beta = PI*(z/R)**2/((A+1)*(k-Q(".25")))
            bracket(z, k, PI*(lower_leg+2), amp, 2*beta, b, eps)
            bracket(z, K, PI*(upper_leg+2), Q(0), beta, b, eps)
            assert safe(F-b)
            heights.append(b)
        raw = 400*PI*F/(F-heights[0])
        selected = isqrt(floor(raw))
        assert safe(raw-selected**2) and safe((selected+1)**2-raw)
        ratio = Q(t*G, isqrt(m*G**2))
        cost = (2/k**2+beta/2)/eps
        assert safe(Q(".015")-cost)
        yield (t, n, N, m, q, selected, *show(heights), cut(ratio*10**9),
               -cut(-cost*10**9), int(m == selected))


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
    print("522", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    verify("tests.csv", "n case pattern m q e1 e2 b0 b1 b2 first second d1 d2 answer",
           list(tests()), 400, args.details)
    verify("controls.csv", "t n N m q actual b0 b1 b2 ratio cost shared", list(controls()),
           5, args.details)
