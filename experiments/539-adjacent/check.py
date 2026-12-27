"""Replay 539 with exact rational comparisons on a 470-bit grid."""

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
    assert abs(x) <= (2 if kind == "exp" else Q("5.1"))
    if kind == "exp":
        term = value = G
        for j in range(1, 111):
            term = term*a//(G*j)
            value += term
    else:
        sine = int(kind == "sin")
        term = value = a if sine else G
        for j in range(2+sine, 178, 2):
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


LAMBDA = Q("1.2772585")


def margins():
    assert factorial(111) > 2**111*G
    assert factorial(177) > Q("5.1")**177*G and 6**201 > G
    assert Q("3.14159") < PI < Q("3.14160")
    a = Q(1, 4*K)
    assert Q(".019998")+Q("3.15")/K < Q(".02")
    assert Q(".139998")/Q("3.15")-Q(1, K) > Q(".044")
    assert 330*Q(2010, 2000) < 332
    assert Q("19.1")**2 < Q("4.84")**2*R**3
    long = Q(".523")
    short = Q(".175")
    tol = Q("4.84")/(K*2000)
    assert PI*332/(2000*(1-a)) < long
    assert T+Q(".02")+tol+long+Q(2, K) < Q("4.5")
    assert PI*330*6030/6018**2+2*tol < short
    assert T+Q(".02")+tol+short+Q(2, K) < Q("4.122")
    assert series(Q("4.122")/4, "exp")**-2 > Q(".127")
    assert Q("3.95")**2 < R**3
    noise = Q(".001")+1/(Q(".127")*Q("3.95"))
    assert 2*noise/(1-noise/(K*2000)) < 4
    assert PI/(1+a)-Q("9.68")/(110*K) > Q("3.14")
    joint = (T-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
    for span, factor, root, err, phase, cap in (
            (long, Q("4.84"), 2000, Q(".1"), Q(".017"), Q(".99")),
            (short, 4, 6000, Q(".054"), Q(".0091"), Q(".92"))):
        drift = (tol+max(Q(".12"), Q(".02")+span/2))/4
        diff = 2*factor*(1+a)/(110*Q("3.14"))
        assert diff+drift < err
        far = Q(".12")+tol
        assert factor*(1+Q(".35")/K)/root+err*far+far**2/8 < phase
        assert joint+LAMBDA*err+phase < cap < PI/4+LAMBDA/5
    assert diff < Q(".0233")
    assert Q(".35")/2000 < Q(".0002")
    assert Q(".7")/2000 < Q(".001")
    assert 6*Q(".0233")+3*PI/(4*K-1) < Q(".14")
    assert (Q(".14")*Q(".12")+3*Q(".6")*PI/(K-Q(".25"))
            +3*8*(1+Q(".35")/K)/2000 < Q(".029"))
    assert Q(".14")+2*Q(".31") < Q(".8")
    assert PI/2-Q(".029")+LAMBDA*Q(".26") > 2*Q(".92")
    assert PI > 2*Q(".92")+Q(".029")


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
    assert safe(Q("4.5")-T-right-2/k)
    # Enclose the actual center, then apply the 534 estimate.
    low = F*series(-right/2, "exp")*(1+Q(".4")/k**2)
    high = F*series(-left/2, "exp")*(1+2/k**2)
    return F*series(-y/2, "exp"), low, high


def feasible(peak_data, report, error):
    _, low, high = peak_data
    assert safe(error-max(abs(report-low), abs(report-high)))


def budget(n):
    return Q(G, n*isqrt(n*G*G))


def wait(h):
    return 663300*3**h


def pilot(x, near):
    h = 0
    while safe(PI-(6030*3**h-10)**2*(near-x)):
        h += 1
    return h


def reader(x, gap):
    assert safe(x+Q(".12")) and safe(Q(".02")-x)
    answers = []
    h, base = 0, 2010
    while safe(PI*330*base-(base-12)**2*gap):
        if safe((3*base-8)**2*gap-PI*330*base):
            s = PI*330*base/gap
            tol = Q(".31") if h else Q(".35")
            cap = Q(".92") if h else Q(".99")
            center = floor(R*s)
            for N in range(max(10**7, center-1), center+3):
                d = abs(N/R-s)
                if not safe(tol-d):
                    continue
                z = s*x+N*PI/2
                I = cut(z/PI+Q(1, 2))
                if safe(cap-LAMBDA*d-abs(z-I*PI)):
                    answers.append((h, N, I))
        h += 1
        base *= 3
    assert len(answers) in (1, 2)
    if len(answers) == 2:
        assert answers[1][0] == answers[0][0]+1
    return answers, answers[-1] if answers[-1][2] % 2 == 0 else answers[0]


def verify_decisions(n, H, j, values, exact=False):
    x = [-2*log(b/F) for b in values]
    assert safe(x[0]+Q(".12")) and safe(Q(".019998")-x[0])
    assert pilot(*x[:2]) == j
    if exact:
        expected = [PI*R*(Q(H+l)-Q(n, 2))/n
                    for l in (0, 1, wait(j), wait(j)+1)]
        assert all(abs(u-v) < TOL for u, v in zip(x, expected))
        x = expected
    survivors, calls = [], []
    for i in (0, 1):
        valid, chosen = reader(x[i], x[i+2]-x[i])
        assert (j, n, H+i) in valid
        survivors.append(valid)
        calls.append(chosen[0])
    labels = {row[0] for group in survivors for row in group}
    assert max(labels)-min(labels) <= 1
    i = int(calls[0] != j)
    assert calls[i] == j
    if all(len(group) == 2 for group in survivors) and j == min(labels):
        upper = [group[-1] for group in survivors]
        assert upper[0][1] == upper[1][1] and upper[1][2] == upper[0][2]+3
    _, result = reader(x[i], x[i+2]-x[i])
    assert result == (j, n, H+i)
    return (len(survivors[0]), len(survivors[1]), *calls, i,
            cut(values[i]*10**30), cut(values[i+2]*10**30), *result)


def tests():
    for n in (10000000, 10000001, 90601000, 817216000, 102334155):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = n//2 if not a else cut(Q(n+1, 2)+n*Q(a, 1000)/(R*PI))
                for sign in (-1, 1):
                    e = sign*9*budget(n)/10
                    b0, b1 = peak(n, H, case)[0]+e, peak(n, H+1, case)[0]-e
                    j = pilot(-2*log(b0/F), -2*log(b1/F))
                    if n in (90601000, 817216000):
                        assert j == int(n == 817216000)+int(sign < 0)
                    m = wait(j)
                    values = [b0, b1, peak(n, H+m, case)[0]-e, peak(n, H+m+1, case)[0]+e]
                    for l, h in zip((0, 1, m, m+1), values):
                        feasible(peak(n, H+l, case), h, budget(n))
                    yield (n, case, a, sign, H, j, m, *verify_decisions(n, H, j, values))


def controls():
    for g in (0, 1, 2, 5, 10):
        p = 50*3**g
        for a in (0, 1):
            for j in (g, g+1):
                m = wait(j)
                n = m*p
                H = n//2+a*3**(j-g)
                values = []
                for l in (0, 1, m, m+1):
                    h = F*series(-PI*R*(H-n//2+l)/(2*n), "exp")
                    feasible(peak(n, H+l, 0), h, budget(n))
                    values.append(h)
                assert (2010*3**j-10)**2 <= n/R < (6030*3**j-10)**2
                assert Q(H-n//2, n) == Q(a, p*wait(g)) and Q(m, n) == Q(1, p)
                result = verify_decisions(n, H, j, values, exact=True)
                assert result[:3] == (2, 2-int(j > g), g+1-a)
                yield (g, a, n, H, j, m, *result)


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
    print("539", filename, count, "rows and peak enclosures checked")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    fields = "H j m c0 c1 d0 d1 i b far decoded count index"
    verify("tests.csv", "n case a sign "+fields, list(tests()), 200, args.details)
    verify("controls.csv", "g a n "+fields, list(controls()), 20, args.details)
