"""529. Independent binary-grid reconstruction and direct certificates for surviving pairs."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
G = 1 << 420
TOL = Q(1, 10**49)
R, K = Q(5, 2), 4*10**7


def grid(x):
    return floor(x*G)


def series(x, kind):
    # 515's fixed-point recurrences, with a finer grid.
    assert abs(x) <= 2
    a = grid(x)
    if kind == "exp":
        term = value = G
        for j in range(1, 125):
            term = term*a//(G*j)
            value += term
    else:
        sine = int(kind == "sin")
        term = value = a if sine else G
        for j in range(2+sine, 126, 2):
            term = -term*a*a//(G*G*j*(j-1))
            value += term
    return Q(value, G)


def log(z):
    a = grid((z-1)/(z+1))
    assert abs(a)*50 < G
    term = val = a
    for j in range(1, 50):
        term = term*a*a//G**2
        val += term//(2*j+1)
    return Q(2*val, G)


def root(z):
    return Q(isqrt(floor(z*G**2)), G)


PI = Q(grid(4*sum(Q((-1)**j, (2*j+1)*d**(2*j+1))
                  for d in (2, 3) for j in range(220))), G)
T = 5*PI/4
F = 1/series(T/2, "exp")


def cut(x):
    assert floor(x-TOL) == floor(x+TOL)
    return floor(x)


def margins():
    assert factorial(125) > G*2**125 and 50**101 > G
    assert Q("3.141592") < PI < Q("3.141593")
    assert Q(".14") < F < Q(".141")
    a = Q(1, 4*K)
    t = Q(".044")
    L, U = Q("19.98"), Q("28.32")
    M = Q(6324)
    assert M*M < K
    assert 400*PI > (L+1/M)**2*Q("3.145")
    assert 400*PI < U**2*Q("1.568")
    assert M*L > 100000
    pmax = 3*U+9000/M
    assert pmax < Q("86.4")
    span = Q("6.286")/M+PI*pmax/(1-a)
    assert span < 272 < M*t and T+t+Q(2, K) < 4
    assert Q("3.14")+Q("7.56")/(K*L) < PI/(1+a)
    assert PI/(1-a)+Q("7.56")/(K*L) < Q("3.144")
    assert 1200 < L**2*Q("3.14") and U*(U+6000/M)*Q("3.144") < 2800
    assert Q("22.68")+272**2/(4*(1-a)*M) < 26
    assert 320000*PI**2*100000/(100000**2-400*PI)+1600*PI < 6000
    assert 6000+26*U**3 < 700000
    for i, j in combinations((1, 2, 3), 2):
        d = (i+j-1)*1500
        assert i*j*1500*1200 > (3000000+1600*PI)*(1+Q(d, 100000))**2
    assert 3000000*100000**3 > 1400000*100001**3
    assert (Q(".14")-t/4)*Q("3.14")*L > Q("7.56")*(1+a)
    assert Q(".01")-Q(".14")*t-t*t/8 > Q("3.78")*(1+Q(2, 5*K))/M
    assert Q(".0586")+Q(".01")+Q("1.18")*Q(".14") < Q(".236")
    assert Q("1.18")/R == 2*Q(".236")
    # Counterexample cost ceiling, including the worst final height.
    assert Q(".141")*R**2*Q("1.001")*(PI/R*129002+2) < 10**7
    assert (1+Q(2, 10**14))**3 < Q("1.001")**2


def shift(case, z):
    if case == 0:
        return Q(0)
    if case <= 2:
        return Q(13*(-1)**case, 50)*series(2*z/R, "sin")
    return Q((-1)**(case-3), 5)*series(z/R, "cos")


def peak(n, L, case):
    k = n/R
    phase = PI*(L-Q(n, 2))
    u = (phase-shift(case, phase/k))/k
    left, right = u-1/k**2, u+1/k**2
    assert k*left+shift(case, left)+TOL < phase < k*right+shift(case, right)-TOL
    assert T+right+2/k < 4-TOL
    low = F*series(-right/2, "exp")*(1+Q(".55")/k**2)
    high = F*series(-left/2, "exp")*(1+2/k**2)
    return u, low, high


def timer(b):
    y = 400*PI/(1-b/F)
    m = isqrt(floor(y))
    assert m*m+TOL < y < (m+1)**2-TOL
    return m


def certify(n, m, reports, p):
    # For the honest six pairs, substitute the true wait directly.
    # Strict monotonic separation in margins() rules out every other wait.
    x = [-2*log(b/F) for b in reports]
    assert m >= 100000 and m == timer(reports[0])
    valid = {}
    for i, j in combinations(range(4), 2):
        dx, w = x[j]-x[i], p[j]-p[i]
        assert dx > Q(1, 100000)
        if i:
            assert 1200+TOL < m*dx/(j-i) < 2800-TOL
            predicted = x[i]-dx*p[i]/w
            assert abs(m**3*predicted-800*PI*m) < 700000-TOL
        r = w*PI/dx
        assert abs(r-n/R) < Q(".4")-TOL
        u = x[i]*r/PI+Q(n, 2)
        miss = abs(u-cut(u+Q(1, 2)))
        assert PI*miss+Q("1.18")*abs(r-n/R) < PI/4+Q(".236")-TOL
        valid[i, j] = (m, n)
    return valid


def tests():
    for n in (10**8, 10**8+1, 10**10, 10**10+1):
        k = n/R
        for case in range(5):
            L = n//2+2-int(case == 4 and n % 2 == 0)
            assert peak(n, L-2, case)[1] > F+TOL
            assert peak(n, L-1, case)[2] < F-TOL
            for sign in (-1, 1):
                m = 0
                p, good, bad = [0], [], []
                for i in range(4):
                    if i:
                        p.append(p[-1]+m+(i-1)*3000)
                    y, lo, hi = peak(n, L+p[i], case)
                    bias = Q(3*(-1)**i*sign)/(k*root(k))
                    b = F/series((y+bias)/2, "exp")
                    assert b < F-TOL
                    assert max(abs(b-lo), abs(b-hi)) < 1/(n*root(n))-TOL
                    good.append(b)
                    bad.append(b/series(PI/(2*k), "exp"))
                    if not i:
                        m = timer(b)
                pairs = certify(n, m, good, p)
                for fault in range(4):
                    received = good.copy()
                    received[fault] = bad[fault]
                    correct = set(range(4))-{fault}
                    # Each apparent consensus has a forced edge.
                    for omitted in range(4):
                        overlap = sorted(correct-{omitted})
                        assert pairs[tuple(overlap[:2])] == (m, n)
                    yield (n, case, sign, fault, m, *(cut(z*10**30) for z in received), m, n)


def controls():
    for n in (10**14, 10**16, 10**18, 10**20):
        costs = []
        for p in (0, 40000, 83000, 129000):
            heights = [F/series(PI*R*(2+p)/(2*N), "exp") for N in (n, n+2)]
            if p == 0:
                anchor = heights[0]
            bounds = []
            for N, a in zip((n, n+2), heights):
                upper = abs(a-heights[0])+2*a*(R/N)**2
                bounds.append(upper*root(N**3)*10**9)
            assert max(bounds) < 10**9-TOL
            costs.append(-cut(-max(bounds)))
        yield n, cut(anchor*10**30), *costs


def verify(name, fields, expected, count, details):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        actual = [tuple(map(int, row)) for row in reader]
    assert len(expected) == len(actual) == count
    for row, pred in zip(actual, expected):
        assert row == pred, (row, pred)
        if details:
            print(name, *row)
    print("529", name, count, "rows verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    margins()
    verify("tests.csv", "n case sign index m b0 b1 b2 b3 wait answer",
           list(tests()), 160, args.details)
    verify("controls.csv", "n anchor cost0 cost1 cost2 cost3", list(controls()), 4, args.details)
