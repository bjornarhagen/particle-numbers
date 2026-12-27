"""532. Replay the timer by case and independently certify an honest reader path."""
import argparse
import csv
import sys
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import isqrt, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load_529():
    source = HERE.parent/"529-false"/"check.py"
    if not source.is_file():
        source = HERE/"replay529.py"
    spec = spec_from_file_location("peak529", source)
    assert spec is not None and spec.loader is not None
    program = module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(program)
    finally:
        sys.dont_write_bytecode = previous
    return program


s = load_529()
R, PI, F, TOL, K = s.R, s.PI, s.F, s.TOL, s.K
cut, series = s.cut, s.series


def margins():
    s.margins()
    L, U, M = Q("19.98"), Q("28.32"), Q(6324)
    e, a = Q("3.78")/M, Q(1, 4*K)
    assert PI < (Q("3.144")-e)*(1-a)
    assert 8*PI > (Q("25.12")+2*e)*(1+a)
    assert 13*PI < (44-Q("3.144")-e)*(1-a)
    assert Q("25.12")/2-Q(44**2, 8*K) > Q("12.55")
    assert Q("12.55")*U**2 > 54**2*PI > 22*(L+1/M)**2
    assert (272-44/M)*(1-a) > Q("86.4")*PI
    C = 5832*PI
    assert 2*C+C**2*100000/(2*100000**2-C) < 40000
    assert 40000+26*U**3 < 700000
    for i, j in combinations((1, 2, 3), 2):
        d = (i+j-1)*1500
        assert 1200*i*j*1500 > (3000000+2*C)*(1+Q(d, 100000))**2
    short = U+3000/M
    long = U+6000/M
    assert (3000*PI-4*e-9400)*4*M*(1-a) > PI*(short+long)
    assert (500-Q("7.56")*(short+long))*4*(1-a)**2 > short*long*PI*Q(".044")
    assert Q(500, 9400) < Q(".1")


def certify(n, m, b, p, fault):
    x = [-2*s.log(y/F) for y in b]
    late = fault in (6, 7, 10, 11)
    trusted = set(range(4))
    if late:
        trusted.remove(0)
    elif fault >= 12:
        trusted.remove(fault-11)
    if 0 in trusted:
        assert m*m+TOL < 54**2*PI/(1-b[0]/F) < (m+1)**2-TOL
    if trusted >= {1, 2, 3}:
        A = x[2]-x[1]
        B = x[3]-x[2]
        assert A > TOL and (B-A)*n/R > 9400+TOL
        assert abs(A*(m+6000)-B*(m+3000))*n/R < 500-TOL
    for i, j in combinations(sorted(trusted), 2):
        dx = x[j]-x[i]
        w = p[j]-p[i]
        assert dx > Q(1, 100000)
        if i:
            err = abs((p[j]*x[i]-p[i]*x[j])/w-5832*PI/m**2)
            if fault in (6, 7) and i == 2:
                assert err*n/R > 3+TOL and err*m**3 > 700000+TOL
            if fault not in (6, 7, 10):
                assert 1200+TOL < m*dx/(j-i) < 2800-TOL
                assert err*m**3 < 700000-TOL
        r = w*PI/dx
        assert abs(r-n/R) < Q(".4")-TOL
        u = x[i]*r/PI+Q(n, 2)
        miss = abs(u-cut(u+Q(1, 2)))
        assert PI*miss+Q("1.18")*abs(r-n/R) < PI/4+Q(".236")-TOL


def trial(n, case, sign, fault):
    k = n/R
    j = n//2+1-int(case == 4 and n % 2 == 0)
    assert s.peak(n, j-1, case)[1] > F+TOL
    assert s.peak(n, j, case)[2] < F-TOL
    delay = {1: 0, 2: 2, 3: 3}.get(fault, 1)
    L = j+delay

    def report(index, i):
        y, lo, hi = s.peak(n, index, case)
        bias = Q(3*(-1)**i*sign)/(k*s.root(k))
        b = F/series((y+bias)/2, "exp")
        assert b < F-TOL
        assert max(abs(b-lo), abs(b-hi)) < 1/(n*s.root(n))-TOL
        return b

    a, b, c = [report(L+u, 0) for u in (8, 9, 10)]
    assert c+TOL < b < a-TOL
    assert c+TOL < s.root(b*c) < b-TOL and b+TOL < s.root(a*b) < a-TOL
    probe, anchor = {
        5: (10, c), 6: (8, s.root(b*c)), 7: (10, s.root(a*b)),
        8: (8, a), 9: (8, a), 10: (9, c),
    }.get(fault, (9, b))
    square = PI*2916*F/(F-anchor)
    m = isqrt(floor(square))
    assert m*m+TOL < square < (m+1)**2-TOL
    assert Q("19.98")*s.root(k)+TOL < m < Q("28.32")*s.root(k)-TOL
    p = [0, m, 2*m+3000, 3*m+9000]
    received = [anchor]+[report(L+probe+p[i], i) for i in range(1, 4)]
    if fault >= 11:
        received[fault-11] /= series(PI/(2*k), "exp")
    certify(n, m, received, p, fault)
    return n, case, sign, fault, delay, probe, m, *(cut(z*10**30) for z in received), m, n


def tests():
    for n in (10**8, 10**8+1, 10**10, 10**10+1):
        for case in (0, 1, 4):
            for sign in (-1, 1):
                for fault in range(15):
                    yield trial(n, case, sign, fault)


def controls():
    for n in (10**14, 10**16, 10**18, 10**20):
        costs = []
        anchor = F/series(11*PI*R/(2*n), "exp")
        for N in (n, n+2):
            k = N/R
            A = F/series(11*PI/(2*k), "exp")
            bound = s.root(N**3)*(abs(anchor-A)+2*A/k**2)
            assert bound < 1-TOL
            assert F/series(6*PI/k, "exp")*(1+2/k**2)+TOL < anchor
            assert anchor < F/series(5*PI/k, "exp")-TOL
            costs.append(-cut(10**9*(-bound)))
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
    print("532", name, count, "rows verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    args = cli.parse_args()
    margins()
    verify("tests.csv", "n case sign fault delay probe m b0 b1 b2 b3 wait answer",
           list(tests()), 360, args.details)
    verify("controls.csv", "n anchor cost0 cost1", list(controls()), 4, args.details)
