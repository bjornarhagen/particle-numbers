"""543. Reconstruct the three-reading decision and challenge both possible futures."""

import argparse
import csv
import sys
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import floor
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load():
    source = HERE.parent/"539-adjacent"/"check.py"
    if not source.is_file():
        source = HERE/"replay539.py"
    spec = spec_from_file_location("check539", source)
    assert spec is not None and spec.loader is not None
    solver = module_from_spec(spec)
    old = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = old
    return solver


c = load()
R, PI, K, T = c.R, c.PI, c.K, c.T
safe, cut = c.safe, c.cut


def margins():
    c.margins()
    a = Q(1, 4*K)
    tol = Q("4.84")/(K*2000)
    assert Q("4101.5")*161 < 663300 < 332*2000
    assert Q("4098.5")*486 > 3*663300
    assert Q(".99")*161 > 159
    assert PI/(1+a)-Q("9.68")/(159*K) > Q("3.14")
    base = (T-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4+Q(".110005")
    assert base < Q(".84077")
    for root, C, span, rate, angular, cap, vmax in (
            (2000, Q("4.84"), Q(".523"), Q(".1"), Q(".017"), Q(".99"), 332),
            (Q("4098.5"), Q("4.42"), Q(".373"), Q(".058"), Q(".0099"),
             Q(".925"), 486)):
        assert PI*vmax < span*root*(1-a)
        assert T+Q(".02")+span+tol+Q(2, K) < (Q("4.5") if root == 2000 else Q("4.32"))
        for v in (159, vmax):
            upper = PI*v/(root*(1-a))
            drift = (tol+max(Q(".12"), Q(".02")+upper/2))/4
            assert (rate-drift)*Q("3.14")*v > 2*C*(1+a)
        x = Q(".12")+tol
        assert C*(1+Q(".35")/K)/root+rate*x+x*x/8 < angular
        assert base+rate*c.LAMBDA+angular < cap < PI/4+c.LAMBDA/5
    assert PI*198**2 < Q(".186")*663300*(1-a)
    assert T+Q(".02")+Q(".186")+tol+Q(2, K) < Q("4.135")
    for t, C in [(Q("4.135"), Q("4.05")), (Q("4.32"), Q("4.42"))]:
        exp_upper = c.series(t/4, "exp")**2+Q(1, 10**30)
        assert Q("3.95")**2 < R**3
        e = Q(".001")+exp_upper/Q("3.95")
        assert 2*e < C*(1-e/(K*2000))
    assert ((1+Q(".35")/K)/(1-a))**2 < Q("1.000001")
    for v, C, time in [(161, Q("4.05"), Q(".186")), (198, Q("4.84"), Q(".523"))]:
        for i in (0, 1):
            mean = (time/100+2*i*PI/(K-Q(".25")))/8
            noise = 2*C*(1+i)/(PI*v*Q(".99"))
            assert (mean+noise)*Q("1.000001") < Q(".0167")*(i+1)
    assert Q(".0334") < Q(".04")
    assert 3*(4100+2)**2+Q(".08") < Q((3*4100+18)**2, 3)
    delta = 3*Q(".0167")
    assert delta+Q(".31") < Q(".361")
    assert (Q(".12")+c.LAMBDA)*delta+Q(".925") < Q(".996")
    assert Q(".31")+Q(".361")+2*delta < Q(".8")
    motion = 3*Q(".6")*PI/(K-Q(".25"))+3*Q("7.56")*(1+Q(".35")/K)/2000
    assert motion+2*delta*Q(".12") < Q(".0235")
    assert PI/2-Q(".0235")+c.LAMBDA*(Q(".4")-2*delta) > Q("1.921")
    assert PI > Q("1.921")+Q(".0235")


def thresholds(h):
    low = 2000 if h == 0 else 1370*3**h-10
    return (low-2)**2, (4110*3**h-8)**2


def viable(x, r, width, bound):
    # Search the neighborhood explicitly. Compare every offset with the joint cut.
    middle = floor(R*r)
    for n in range(max(10**7, middle-1), middle+3):
        error = abs(r-n/R)
        if not safe(width-error):
            continue
        z = r*x+PI*n/2
        j = floor(z/PI)
        for index in (j, j+1):
            if safe(bound-abs(z-PI*index)-c.LAMBDA*error):
                yield n, index


def admit(h, x, r):
    low, high = thresholds(h)
    if safe(r-low) and safe(high-r):
        w, b = (Q(".31"), Q(".925")) if h else (Q(".35"), Q(".99"))
        for n, index in viable(x, r, w, b):
            yield h, n, index


def label(x, y):
    g = 0
    while safe(PI-(y-x)*(4110*3**g-10)**2):
        g += 1
    return g


def decide(j, x, q):
    if j and safe(3*thresholds(j-1)[1]+Q(".04")-q):
        (_, _, H), = admit(j, x, q)
        return 1, H & 1
    even = [h for _, h in viable(x, 3*q, Q(".361"), Q(".996")) if h % 2 == 0]
    return 2, int(bool(even))


def reader(x, gap):
    r = PI*663300/gap
    valid = []
    h = 0
    while safe(r-thresholds(h)[0]):
        valid.extend(admit(h, x, r))
        r *= 3
        h += 1
    assert 1 <= len(valid) <= 2
    if len(valid) == 2:
        assert valid[1][0] == valid[0][0]+1
    return valid, valid[-1] if valid[-1][2] % 2 == 0 else valid[0]


def reading(case, n, index, sign):
    peak = c.peak(n, index, case)
    b = peak[0]+Q(9*sign, 10)*c.budget(n)
    c.feasible(peak, b, c.budget(n))
    x = -2*c.log(b/c.F)
    if not sign:
        target = PI*R*(index-Q(n, 2))/n
        assert abs(x-target) < c.TOL
        x = target
    return b, x


def before(n, H, case, sign, pilot):
    first = [reading(case, n, H+l, sign*(-1)**l) for l in (0, 1)]
    x, y = (t[1] for t in first)
    assert safe(x+Q(".12")) and safe(Q(".019998")-x) and safe(Q(".02")-y)
    j = label(x, y)
    m = 663300*3**j
    L = m-m//100
    assert L < m and 100*L == 99*m
    _, u = reading(case, n, H+L, pilot)
    q = PI*L/(u-x)
    branch, i = decide(j, x, q)
    assert list(admit(j, x, q)) == [(j, n, H)]
    assert 159**2*n < L**2*R and 161**2*n < m**2*R < 486**2*n
    return (j, m, L, branch, i), first, q


def after(n, H, case, saved, end):
    data, first, q = saved
    j, m, _, branch, i = data
    replies = []
    for l, (b, x) in enumerate(first):
        far, y = reading(case, n, H+l+m, end)
        r = PI*m/(y-x)
        assert safe(Q(".0167")*(l+1)-abs(q-r))
        valid, reply = reader(x, y-x)
        assert (j, n, H+l) in valid
        if branch == 1:
            assert max(a[0] for a in valid) == j
        else:
            assert min(a[0] for a in valid) == j
        replies.append((cut(b*10**30), cut(far*10**30), len(valid), *reply))
    assert replies[i][-3:] == (j, n, H+i)
    return replies


def tests():
    for n in (10000000, 10000001, 42025000, 379456000, 102334155):
        for case in range(5):
            for a in (-119, -60, 0, 19):
                H = n//2 if a == 0 else cut(Q(n+1, 2)+Q(n*a, 2500)/PI)
                for sign in (-1, 1):
                    for pilot in (-1, 1):
                        saved = before(n, H, case, sign, pilot)
                        data = saved[0]
                        if n in (42025000, 379456000):
                            assert data[0] == int(n == 379456000)+int(sign < 0)
                        for end in (-1, 1):
                            replies = after(n, H, case, saved, end)
                            yield (n, case, a, sign, pilot, end, H, *data,
                                   *replies[data[-1]])


def controls():
    for g in (0, 1, 2, 5, 10):
        for a in (0, 1):
            prefix = []
            for higher in (0, 1):
                n = 33165000*3**(2*g+higher)
                H = n//2+(3 if higher else 1)*a
                saved = before(n, H, 0, 0, 0)
                data = saved[0]
                j, m, _, _, i = data
                assert j == g+higher and i == (a if higher else 1-a)
                replies = after(n, H, 0, saved, 0)
                assert replies[0][2:4] == (2, g+1-a)
                prefix.append((Q(H-n//2, n), Q(m, n), *replies[0]))
                yield (g, a, n, H, *data, *replies[i])
            assert prefix[0] == prefix[1]


def verify(name, header, expected, size, details):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == len(expected) == size
    for row, truth in zip(rows, expected):
        assert row == truth, (row, truth)
        if details:
            print(name, *row)
    print("543 verified", name, len(rows), "rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    tail = "H j m L branch i b far labels decoded count index"
    verify("tests.csv", "n case a sign pilot end "+tail, list(tests()), 800, args.details)
    verify("controls.csv", "g a n "+tail, list(controls()), 20, args.details)
