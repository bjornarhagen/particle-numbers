"""Shifted quadrature, independent scalar calibration and checks of 467."""

import argparse
import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCALE = 2**164


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def minus(x):
    return -x[1], -x[0]


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def divide(x, y):
    assert y[0] > 0
    return times(x, (SCALE*SCALE//y[1], -(-SCALE*SCALE//y[0])))


def square(x):
    return times(x, x)


def radical(y):
    def bracket(x):
        lo, hi = 0, 8*SCALE
        target = x*SCALE
        assert 0 < target < hi**2
        while hi-lo > 1:
            u = (lo+hi)//2
            if u*u < target:
                lo = u
            else:
                hi = u
        return lo, hi

    return bracket(y[0])[0], bracket(y[1])[1]


def arc(q):
    y = frac(0)
    for j in range(110):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def attenuation(t):
    term = total = frac(1)
    assert 0 < t[0] <= t[1] < 3*SCALE
    for j in range(1, 76):
        term = times(term, t, frac(1, 2*j))
        total = plus(total, term)
    return divide(frac(1), (total[0], total[1]+term[1]))


def sincos(x):
    z = times(x, frac(1, 32))
    assert max(map(abs, z)) < SCALE//4
    v = minus(square(z))
    s = c = us = uc = frac(1)
    for j in range(1, 19):
        us = times(us, v, frac(1, 2*j*(2*j+1)))
        uc = times(uc, v, frac(1, 2*j*(2*j-1)))
        old_s, old_c = s, c
        s, c = plus(s, us), plus(c, uc)
    s = times(z, (old_s[0], s[1]))
    c = (old_c[0], c[1])
    for _ in range(5):
        s, c = times(frac(2), s, c), plus(square(c), minus(square(s)))
    return s, c


def scaled(x, places=8):
    a, b = (v*10**places//SCALE for v in x)
    assert a == b
    return a


def inside(x, lo, hi):
    return Q(lo)*SCALE < x[0] <= x[1] < Q(hi)*SCALE


def setup():
    pi = times(frac(4), plus(arc(2), arc(3)))
    rt = radical(frac(5))
    beta = times(frac(1, 2), plus(rt, frac(-1)))
    lam = times(frac(2), square(beta))
    gamma = times(pi, square(beta))
    assert sincos(gamma)[0][0]*10 > 9*SCALE
    A = attenuation(times(frac(5, 2), gamma))
    c = plus(frac(-7, 4), times(frac(85, 64), gamma), times(frac(3, 4), A))
    B = plus(frac(21, 16), times(frac(-5, 16), A))
    f = divide(times(frac(2, 5), pi), rt)
    H = plus(B, minus(times(B, square(lam))))
    assert inside(A, ".222", ".224") and inside(B, "1.242", "1.244")
    assert inside(c, 0, Q(1, 64)) and inside(f, ".56", ".566")
    assert inside(H, ".51", ".53")
    assert 273*pi[1] < 1000*SCALE and 5300+4*45**2 < 222**2
    # Verify strip and Fourier bounds independently.
    assert Q(100, 99) < Q(102, 100) and 1+Q(1, 198) < Q(101, 100)
    assert 5*101+45 == 550 and 5100-51**2 > 2400
    assert 5300+550**2 < 600**2 and (550*101)**2 < 13**2*2400*10000
    assert (26*10**18+1)*10**512 < 11**512
    assert 1+Q(1, 10)+Q(1, 200)*Q(30, 29) < Q(111, 100)
    assert 24*111*(100+Q(120*16*10**6, 625)) < 84*10**8
    assert 50 < 9*84000000
    h = Q(23, 1000)
    assert 4*h*(1+h*(7+h*(6+h))) < 1
    assert 5300+545**2 < 590**2 and 864+24+3 <= 1000
    # Midpoints over the upper semicircle. The other half is a reflection.
    angles = [times(pi, frac(2*r+1, 512)) for r in range(256)]
    return [sincos(x)[1] for x in angles], beta, lam, c, f, H


def moments(cosines, b, H, t, full):
    total = jac = variation = frac(0)
    for x in cosines:
        q = plus(b, times(t, x))
        height = radical(plus(H, square(q)))
        total = plus(total, height)
        if full:
            jac = plus(jac, divide(times(q, x), height))
            variation = plus(variation, divide(frac(1, 2), height))
    cost = frac(1, 10**18)[1]
    values = [total, jac, variation] if full else [total]
    return [plus(times(frac(1, 256), v), (-cost, cost)) for v in values]


def solve(cosines, b, H, target):
    # Start with an integer search interval wider than just the predicted root.
    lo, hi = 0, 5*SCALE
    for _ in range(44):
        u = (lo+hi)//2
        avg = moments(cosines, b, H, (u, u), False)[0]
        if avg[0] > target[1]:
            hi = u
        else:
            assert avg[1] < target[0]
            lo = u
    return lo, hi


def finite(j, beta, lam, c, f, misses):
    n, v = 0, 1
    w = frac(1)
    for _ in range(j-2):
        n, v = v, n+v
        w = times(w, beta)
    m, n = n+v, 2*n
    assert 10**6 < v < n < m
    sg = frac(1 if j % 2 == 0 else -1)
    # Cancel w^2 analytically before rounding the small detuning differences.
    z = square(square(beta))
    kw2 = times(frac(4*n*n, 25), square(w))
    ratio = divide(plus(frac(1), minus(z)), plus(frac(1), minus(times(sg, z, square(w)))))
    delta = minus(times(kw2, lam, sg, ratio))
    assert inside(delta, -1, 1)
    da = times(frac(-4), f, kw2)
    db = plus(minus(times(f, lam, kw2)), minus(times(c, delta)))
    assert inside(da, -1, 1) and inside(db, -1, 1)
    size = Q(210000000, n)
    gap = Q(125*(n*(81145*m**3+81001*n**3)+2500*m**3), 8*m*n**4)
    low, high = ("-.055", "-.053") if j % 2 == 0 else ("-.0565", "-.055")
    if not (inside(da, "-.29", "-.28") and inside(db, low, high)
            and 1000*size < 23 and 1000*gap < 1):
        misses.append(("bound", j))
    return (j, n, m, scaled(da, 12), scaled(db, 12),
            -((-size*10**12)//1), -((-gap*10**12)//1))


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "sign i t defect slope response", 12)
    controls = table("controls.csv", "j n m da db size gap", 8)
    cosines, beta, lam, c, f, H = setup()
    roots, misses = [], []
    for sign in (-1, 1):
        target = plus(times(frac(4), f), times(frac(-sign), c))
        b = times(lam, plus(times(frac(sign), f), minus(c)))
        assert inside(target, "2.22", "2.28") and inside(times(frac(sign), b), ".4", ".45")
        root = solve(cosines, b, H, target)
        roots.append(root)
        for i in range(1, 7):
            t = frac(i) if i < 6 else root
            mass, slope, sensitivity = moments(cosines, b, H, t, True)
            response = minus(divide(sensitivity, slope))
            diff = plus(mass, minus(target))
            if i < 6:
                assert diff[0] > 0 or diff[1] < 0
                if (diff[0] > 0) != (i > 3):
                    misses.append(("mass", sign, i))
            else:
                assert diff[0] <= 0 <= diff[1]
                diff = frac(0)
                if not (inside(t, 3, "3.6") and inside(slope, ".5", ".64")
                        and inside(response, -1, "-.2")):
                    misses.append(("calibration", sign))
            row = (sign, i, scaled(t), scaled(diff), scaled(slope), scaled(response))
            assert next(tests) == row
            if details:
                print("467 calibration", *row)
    if not inside(plus(roots[0], minus(roots[1])), ".02", ".05"):
        misses.append("separation")
    for j in range(50, 58):
        row = finite(j, beta, lam, c, f, misses)
        assert next(controls) == row
        if details:
            print("467 leading profiles", *row)
    print("467 verified scalar guards, 12 calibration rows and 8 finite bounds.")
    print("467 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
