"""Analytic checks from inaccessible blocks, swap multiplicities and determinants."""

import argparse
import csv
from math import cos, hypot, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def tick(x):
    return round(x*10**10)


def copied(d, h, c):
    # In each copy sector i pair the path-0 basis |i,j> with
    # c|i,j> + i s|j,i> up to phases, including the hidden bit.
    # Distinct j give orthogonal blocks on B for both hypotheses.
    fidelity = score = 0.
    for i in range(d):
        for j in range(d):
            overlap = h if i == j else h*c
            fidelity += overlap
            score += sqrt(1-overlap**2)
    return fidelity/d**2, score/d**2


def expected(d, t, H):
    h = H/100
    c = cos(t*pi/12)
    s = sin(t*pi/12)
    unread = h*hypot(c, s/d)
    score = sqrt(1-h*h)
    local = h*(c+(1-c)/d)
    copy, altered = copied(d, h, c)
    assert abs(copy-local) < 1e-11
    assert abs(altered-(score+(d-1)*sqrt(1-h*h*c*c))/d) < 1e-11
    plus = d*(d+1)//2
    minus = d*d-plus
    signs = []
    for p in (0., .10, .25, .50):
        # Sum each reported class's in-phase and quadrature components.
        contrast = 0.
        for q in (p, 1-p):
            a, b = plus*(1-q), minus*q
            contrast += h*hypot((a+b)*c, (a-b)*s)/d**2
        if t == 6:
            assert abs(contrast-h*max(1/d, 1-2*p)) < 1e-11
        signs.append(contrast)
    assert abs(signs[0]-h) < 1e-11 and abs(signs[3]-unread) < 1e-11
    obs = unread, score, h, local, unread, *signs, copy, altered
    return d, t, H, *map(tick, obs)


def control(code, j):
    x = j/10
    if code == 0:
        D = x
        unread = F = 1-x
    else:
        w = 6+x*x
        unread = (9+x)/sqrt(15*w)
        # Reduced states on B have top-left entries 5/15 and 2/w,
        # and top-right entries (3-2i)/15 and (2-ix)/w.
        assert 3*x-4 != 0  # imaginary part of the off-diagonal product
        D = hypot(5/15-2/w, 3/15-2/w, 2/15-x/w)
        product = (62+4*x+10*x*x)/(15*w)
        det0, det1 = 37/225, (4+x*x)/(w*w)
        F = sqrt(product+2*sqrt(det0*det1))
        assert 1-D < F < sqrt(1-D*D)
    return code, j, *map(tick, (unread, D, F, 1-D, sqrt(1-D*D)))


def check(name, keys, columns, reference, details):
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == columns.split()
        actual = [tuple(map(int, row)) for row in rows]
    worst = 0
    for row, target in zip(actual, reference, strict=True):
        assert row[:keys] == target[:keys], (row, target)
        for x, y in zip(row[keys:], target[keys:], strict=True):
            worst = max(worst, abs(x-y))
            assert abs(x-y) <= 1, (row, target)
        if details:
            print(*target[:keys], *(x/1e10 for x in target[keys:]))
    print(name, len(actual), "max last-place difference", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    main = [expected(d, t, H) for d in range(2, 5) for t in range(7) for H in (0, 60, 100)]
    extra = [control(code, j) for code in (0, 1) for j in range(1, 10)]
    assert len(main) == 63 and len(extra) == 18
    check("tests.csv", 3, "d t H unread D best aligned fourier sign p10 p25 p50 copy Dcopy",
          main, details)
    check("controls.csv", 2, "code j unread D best lower upper", extra, details)
