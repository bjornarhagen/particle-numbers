"""Independent feasible-polytope and observed-index alignment checks."""

import argparse
import csv
from collections import Counter
from itertools import combinations, product
from math import lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**7
TICK = 10**24


def load(file, fields):
    with (HERE/file).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == fields.split()
        return [tuple(map(int, row)) for row in table]


def gaps():
    low, high = TICK, 2*TICK
    while high > low+1:
        trial = (low+high)//2
        if 2*trial**2 < 5*TICK**2:
            low = trial
        else:
            high = trial
    out = [0]
    for d in range(1, 512):
        k = (low*d+TICK//2)//TICK
        a, b = d*low-k*TICK, d*high-k*TICK
        assert a*b > 0 and 2*max(abs(a), abs(b)) < TICK
        out.append(min(abs(a), abs(b)))
    return out


def det(u, v, w):
    return (u[0]*(v[1]*w[2]-v[2]*w[1])
            + u[1]*(v[2]*w[0]-v[0]*w[2])
            + u[2]*(v[0]*w[1]-v[1]*w[0]))


def vertices(known, indices, delta, eps):
    # Variables in 10⁻⁷ turns. Each inequality is a row (a,b,c,rhs).
    planes = [(1, 0, 0, delta), (0, 1, 0, delta),
              (indices[0], -indices[0], 1, 2*eps),
              (indices[-1], -indices[-1], 1, 2*eps)]
    if known:
        planes.append((0, 0, 1, 0))
    planes += [(-x, -y, -z, h) for x, y, z, h in planes]
    points = []
    for rows in combinations(planes, 3):
        x, y, z, h = zip(*rows)
        den = det(x, y, z)
        if den:
            u, v, r = det(h, y, z), det(x, h, z), det(x, y, h)
            if den < 0:
                u, v, r, den = -u, -v, -r, -den
            if all(a*u+b*v+c*r <= d*den for a, b, c, d in planes):
                assert all(abs(i*(u-v)+r) <= 2*eps*den for i in indices)
                points.append((u, v, r, den))
    assert points
    scale = lcm(*(p[-1] for p in points))
    corners = {(u*scale//d, v*scale//d, r*scale//d) for u, v, r, d in points}
    return corners, scale


def check_row(row, lower):
    known, last, loss, delta, eps5, lag, display, first = row
    eps = eps5*100
    indices = list(range(last+1))
    if loss:
        indices.pop(0 if loss == 1 else -1)
    assert 2*last*delta+4*eps < UNIT
    corners, scale = vertices(known, indices, delta, eps)

    def slack(d, m):
        maximum = max((d+m)*u-m*v+r for u, v, r in corners)
        return lower[d]*scale-(TICK//UNIT)*(maximum+2*eps*scale)

    margins = []
    ambiguity = 512
    for d in range(1, 511-last):
        # Convex support as function of m has maximum at an endpoint.
        margin = min(slack(d, last+1), slack(d, 511-d))
        margins.append((margin, d))
        if margin < 0:
            for m in range(last+1, 512-d):
                current = slack(d, m)
                if current < 0:
                    assert current+d*scale <= 0
                    ambiguity = min(ambiguity, d+m)
                    break
    (low, critical), (next_low, _) = sorted(margins)[:2]
    assert critical == lag and ambiguity == first
    high = low+scale*critical
    tick = scale*(TICK//10**15)
    assert low >= display*tick and high <= (display+1)*tick
    assert high <= next_low


def controls(lower):
    # Compare the nominal phase differences on every common observation.
    # Distinct shifts are separated far beyond the allowed correction.
    for known in (0, 1):
        for last in (4, 8, 16, 32):
            schedules = [tuple(j for j in range(last+1) if j != skip)
                         for skip in range(last+1)]
            for actual, left in enumerate(schedules):
                mask = 0
                for other, right in enumerate(schedules):
                    anchor = 0 if known else left[0]-right[0]
                    for i, j in zip(left, right, strict=True):
                        diff = abs((i-j)-anchor)
                        if diff:
                            # Also bounds the effect of subtracting the first
                            # observation when the absolute origin is free.
                            error = 4*1600+4*last*40
                            assert lower[diff]*UNIT > TICK*error
                            break
                    else:
                        # Shift the origin, taking both slopes nominal.
                        mask |= 1 << other
                yield known, last, actual, mask


def verify(details):
    lower = gaps()
    trials = load("tests.csv", "known L loss delta7 eps5 lag margin15 first")
    keys = product((0, 1), (8, 16, 32, 54, 55, 64, 128, 256), range(3),
                   (0, 1, 4, 15, 20, 40), (0, 1, 16))
    for row, key in zip(trials, keys, strict=True):
        assert row[:5] == key
        check_row(row, lower)
    extra = load("controls.csv", "known L missed possible")
    assert extra == list(controls(lower))
    if details:
        print("critical lags", Counter(r[5] for r in trials))
        print("ambiguous", Counter(r[0] for r in trials if r[-1] < 512))
        print("L=16", [r for r in trials if r[1] == 16 and r[3:5] == (1, 16)])
        print("multiple alignments", sum(m.bit_count() > 1 for *_, m in extra))
    print("627 verified", len(trials), len(extra))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
