"""Independent exact integer reconstruction and repeated interval differences."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"limits585.csv"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"585-reversal"/"controls.csv"
UNIT = 10**12


def read(path, header, n):
    with path.open(newline="") as f:
        raw = csv.reader(f)
        assert next(raw) == header.split()
        rows = [tuple(map(int, row)) for row in raw]
    assert len(rows) == n and all(len(r) == len(header.split()) for r in rows)
    return rows


def contact(lo, hi):
    # Bracket sqrt(hi*UNIT) strictly above, even on exact squares.
    a, b = 0, UNIT
    assert 0 < lo <= hi < UNIT
    while b-a > 1:
        mid = (a+b)//2
        if mid**2 > hi*UNIT:
            b = mid
        else:
            a = mid
    n = 2**16
    p, q = 3*n+5, 5*n*n
    numerator = 8*b*p*q+4*UNIT*p*p+25*n*n*UNIT
    denom = 4*q*q
    add = (numerator+denom-1)//denom
    assert lo > add
    return lo-add, hi+add


def signed(a, b):
    if a[0] > b[1]:
        return a[0]-b[1]
    if a[1] < b[0]:
        return a[1]-b[0]
    return 0


def delta(seq, stride):
    return [(c-b, d-a, g-f, h-e) for (a, b, e, f), (c, d, g, h)
            in zip(seq, seq[stride:])]


def measures(seq):
    dec = [min(c, -b) for _, b, c, _ in seq]
    inc = [min(a, -d) for a, _, _, d in seq]
    count = sum(signed(v[:2], v[2:]) != 0 for v in seq)
    groups = [list(g) for good, g in groupby(enumerate(dec, 920),
                                           key=lambda t: t[1] > 0) if good]
    run = (0, 0, 0)
    if groups:
        top = max(groups, key=len)
        run = (top[0][0], top[-1][0], min(v for t, v in top))
    best, idx, direction = min((-value, i, orient) for orient, arr in ((-1, dec), (1, inc))
                               for i, value in enumerate(arr, 920))
    return (len(seq), sum(v > 0 for v in dec), sum(v > 0 for v in inc), count,
            *run, idx, direction, -best)


def repeated():
    h = Q(1, 65536)
    assert Q(232, 64)+h < 4 and h < Q(1, 64)
    tube = Q(1, 10000)
    assert Q(1, 5)-Q(1, 1000)+Q(54, 10**6)+tube < Q(1, 5)
    base = Q(5, 2)*Q(66, 1000)/(1-Q(9, 64))
    assert base < Q(193, 1000)
    assert 2*base < (Q(64, 100)-tube)**2
    assert Q(64, 100)*(1+16*Q(1, 5)**2) < Q(11, 10)
    assert base+Q(11, 10)*tube < Q(1, 5)
    mass = Q(9, 8)
    assert max(mass**2-1, 1+48*Q(1, 5)**2-mass**2)/(2*mass) < 1
    source = 2*Q(201, 100)*Q(7, 100)*Q(64, 100)
    assert source < Q(181, 1000)
    err = Q(181, 1000)*233*h**3*81
    assert err < Q(13, UNIT) < tube
    assert (4*Q(1, 5)**2*Q(64, 100)+2*(Q(3, 5)*h+h*h)*Q(2, 5))*err < Q(2, UNIT)


def verify(details):
    old = read(SOURCE, "tick plus_low plus_high minus_low minus_high Xgap Egap", 233)
    samples = read(ROOT/"tests.csv",
                   "tick plus_low plus_high minus_low minus_high dp_low dp_high dm_low dm_high margin", 233)
    controls = read(ROOT/"controls.csv",
                    "mode order stride eligible negpos posneg separated first last worst "
                    "best_tick best_sign best_margin", 384)
    repeated()
    series = []
    for i, row in enumerate(old, 920):
        assert row[0] == i and signed(row[1:3], row[3:5]) == row[5]
        pos, neg = contact(*row[1:3]), contact(*row[3:5])
        assert signed(pos, neg) == row[6]
        series.append((*pos, *neg))
    first = delta(series, 8)+[(0,)*4]*8
    for tick, (pair, changes, record) in enumerate(zip(series, first, samples, strict=True), 920):
        assert record == (tick, *pair, *changes, min(-changes[1], changes[2]))
    table = {}
    for mode in (0, 1):
        extra = mode*2
        for stride in range(1, 33):
            stage = [(a-extra, b+extra, c-extra, d+extra) for a, b, c, d in series]
            for degree in range(1, 7):
                stage = delta(stage, stride)
                table[mode, degree, stride] = measures(stage)
    assert controls == [(*key, *val) for key, val in sorted(table.items())]
    if details:
        for order in range(1, 7):
            scores = [row for row in controls if row[0] == 0 and row[1] == order]
            print("order", order, "strongest signed margin", max(scores, key=lambda a: a[-1]),
                  "separated", sum(r[6] for r in scores))
        print("adjacent and central", [r for r in samples if r[0] in (964, 965, 975, 985, 986)])
        scores = []
        for stride in range(1, 33):
            change = delta(series, stride)[965-920:986-920]
            scores.append((min(min(-b, c) for a, b, c, d in change), stride))
        print("same 21 starts, strides 8,16,26, best", scores[7], scores[15], scores[25],
              max(scores))
    for mode in (0, 1):
        row = table[mode, 1, 8]
        print("mode", mode, "prediction", row[4:6] == (965, 985), "metrics", row)
    print("586 verified", len(samples), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
