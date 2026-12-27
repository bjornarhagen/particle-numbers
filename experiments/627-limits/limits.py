"""Worst-case phase margins with a fixed query horizon."""

import csv
from itertools import product
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
TICKS = 10**30
SLOPE = TICKS//10**7
DISPLAY = TICKS//10**15


def gap(d):
    # floor(TICKS times distance from the nearest whole turn).
    u = isqrt((5*d*d*TICKS*TICKS)//2)
    v = u % TICKS
    return v if 2*v < TICKS else TICKS-1-v


GAPS = [gap(d) for d in range(512)]


def worst(known, last, loss, delta7, eps5):
    a, b = int(loss == 1), last-int(loss == 2)
    if known:
        origin, span, noise = 0, b, 200*eps5
    else:
        origin, span, noise = b, b-a, 400*eps5
    # The margin is in units of 1/(span*TICKS).
    rise = min(2*delta7*span, noise)*SLOPE
    first = 512
    entries = []
    for lag in range(1, 511-last):
        base = span*(GAPS[lag]-(lag*delta7+noise)*SLOPE)
        margin = base-(511-lag-origin)*rise
        entries.append((margin, lag))
        if margin < 0:
            start = last+1
            if rise:
                start = max(start, origin+base//rise+1)
            assert base-(start-origin)*rise+span <= 0 and start+lag <= 511
            first = min(first, start+lag)
    (low, d), (second, _) = sorted(entries)[:2]
    assert low+span <= second
    scaled = low//(span*DISPLAY)
    assert low+span <= (scaled+1)*span*DISPLAY
    return d, scaled, first


def tests():
    params = product((0, 1), (8, 16, 32, 54, 55, 64, 128, 256), range(3),
                     (0, 1, 4, 15, 20, 40), (0, 1, 16))
    for keys in params:
        yield keys+worst(*keys)


def controls():
    # The first phase separates missing 0 when the origin is known.
    # Subsequent jumps separate steps of size one and two.
    assert GAPS[1] > (3*40+4*1600)*SLOPE
    for known, last in product(range(2), (4, 8, 16, 32)):
        for absent in range(last+1):
            mask = 1 << absent
            if not known and absent in (0, last):
                mask = 1+(1 << last)
            yield known, last, absent, mask


def save(file, columns, rows):
    data = list(rows)
    with (ROOT/file).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(data)
    print(file, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "known L loss delta7 eps5 lag margin15 first", tests())
    save("controls.csv", "known L missed possible", controls())
