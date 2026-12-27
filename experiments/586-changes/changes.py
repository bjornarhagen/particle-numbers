"""Exact finite differences of the 585 energy enclosures."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"limits585.csv"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"585-reversal"/"controls.csv"
U = 10**12
H = Q(1, 65536)
FIRST = 920
TESTS = "tick plus_low plus_high minus_low minus_high dp_low dp_high dm_low dm_high margin"
CONTROLS = ("mode order stride eligible negpos posneg separated first last worst "
            "best_tick best_sign best_margin")


def expand(a, b):
    # Match 582's strict upper rounding of the square root.
    root = Q(isqrt(b*U)+1, U)
    eta = H*(Q(3, 5)+H)
    pad = ceil(U*(2*root*eta+eta*eta+H*H/4))
    return max(0, a-pad), b+pad


def gap(a, b, c, d):
    return max(a-d, 0)-max(c-b, 0)


def read():
    with SOURCE.open(newline="") as stream:
        data = csv.reader(stream)
        assert next(data) == "tick plus_low plus_high minus_low minus_high Xgap Egap".split()
        samples = []
        for i, row in enumerate(data, FIRST):
            t, a, b, c, d, x, e = map(int, row)
            assert t == i and 0 < a <= b and 0 < c <= d
            assert gap(a, b, c, d) == x
            values = (*expand(a, b), *expand(c, d))
            assert gap(*values) == e
            samples.append(values)
    assert len(samples) == 233
    return samples


def differences(samples, order, stride, extra):
    weights = [(-1)**(order-k)*comb(order, k) for k in range(order+1)]
    allowance = extra*2**order
    out = []
    for i in range(len(samples)-order*stride):
        bounds = [-allowance, allowance, -allowance, allowance]
        for k, weight in enumerate(weights):
            a, b, c, d = samples[i+k*stride]
            pair = (a, b, c, d) if weight > 0 else (b, a, d, c)
            for j, v in enumerate(pair):
                bounds[j] += weight*v
        out.append(tuple(bounds))
    return out


def assess(series):
    count1 = count2 = disjoint = 0
    best = None
    start = None
    run = (0, 0, 0)
    for t, (a, b, c, d) in enumerate(series, FIRST):
        m, n = min(-b, c), min(a, -d)
        count1 += m > 0
        count2 += n > 0
        disjoint += b < c or d < a
        trial = (max(m, n), t, -1 if m >= n else 1)
        if best is None or trial[0] > best[0]:
            best = trial
        if m > 0:
            if start is None:
                start, worst = t, m
            worst = min(m, worst)
            if not run[0] or t-start > run[1]-run[0]:
                run = (start, t, worst)
        else:
            start = None
    value, tick, sign = best
    return len(series), count1, count2, disjoint, *run, tick, sign, value


def compute():
    samples = read()
    controls = []
    for mode in range(2):
        for order in range(1, 7):
            for stride in range(1, 33):
                series = differences(samples, order, stride, 2*mode)
                row = (mode, order, stride, *assess(series))
                controls.append(row)
                if (mode, order, stride) == (0, 1, 8):
                    canonical = series
                if order == 1 and stride in (8, 16):
                    print("run and best", row)
    rows = []
    for i, pair in enumerate(samples):
        a, b, c, d = canonical[i] if i < len(canonical) else (0,)*4
        rows.append((i+FIRST, *pair, a, b, c, d, min(-b, c)))
    return rows, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    tests, controls = compute()
    save("tests.csv", TESTS, tests)
    save("controls.csv", CONTROLS, controls)
