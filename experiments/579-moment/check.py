"""Independent integer geometry, trigonometric and finite difference checks."""

import argparse
from bisect import bisect_left, bisect_right, insort
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, pi
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
UNIT = 10**10
THRESHOLD = 2074517*10**5
TICKS = list(range(26368, 31745))


def load(name, source):
    spec = spec_from_file_location(name, source)
    module = module_from_spec(spec)
    old = sys.dont_write_bytecode
    sys.dont_write_bytecode = True
    try:
        spec.loader.exec_module(module)
        return module
    finally:
        sys.dont_write_bytecode = old


m = load("moment", ROOT/"moment.py")
path = ROOT/"replay566.py"
fd = load("detector", path if path.exists() else ROOT.parent/"566-invariants"/"check.py")


def constants(weight):
    assert m.c.N == 3073 and (m.c.RATE, m.c.DEGREE, m.c.ORDER) == (64, 12, 11)
    assert m.c.CHARGE > .0055 and 48+4*Q(3073, 5) < 3073
    assert 7**2 > 9*5  # (5-sqrt(5))/8 > 1/3
    assert Q(comb(96, 48), 2**96) >= Q(1, 97)
    assert Q(24*97, 2**48) < Q(1, 10**11)
    # Separate double precision evaluation without the launch-series recurrence.
    angle = 2*pi*(np.arange(3073)/3073-11/96)
    series = np.zeros(3073)
    ratio = Q(1)
    for k in range(1, 49):
        ratio *= Q(k-49, 48+k)
        assert abs(ratio) == Q(comb(96, 48-k), comb(96, 48))
        series -= float(ratio/k)*np.sin(k*angle)
    assert np.max(abs(9+(96/pi)*series-weight)) < 1e-10
    assert np.max(abs(weight)) <= 57
    coord = np.arange(3073)*(96/3073)-11
    active = abs(coord) <= 24
    assert np.max(abs(weight[active]-9-coord[active])) < 1e-10
    lip = .17*(1+16*.16**2)
    assert (57*lip+16*.17)/.0055 < 3200
    assert 3200*1e-9+2*57*lip*3e-8/.0055+1e-6 < .0002
    assert (Q(248, 100)+Q(3, 10**6))/(1-Q(9, 4096)) < Q(5, 2)
    assert Q(250, 8*2048**2) < Q(8, 10**6)
    assert Q(12600, 8*2048**2) < Q(376, 10**6)


def read(path, columns, n):
    with path.open(newline="") as f:
        records = csv.reader(f)
        assert next(records) == columns.split()
        rows = [tuple(map(int, row)) for row in records]
    assert len(rows) == n and all(len(r) == len(columns.split()) for r in rows)
    return rows


def quantized(value, bits):
    a, rem = divmod(value*2**bits, UNIT)
    return a+int(2*rem >= UNIT)


def interval(a, b, mode, bits):
    left, right = min(a, b)-110000, max(a, b)+110000
    if mode:
        return quantized(left, bits), quantized(right, bits)
    if not bits:
        return left, right
    return left*2**(bits+1)-UNIT, right*2**(bits+1)+UNIT


def panels(sequence, mode, p):
    result = []
    for (a, b, k), (u, v, j) in zip(sequence, sequence[1:]):
        result.append((*interval(a, u, mode, p), *interval(b, v, mode, p),
                       min(k, j)-7760000, max(k, j)+7760000))
    return result


def sweep(query, other, side):
    # Count intervals overlapping the query in B while sweeping a bound on A.
    slots = [0]*len(query)
    cursor, starts, ends = 0, [], []
    other = sorted(other, key=lambda box: box[side])
    for idx in sorted(range(len(query)), key=lambda i: query[i][1-side]):
        x = query[idx][1-side]-side
        while cursor < len(other) and other[cursor][side] <= x:
            row = other[cursor]
            insort(starts, row[2])
            insort(ends, row[3])
            cursor += 1
        slots[idx] = bisect_right(starts, query[idx][3])-bisect_left(ends, query[idx][2])
    return slots


def survivors(query, other):
    below = sweep(query, other, 0)
    ended = sweep(query, other, 1)
    return [box for box, b, e in zip(query, below, ended, strict=True) if b > e]


def single(samples, p):
    earliest = {}
    for tick, (a, b, k) in zip(TICKS, samples, strict=True):
        if THRESHOLD-14000000 < k <= THRESHOLD+14000000:
            continue
        codes = {(quantized(a+da, p), quantized(b+db, p))
                 for da in (-30000, 30000) for db in (-30000, 30000)}
        if len(codes) == 1:
            earliest.setdefault((*codes.pop(), int(k > THRESHOLD)), tick)
    return earliest


def decisions(plus, minus, rows, details):
    keys = [(0, 0)]+[(mode, p) for mode in range(2) for p in range(6, 21)]
    for key, row in zip(keys, rows, strict=True):
        assert row[:2] == key
        a, b = panels(plus, *key), panels(minus, *key)
        x, y = survivors(a, b), survivors(b, a)
        if x:
            left, right = min(r[4] for r in x), max(r[5] for r in y)
            margin = min(left-THRESHOLD, THRESHOLD-right)
            assert row[2:7] == (len(x), len(y), left, right, margin)
        else:
            assert not y and row[2:7] == (0,)*5
        hit = (-1,)*3
        if key[0]:
            i, j = single(plus, key[1]), single(minus, key[1])
            hit = min(((i[k], j[k], k[2]) for k in i.keys() & j.keys()), default=hit)
        assert row[7:] == hit
        if details:
            print("decision", *row, flush=True)
    target = 208*10**9
    assert plus[14*2048+1024-TICKS[0]][2]-4000000 > target > plus[-1][2]+4000000
    assert minus[0][2]-4000000 > target > minus[13*2048+1536-TICKS[0]][2]+4000000
    print("predictions", rows[0][6] > 10**8, [r[6] > 10**7 for r in rows if r[1] == 16],
          next(r[7] >= 0 for r in rows if r[:2] == (1, 6)), flush=True)


def separate(sign):
    # Independent scaled finite differences, using integration by parts
    # instead of differentiating the wave for the weighted gradient energy.
    sim = fd.Flux(24, 512)
    y, p = sim.begin((30, -5, 68, 71, 1, sign))
    sim.advance(y, p, 2, 103)
    sim.rate = 2048
    table = []
    for tick in TICKS:
        if tick != TICKS[0]:
            sim.advance(y, p, 2, Q(1, 256))
        e, momentum, charge = sim.values(y, p)[0]
        v = y[1]
        gradient = -(v.conj()*sim.laplace(y)[1]).real
        density = .5*(gradient+abs(p[1])**2+abs(v)**2)+4*sim.b**2*abs(v)**4
        k = np.sum(sim.x*density)/sim.cells-tick*momentum/2048
        table.append(np.array([e, momentum, k])/abs(charge))
    return np.array(table)


def run(details):
    header = "t Aplus Bplus kplus Aminus Bminus kminus"
    tests = read(ROOT/"tests.csv", header, len(TICKS))
    earlier = ROOT/"measure573.csv"
    old = read(earlier if earlier.exists() else ROOT.parent/"573-centroid"/"tests.csv",
               header, len(TICKS))
    assert [row[0] for row in old] == [row[0] for row in tests] == TICKS
    gap = np.max(abs(np.subtract(tests, old)), axis=0)
    print("573 discrepancies", gap/UNIT, flush=True)
    assert max(gap) < 10**4
    assert max(max(row[1], row[4]) for row in tests) < 248*10**8
    controls = read(ROOT/"controls.csv", "mode p plus minus lower upper margin hitplus hitminus bit", 31)
    plus, minus = [r[1:4] for r in tests], [r[4:] for r in tests]
    decisions(plus, minus, controls, details)
    weight = m.weights()
    constants(weight)
    for sign, samples in ((1, plus), (-1, minus)):
        diff = np.max(abs(separate(sign)-np.array(samples)/UNIT), axis=0)
        print(sign, "alternate discrepancy", diff, flush=True)
        assert max(diff) < 1e-6
        check = m.trace(sign, weight, verbose=details)
        update = np.max(abs(check-np.array(samples)), axis=0)
        print(sign, "maximum last-place change", update, flush=True)
        assert max(update) <= 1
    print("579 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    run(parser.parse_args().details)
