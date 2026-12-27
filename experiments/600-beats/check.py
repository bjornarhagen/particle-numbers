"""Integer gap scan and a separate symmetric-extrapolation trajectory."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import groupby
from math import atan2, cos, isqrt, prod, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RATE = sqrt(10)/2


def read(name, header, size):
    with (ROOT/name).open(newline="") as file:
        reader = csv.reader(file)
        assert next(reader) == header.split()
        rows = [tuple(map(int, row)) for row in reader]
    assert len(rows) == size and all(len(row) == len(header.split()) for row in rows)
    return rows


def verify_spacing(rows):
    # Bracket every distance in units of 10^-24.
    unit, score = 10**24, 10**24
    winner = None
    for d in range(1, 65536):
        floor_value = isqrt(5*d*d*unit**2//2)
        p = (floor_value+unit//2)//unit
        gap = min(floor_value % unit, unit-1-floor_value % unit)
        assert gap != score
        if gap < score:
            score, winner = gap, (d, p)
        n = d+1
        if n >= 4 and n & (n-1) == 0:
            row = rows[n.bit_length()-3]
            assert row[:3] == (n, *winner)
            _, _, _, a, b, digits = row
            assert b == a+1 and a*10**9 <= score < b*10**9
            assert score*2**digits > unit and (score+1)*2**(digits-1) <= unit


def bounds():
    # Energy and timing estimates in the guide.
    assert Q("1.251")*(2*Q("4.12")**2+4)/4 < 12
    assert 4*12/Q(".499") < 100 and Q("1.15")**2 > 1+Q(".03")*10
    assert 4+(Q("1.15")*Q("1.251")*10)**2/(6*Q(5, 2)) < 25


def sources(x, y, a, k):
    uniform = -2*x-a*(x*x+2*y*y)
    contrast = -2*y-a*y*(2*x-y)
    return (1-2*k)*uniform, (1+k)*contrast


def force(x, y, a, k):
    u, w = sources(x, y, a, k)
    return (1+a*x)*u+2*a*y*w, a*y*u+(1+a*(x-y))*w


def energy(x, y, v, w, a, k):
    u, s = sources(x, y, a, k)
    return 1.5*v*v+3*w*w+.75*u*u/(1-2*k)+1.5*s*s/(1+k)


DIVS = range(1, 7)
WEIGHTS = [prod(Q(i*i, i*i-j*j) for j in DIVS if j != i) for i in DIVS]
assert sum(WEIGHTS) == 1
for power in range(1, 6):
    assert sum(c/i**(2*power) for c, i in zip(WEIGHTS, DIVS, strict=True)) == 0
WEIGHTS = tuple(map(float, WEIGHTS))


def step(initial, a, k, dt):
    # Extrapolate symmetric drift-kick-drift steps in the two projected modes.
    u, z, p, q = initial
    for divisions, coeff in enumerate(WEIGHTS, 1):
        h = dt/divisions
        x, y, v, w = initial
        for _ in range(divisions):
            x += h*v/2
            y += h*w/2
            left, right = force(x, y, a, k)
            v += h*left
            w += h*right
            x += h*v/2
            y += h*w/2
        u += coeff*(x-initial[0])
        z += coeff*(y-initial[1])
        p += coeff*(v-initial[2])
        q += coeff*(w-initial[3])
    return u, z, p, q


def events(a, k):
    state = (1., 1., 0., 0.)
    yield 0., state
    t, count = 0., 1
    while count < 512:
        nxt = step(state, a, k, .125)
        if state[2] > 0 >= nxt[2]:
            left, right = 0., .125
            for _ in range(34):
                delta = (left+right)/2
                st = step(state, a, k, delta)
                if st[2] > 0:
                    left = delta
                else:
                    right = delta
            yield t+delta, st
            count += 1
        t += .125
        assert t < 4096
        state = nxt


def sectors():
    markers = [complex(cos(tau*RATE*j), sin(tau*RATE*j)) for j in range(512)]
    edges = []
    for i, z in enumerate(markers):
        diffs = [u/z for j, u in enumerate(markers) if i != j]
        left = 1+max((r for r in diffs if r.imag < 0), key=lambda r: r.real)
        right = 1+max((r for r in diffs if r.imag > 0), key=lambda r: r.real)
        edges.append((z*left/abs(left), z*right/abs(right)))
    return markers, edges


def inspect(key, rows, markers, edges, details):
    a, k = key[0]/1e6, .25+key[1]/1e7
    initial = energy(1., 1., 0., 0., a, k)
    drift = gap = fraction = 0.
    peak = 0.
    min_margin, mismatch, ambiguous = 1., 0, 0
    codes = []
    for n, (row, (time, state)) in enumerate(zip(rows, events(a, k), strict=True)):
        assert row[:3] == (*key, n)
        x, y, v, w = state
        assert abs(v) < 1e-8 and force(x, y, a, k)[0] < -.4
        if n:
            assert 5 < time-peak < 8
        peak = time
        drift = max(drift, abs(energy(*state, a, k)/initial-1))
        z = complex(y, -w/RATE)
        codes.append(z)
        left, right = edges[n]
        margin = min((z/left).imag, -(z/right).imag)
        min_margin = min(min_margin, margin)
        prediction = sorted(((z/u).real, j) for j, u in enumerate(markers))
        if prediction[-1][0]-prediction[-2][0] < 1e-9:
            ambiguous += 1
        else:
            assert row[7] == prediction[-1][1]
        mismatch += row[7] != n
        for i, value in zip((3, 4, 5, 6, 8), (time, x, y, w, margin), strict=True):
            gap = max(gap, abs(value-row[i]*1e-9))
    assert len(codes) == 512 and gap < 1e-6 and drift < 1e-7
    raw = a*min(abs(x-y) for i, x in enumerate(codes) for y in codes[:i])/2
    angles = sorted(atan2(z.imag, z.real) % tau for z in codes)
    fraction = min((t-angles[i-1]) % tau for i, t in enumerate(angles))/tau
    if details:
        print(key, "wrong", mismatch, "margin", min_margin, "calibrated half-distance", raw,
              "min phase gap", fraction, "robust", a*(min_margin-5e-5) > 1e-7, flush=True)
    return drift, gap, ambiguous


def verify(details):
    controls = read("controls.csv", "N d p low high bits", 15)
    verify_spacing(controls)
    bounds()
    tests = read("tests.csv", "a6 dk7 n t X Y velocity label margin", 6144)
    expected = [(a, d) for a in (1, 10, 100, 300, 1000, 3000, 10000, 30000)
                for d in ((-10, -1, 0, 1, 10) if a == 100 else (0,))]
    markers, edges = sectors()
    results = []
    for (key, group), target in zip(groupby(tests, key=lambda r: r[:2]), expected, strict=True):
        assert key == target
        results.append(inspect(key, group, markers, edges, details))
    d, g, q = zip(*results, strict=True)
    print("max relative energy drift, discrepancy, ambiguous", max(d), max(g), sum(q))
    print("600 verified", len(tests), len(controls))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
