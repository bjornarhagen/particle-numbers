"""Propagate waves by splitting each profile into antipodal parts."""

import csv
from cmath import exp, phase
from itertools import product
from math import cos, pi, sin, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def turns(values):
    assert min(map(abs, values)) > .15
    increments = [phase(z/values[j-1]) for j, z in enumerate(values)]
    assert max(map(abs, increments)) < .4
    score = sum(increments)/tau
    assert abs(round(score)-score) < 1e-10
    return round(score)


def slots(n, signs, mask):
    a, b = [], []
    expected = 0
    for j in range(n):
        s = 1 if signs & (1 << j) else -1
        enabled = (mask >> j) & 1
        expected += s*enabled
        for k in range(48):
            v = k/48
            w = tau*v*v*(3-2*v)
            a.append(.5+1j*s*sin(w))
            b.append(.5+1j*enabled*(cos(w)-1))
    a = a+a
    b = b+[x.conjugate() for x in b]
    start = [x+y for x, y in zip(a, b)]
    assert turns(a) == turns(b) == 0
    half = 48*n
    result = []
    for tick in range(5):
        wave = [(z+start[j-half]+(-1j)**tick*(z-start[j-half]))/2
                for j, z in enumerate(start)]
        assert min(map(abs, wave)) >= 1-1e-12
        result.append(turns(wave))
        assert all(q == 1 for q in wave[::48])  # sampling only endpoints is blind
    assert result == [0, expected, 0, expected, 0]
    return result


def run():
    with (ROOT/"tests.csv").open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow("size signs mask launch quarter half third full".split())
        for n in range(1, 6):
            replies = set()
            for s in range(2**n):
                reply = []
                for b in range(2**n):
                    values = slots(n, s, b)
                    out.writerow([n, s, b, *values])
                    reply.append(values[1])
                replies.add(tuple(reply))
            assert len(replies) == 2**n and len({v[-1] for v in replies}) == n+1

    radius = 10.
    angles = [tau*j/1024 for j in range(1024)]
    with (ROOT/"controls.csv").open("w", newline="") as file:
        log = csv.writer(file, lineterminator="\n")
        log.writerow("second first offset step winding".split())
        for s, f, err, k in product((-1, 1), range(-1, 2), range(-1, 2), range(5)):
            t = k*pi/2+err/32
            def value(x):
                return 1+1j*(2*f*sin(x)*exp(-1j*t)+s*sin(2*x)*exp(-4j*t))
            wave = [value(x) for x in angles]
            radius = min(radius, min(map(abs, wave)))
            w = turns(wave)
            assert w == (s if f and k % 2 else 0)
            log.writerow([s, f, err, k, w])
    for s in (-1, 1):
        # Deliberately translate instead of dispersing.
        assert turns([1+1j*s*(2*sin(x-pi/2)+sin(2*x-pi)) for x in angles]) == 0
        for x in angles:
            f = s*(2*sin(x)+sin(2*x))
            assert abs(.5+1j*f) == abs(.5-1j*f)
    assert abs(1+2*sin(-pi/6)) < 1e-14
    print("675 two-sine controls minimum modulus", radius)


if __name__ == "__main__":
    run()
