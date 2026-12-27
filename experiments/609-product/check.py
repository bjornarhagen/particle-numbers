"""Taylor-series replay of the full homogeneous three-field equations."""

import argparse
import csv
from itertools import product
from math import pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def coefficient(a, b, n):
    return sum(a[i]*b[n-i] for i in range(n+1))


def advance(z, p, h, a, k):
    # z=(field-1)/a. Expand z''=-(1+az) G (2z+a z²)
    # using ordinary Taylor coefficients up to degree 16.
    y = [[x, v] for x, v in zip(z, p)]
    b = [[], [], []]
    for n in range(15):
        u = [2*f[n]+a*coefficient(f, f, n) for f in y]
        for i, (f, force) in enumerate(zip(y, b)):
            force.append(k*(u[(i+1) % 3]+u[(i+2) % 3])-u[i])
            f.append((force[-1]+a*coefficient(f, force, n))/((n+1)*(n+2)))
    pos, vel = [], []
    for f in y:
        value = speed = 0.
        for j in range(16, 0, -1):
            value = h*value+f[j]
            speed = h*speed+j*f[j]
        pos.append(h*value+f[0])
        vel.append(speed)
    return pos, vel


def energy(z, p, a, k):
    u, v, w = [-(2+x*a)*x for x in z]
    return (2*sum(x*x for x in p)+u*u+v*v+w*w-2*k*(u*v+v*w+w*u))/4


def sample(z, p, a, s, t, i, j, m):
    # The detuning axis and the delay axis have m=1 only.
    d = i*a/8
    shift = j*a/8
    wt = sqrt(1+2*d)
    wm = sqrt(4-4*d)
    l = (s+t)/3
    slow = (wt-1)*2*pi*m+wt*shift
    fast = (wm-2)*2*pi*m+wm*shift
    linear = l*(wt*sin(slow)-wm*sin(fast))/a
    expected = m*pi*s*t+3*l*(pi*i/4-j/8)
    u = -2*(1+a*z[2])*p[2]/a
    good = -s*t*u
    return (z[2], p[2]/a, linear, expected, u, good, int(good > 0), int(good > 1))


def simulate(rate, details):
    tests, controls = {}, {}
    drift = 0.
    offsets = [(0, x) for x in (-16, -8, -1, 1, 8, 16)]
    offsets += [(x, 0) for x in (-4, -2, -1, 1, 2, 4)]
    for a4, s, t in product((1, 10, 100, 400, 1000), (-1, 1), (-1, 1)):
        stress = a4 in (1, 100)
        a = a4*1e-4
        for i, j in [(0, 0)]+(offsets if stress else []):
            k = -.5+i*a/8
            assert 1-2*k > 0 and 1+k > 0
            turns = 1 if i or j else 32
            z, p = [s, t, 0.], [0.]*3
            e0 = energy(z, p, a, k)
            dt = (2*pi+j*a/8)/rate
            for step in range(1, turns*rate+1):
                z, p = advance(z, p, dt, a, k)
                drift = max(drift, abs(energy(z, p, a, k)-e0)/e0)
                if step % rate:
                    continue
                m = step//rate
                row = sample(z, p, a, s, t, i, j, m)
                if m == 1 and stress:
                    controls[a4, s, t, i, j] = row
                if turns == 32 and (m & (m-1)) == 0:
                    tests[a4, s, t, m] = row
    if details:
        print("Taylor steps per period", rate, "energy", drift, flush=True)
    assert drift < 1e-6 and len(tests) == 120 and len(controls) == 104
    return tests, controls


def table(name, header, width, low, high, details):
    by_level, cross = (0.,), (0.,)
    with (HERE/name).open(newline="") as f:
        raw = csv.reader(f)
        assert next(raw) == (header+" X velocity linear predicted read margin hit safe").split()
        for key, row in zip(sorted(high), raw, strict=True):
            assert tuple(map(int, row[:width])) == key
            for j, (u, v, r) in enumerate(zip(low[key], high[key], row[width:], strict=True)):
                if j >= 6:
                    assert u == v == int(r), (key, j, u, v, r)
                else:
                    by_level = max(by_level, (abs(u-v)/max(1., abs(v)), key, j, u, v))
                    cross = max(cross, (abs(v-int(r)/1e9)/max(1., abs(v)), key, j, v, int(r)/1e9))
    if details:
        print(name, "refinement", by_level, "against driver", cross, flush=True)
    assert max(by_level[0], cross[0]) < 1e-6


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verbose = parser.parse_args().details
    a, b = simulate(64, verbose)
    c, d = simulate(128, verbose)
    table("tests.csv", "a4 s t m", 4, a, c, verbose)
    table("controls.csv", "a4 s t alpha8 beta8", 5, b, d, verbose)
    print("609 verified 120 returns and 104 detuning and timing tests")
