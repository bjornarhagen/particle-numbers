"""Independent scalar Taylor evolution for the three coordinates and two envelopes."""

import argparse
import cmath
import csv
import math
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ORDER = 18


def value(c, h):
    x = c[-1]
    for v in reversed(c[:-1]):
        x = v+h*x
    return x


def step(state, h, a, k):
    q = [list(pair) for pair in state]
    u = [[], [], []]
    for j in range(ORDER):
        for x, force in zip(q, u, strict=True):
            force.append(-2*x[j]-a*sum(x[l]*x[j-l] for l in range(j+1)))
        for i, x in enumerate(q):
            left, right = u[i-1], u[i-2]
            rhs = u[i][j]-k*(left[j]+right[j])
            rhs += a*sum(x[j-l]*(u[i][l]-k*(left[l]+right[l])) for l in range(j+1))
            x.append(rhs/((j+1)*(j+2)))
    return [(value(x, h), value([j*v for j, v in enumerate(x) if j], h)) for x in q]


def energy(state, a, k):
    u = [-x*(2+a*x) for x, _ in state]
    return sum(.5*p*p+.25*u[i]**2-.5*k*u[i]*u[i-1]
               for i, (_, p) in enumerate(state))


def averages(s, t, d, tau):
    # Symmetry keeps all transverse components in one fixed ratio.
    z = (s+t)/3
    weights = [s-z, t-z, -z]
    w = complex(1)
    base = sum(v*v for v in weights)/3
    count = math.ceil(6*tau)
    for _ in range(count):
        u, v = [z], [w]
        for j in range(ORDER):
            z2 = sum(v[k]*v[j-k] for k in range(j+1))
            zw = sum(u[k]*v[j-k].conjugate() for k in range(j+1))
            u.append(1j*(3*base*z2/8-d*u[j])/(j+1))
            v.append(1j*(1.5*zw+d*v[j])/(j+1))
        z, w = value(u, tau/count), value(v, tau/count)
    assert abs(4*abs(z)**2+base*abs(w)**2-4*((s+t)/3)**2-base) < 1e-8
    return z, [v*w for v in weights]


def replay(n, s, t, d, rate):
    a = 1/(4*math.pi*n)
    k = -.5+d*a
    state = [(s, 0), (t, 0), (0, 0)]
    start = energy(state, a, k)
    laps, b = {}, 0
    for target in ([1, 2, 4] if not d else [1])+(
            [6, 8, 12, 16, 20, 24, 28, 32] if not d and n == 4 else []):
        for _ in range((target-b)*n*rate):
            state = step(state, 2*math.pi/rate, a, k)
        b = target
        assert abs(energy(state, a, k)-start) < 1e-6*max(1, start)
        laps[b] = state
    return laps


def compare(state, n, s, t, d, b, h):
    a = 1/(4*math.pi*n)
    if h:
        state = step(state, h, a, -.5+d*a)
    phase = cmath.exp(1j*h)
    z, w = averages(s, t, d, b/2+a*h)
    q, p = zip(*state, strict=True)
    m, velocity = sum(q)/3, sum(p)/3
    distance = abs((m-.5j*velocity)-z*phase*phase)
    for j, actual in enumerate(state):
        x = actual[0]-m-1j*(actual[1]-velocity)
        distance = max(distance, abs(x-w[j]*phase))
    predicted = -(2*z*phase*phase+w[2]*phase).imag
    return p[2], predicted, distance, s*t*(1+a*q[2])*p[2], s*t*predicted


def table(name, header):
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == (header+" speed average distance margin predicted").split()
        data = [tuple(map(int, row)) for row in rows]
    assert all(len(row) == len(header.split())+5 for row in data)
    assert data == sorted(data)
    return {row[:-5]: [x*1e-9 for x in row[-5:]] for row in data}, len(data)


def verify(details):
    tests, size = table("tests.csv", "N s t b")
    controls, count = table("controls.csv", "N s t D H")
    assert size == len(tests) == 104 and count == len(controls) == 200
    worst = 0.
    for n, s, t in product((1, 2, 4, 8, 16, 32), (-1, 1), (-1, 1)):
        for code in ((-32, -1, 0, 1, 32) if n in (4, 16) else (0,)):
            d = code/128
            laps = replay(n, s, t, d, 28)
            for b, state in laps.items():
                if d == 0:
                    expected = tests[n, s, t, b]
                    got = compare(state, n, s, t, d, b, 0)
                    worst = max(worst, *(abs(x-y)/max(1, abs(y))
                                         for x, y in zip(got, expected, strict=True)))
                if b == 1 and n in (4, 16):
                    for offset in (-8, -1, 0, 1, 8):
                        expected = controls[n, s, t, code, offset]
                        got = compare(state, n, s, t, d, b, offset/64)
                        worst = max(worst, *(abs(x-y)/max(1, abs(y))
                                             for x, y in zip(got, expected, strict=True)))
    assert worst < 1e-6, worst
    if details:
        print("Taylor comparison", worst)
        for n in (1, 2, 4, 8, 16, 32):
            rows = [r for key, r in tests.items() if key[0] == n and key[3] == 1]
            print("N, minimum margin, maximum distance", n, min(r[3] for r in rows),
                  max(r[2] for r in rows))
        for name, rows in (("full", tests), ("offset", controls)):
            print(name, "misses", sum(r[3] <= 0 for r in rows.values()),
                  "closest", min((abs(r[3]), k) for k, r in rows.items()))
        small = [r[3] for k, r in controls.items() if max(abs(k[3]), abs(k[4])) <= 1]
        print("Minimum margin in target box", min(small))
    print("610 verified 104 resonant and 200 shifted trials")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
