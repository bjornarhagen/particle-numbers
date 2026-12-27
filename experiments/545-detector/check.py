"""Independent replay using radial equations and midpoint extrapolation."""

import argparse
import csv
from cmath import rect
from math import cos, dist, floor, hypot, pi, prod, sin, sqrt
from pathlib import Path
from statistics import NormalDist

ROOT = Path(__file__).resolve().parent
LEVELS = (2, 4, 6, 8)
WEIGHTS = [prod(n*n/(n*n-j*j) for j in LEVELS if j != n) for n in LEVELS]
ANGLES = [k*pi/8 for k in range(16)]
FIELDS = ["mode", "g64", "d", "total", "shift", "delta",
          "block_L", "block_D", "block_safe", "route_L", "route_D", "route_safe",
          "cos", "sin", "selected", "mixed"]


def propagate(state, charge, strength, count, step):
    # Modified midpoint in two polar frames. Each field has constant
    # charge. Its instantaneous angular velocity is charge/radius².
    j, k = charge

    def update(origin, y, h):
        r, p, theta, s, q, phi = y
        u, v = r*r, s*s
        w, z = j/u if j else 0., k/v if k else 0.
        return (origin[0]+h*p,
                origin[1]+h*r*(w*w-u-strength*v),
                origin[2]+h*w,
                origin[3]+h*q,
                origin[4]+h*s*(z*z-2+strength*(1-u)-16*v),
                origin[5]+h*z)

    for _ in range(count):
        acc = [0.]*6
        for n, weight in zip(LEVELS, WEIGHTS):
            h = step/n
            a, b = state, update(state, state, h)
            for _ in range(n-1):
                a, b = b, update(a, b, 2*h)
            # End correction, followed by interpolation to h²=0.
            end = update(a, b, h)
            for i in range(6):
                acc[i] += weight*(b[i]+end[i])*.5
        state = tuple(acc)
    return state


def solve(intensity, seed, g, rate):
    a, v = sqrt(intensity), seed/100
    charge = intensity, v*v*sqrt(2+16*v*v)
    start = a, 0., 0., v, 0., 0.
    y = propagate(start, charge, g, 8*rate, 1/rate)
    before = intensity**2/4 + intensity/2 + 2*v*v+12*v**4
    work = g*((intensity-1)*v*v-(y[0]**2-1)*y[3]**2)/2
    data = {}
    for elapsed, run in ((0, 0), (2, 2), (6, 4), (12, 6)):
        y = propagate(y, charge, 0., run*rate, 1/rate)
        r, p, th, s, q, ph = y
        assert (r > 0 if intensity else r == 0)
        assert (s > 0 if seed else s == 0)
        tang_r = charge[0]/r if r else 0.
        tang_s = charge[1]/s if s else 0.
        final = (p*p+q*q+tang_r**2+tang_s**2)/2 + r**4/4+s*s+4*s**4
        error = max(abs(final-before-work),
                    abs(r*tang_r-charge[0]), abs(s*tang_s-charge[1]))
        data[elapsed] = (r, th, s, ph, error, s*tang_s)
    return data


def outputs(a, b):
    r, th, s, ph = a[0], a[1], b[0], b[1]
    total = r*r+s*s
    values = []
    for phi in ANGLES:
        x = r*cos(th)
        y = r*sin(th)
        z = s*cos(ph+phi)
        w = s*sin(ph+phi)
        plus = ((x+z)**2+(y+w)**2)/2
        minus = ((x-z)**2+(y-w)**2)/2
        assert abs(plus+minus-total) < 1e-9
        values.append((plus-minus)/total)
    expected = rect(2*r*s/total, ph-th)
    assert abs(complex(values[0], values[12])-expected) < 1e-9
    assert all(abs(t-expected.real*cos(f)+expected.imag*sin(f)) < 1e-9
               for t, f in zip(values, ANGLES))
    return total, values


def readings(data, pair, g64, mode, drift):
    a, b = pair
    left, right = data[a, 1][drift], data[b, 1][drift]
    if mode == 1:
        assert left[5] < .5 < right[5]
    total, first = outputs(left, right)
    _, second = outputs(right, left)
    mixed = [(x+y)/2 for x, y in zip(first, second)]
    assert all(abs(x-mixed[0]*cos(f)) < 1e-9 for x, f in zip(mixed, ANGLES))
    # Enumerate independent coin outcomes for both seed orders.
    for coin in (0, 1):
        batch = [s for s in (first, second) for k in (0, 1) if k == coin]
        assert [sum(x)/len(batch) for x in zip(*batch)] == mixed
    conditional = hypot(first[0], first[12])
    assert abs(hypot(second[0], second[12])-conditional) < 1e-9
    visibility = hypot(mixed[0], mixed[12])
    if mode != 1:
        assert abs(visibility-1) < 1e-9

    def detector(seed, power):
        state = data[seed, power][drift]
        return state[2]*cos(state[3]), state[2]*sin(state[3])

    de = dist(detector(a, 1), detector(b, 1))
    shift = hypot(*(abs(rect(x[0], x[1]-(8+drift))-1) for x in (left, right)))/sqrt(2)
    results = [mode, g64, drift, total, shift, de]
    if mode != 1:
        assert de < 1e-9
    for power in (1, 2):
        launch_a = detector(a, power)+detector(b, 0)
        launch_b = detector(a, 0)+detector(b, power)
        gap = dist(launch_a, launch_b)
        score = 2*NormalDist(0., .04).cdf(gap/2)-1
        if mode == 2 or not g64:
            assert max(gap, shift, abs(visibility-1)) < 1e-9
        results.extend((gap, score, int(gap/2 > .04)))
    return results+[first[0], first[12], conditional, visibility]


def reproduce(rate):
    rows = [[], [], []]
    balance = 0.
    for g64 in [0, 1, 2, 4]+[8*k for k in range(1, 17)]:
        arms = {(s, i): solve(i, s, g64/64, rate)
                for s in (0, 10, 35, 60) for i in range(3)}
        balance = max(balance, max(v[4] for t in arms.values() for v in t.values()))
        for mode, seeds in enumerate(((35, 35), (10, 60), (0, 0))):
            for d in (0, 2, 6, 12):
                rows[mode].append(readings(arms, seeds, g64, mode, d))
    assert balance < 2e-7, balance
    return rows[0]+rows[1]+rows[2], balance


def replay(details):
    coarse, error1 = reproduce(16)
    fine, error2 = reproduce(32)
    change = max(abs(x-y) for a, b in zip(coarse, fine) for x, y in zip(a, b))
    assert change < 2e-7, change
    maximum = 0
    for name, group in (("tests.csv", fine[:80]), ("controls.csv", fine[80:])):
        with (ROOT/name).open(newline="") as handle:
            reader = csv.reader(handle)
            assert next(reader) == FIELDS
            saved = [list(map(int, x)) for x in reader]
        assert len(group) == len(saved)
        for row, target in zip(saved, group):
            assert len(row) == len(target) == len(FIELDS)
            for i, (got, expected) in enumerate(zip(row, target)):
                if i in (0, 1, 2, 8, 11):
                    assert got == expected
                else:
                    diff = abs(got-floor(1e6*expected+.5))
                    assert diff <= 1, (row[:3], FIELDS[i], got, expected)
                    maximum = max(maximum, diff)
    if details:
        print("step change", change, "balance", error1, error2, "last-place error", maximum)
        partial = [sum(0 < x[j] < .9 for x in fine[:80]) for j in (7, 10)]
        surviving = [x[1] for x in fine[:80:4]
                     if all(min(y[7], y[10]) > .99 and y[8] and y[11] and y[4] > .1
                            for y in fine[:80] if y[1] == x[1] and y[2] in (0, 12))]
        recover = [x[1:3] for x in fine[80:160] if x[15] < .15 and x[14] > .9]
        print("partial block,route", partial, "persistent g64", surviving,
              "conditional recovery g64,d", recover)
    print("545 verified 80 matched, 80 swapped and 80 silent records")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    replay(parser.parse_args().details)
