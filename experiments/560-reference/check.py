"""Replay using W=v/b and a separate detector error calculation."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay556.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"556-parity"/"check.py"
SPEC = spec_from_file_location("replay556", SOURCE)
reference = module_from_spec(SPEC)
SPEC.loader.exec_module(reference)
fd = reference.fd
T = 57453/100000


def readings(initial, final, target):
    power = final/initial
    distance = target*(T-power)
    ratio = target*(T/power-1)
    answer = 2*int(distance*target >= 0)-1
    safe = incorrect = 0
    for gain in (1/10, 1, 10):
        minimum = distance-.01*power-(1+T)*1e-7/(gain*initial)
        safe += int(minimum > 0)
        offsets = [(e*T-f)/(1000*gain*initial)
                   for e, f in product((1, -1), repeat=2)]
        incorrect += sum((1 if T-power+err >= 0 else -1) != target for err in offsets)
        # Compare the analytic minimum with all vertices of the joint
        # gain and offset box, evaluated on the raw readings.
        extreme = min(target*(T*(gain*initial+dx)-((gain*k)*final+dy))
                      for dx, dy in product((1e-7, -1e-7), repeat=2) for k in (.99, 1.01))
        assert abs(extreme/(gain*initial)-minimum) < 1e-12
        assert (minimum > 0) == (extreme > 0)
    return power, distance, answer, ratio, safe, incorrect


def settings():
    for n in (20, 40, 80):
        for a in (-7, -3, 3, 7):
            yield (0, n, a, 70, 70)
    for n in (20, 80):
        for a in (-7, 7):
            for first in (63, 77):
                for second in (63, 77):
                    yield (1, n, a, first, second)


def partial(method, y, p, steps):
    dt = 1/method.rate
    for _ in range(steps):
        a = method.field(y, 2)
        b = method.field(y+dt*p/2, 2)
        c = method.field(y+dt*p/2+dt*dt*a/4, 2)
        d = method.field(y+dt*p+dt*dt*b/2, 2)
        y += dt*p+dt*dt*(a+b+c)/6
        p += dt*(a+2*b+2*c+d)/6


def experiment(method, tag, s, r):
    _, den, shift, signal, probe = tag
    method.b = 1/den
    x = method.x
    y, p = fd.incident(x, 3, 1.)
    f, df = fd.shape(x+9-shift*.125)
    ref, dref = fd.shape(x-9)
    theta = (s*signal*f+r*probe*ref)/100
    y[0] = np.cos(theta)+1j*np.sin(theta)
    p[0] = 1j*y[0]*(r*probe*dref-s*signal*df)/100
    first = fd.size2(y[1, 57*method.cells])*method.b**2
    start = method.true_energy(y, p, 2)
    method.run(y, p, 2, 19)
    history, rows = [], {}
    for j in range(-2, 3):
        partial(method, y, p, (14 if j == -2 else 1)*method.rate//16)
        method.drift = max(method.drift, abs(method.true_energy(y, p, 2)/start-1))
        tails = y[:, method.edge]
        tails[0] -= 1
        method.boundary = max(method.boundary, np.max(np.abs(tails)),
                              np.max(np.abs(p[:, method.edge])))
        history.append(np.array([*y, *p]))
        for i in (-1, 0, 1):
            last = fd.size2(y[1, (317+i)*method.sample])*method.b**2
            rows[tag+(s, r, j, i)] = readings(first, last, s*r)
    return rows, np.array(history)


def simulate(cells, rate, details):
    method = reference.Scaled(cells, rate)
    table = {}
    for idx, tag in enumerate(settings()):
        for r in (-1, 1):
            positive, plus = experiment(method, tag, 1, r)
            negative, minus = experiment(method, tag, -1, -r)
            plus[:, ::2] = plus[:, ::2].conj()
            method.symmetry = max(method.symmetry, np.max(np.abs(plus-minus)))
            table.update(positive)
            table.update(negative)
        if details and idx in (11, 27):
            print(cells, idx+1, "configurations. Drift", method.drift,
                  "edge", method.boundary, "symmetry", method.symmetry, flush=True)
    assert method.drift < 1e-5 and method.boundary < 1e-7 and method.symmetry < 1e-8
    return table


def compare(low, high):
    return max(abs(a-b) for key in high for a, b in zip(low[key], high[key]))


def report(records):
    for grid in (0, 1):
        for nominal in (True, False):
            group = [(key, value) for key, value in records.items() if key[0] == grid
                     and (key[-2:] == (0, 0)) == nominal]
            print("grid", grid, "central", nominal, "number", len(group),
                  "correct", sum(k[5]*k[6] == v[2] for k, v in group),
                  "min margin", min(v[1] for k, v in group),
                  "robust counts by gain", [sum(v[4] >= m for k, v in group)
                                           for m in (3, 2, 1)],
                  "uncorrected errors", sum(v[5] for k, v in group))
            if grid == 0 and nominal:
                print("least drift tolerance", min(v[3] for k, v in group))
                print("worst case", min(group, key=lambda item: item[1][1]))


def verify(details):
    low = simulate(16, 128, details)
    high = simulate(24, 256, details)
    assert len(low) == len(high) == 1680
    refined = compare(low, high)
    assert refined < 1e-5, refined
    for name, expected in (("tests.csv", 112), ("controls.csv", 1680)):
        saved = {}
        with (HERE/name).open(newline="") as h:
            reader = csv.reader(h)
            assert next(reader) == ("grid den a signal reference sigma rho j i "
                                    "intensity margin answer drift robust raw_wrong").split()
            for row in reader:
                assert len(row) == 15
                key = tuple(map(int, row[:9]))
                assert key not in saved
                values = list(map(int, row[9:]))
                saved[key] = [x/1e7 if i in (0, 1, 3) else x for i, x in enumerate(values)]
        group = {k: high[k] for k in sorted(high) if expected == 1680 or k[-2:] == (0, 0)}
        assert len(saved) == expected and list(saved) == list(group)
        error = compare(saved, group)
        assert error < 1e-5, error
        if details:
            print(name, "refinement", refined, "cross", error)
    if details:
        report(high)
    print("560 verified 112 central readings and 1680 sensitivity rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
