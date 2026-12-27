"""Frozen corridor thresholds on fresh inputs and displaced sampling times."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source570.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"570-corridor"/"corridor.py"
SPEC = spec_from_file_location("source570", SOURCE)
line = module_from_spec(SPEC)
SPEC.loader.exec_module(line)
HEADER = "group den a signal reference rho j"


def launches():
    for n, a, first, sign in product((24, 40, 64), (-6, 0, 6), (67, 74), (-1, 1)):
        yield 0, n, a, first, 141-first, sign
    for n, a, pair, sign in product((24, 64), (-6, 6), ((61, 63), (77, 79)), (-1, 1)):
        yield 1, n, a, *pair, sign


def evaluate(trace, j):
    stop = 36*8+4*j
    total, _ = line.integrate(trace[:stop+1], 2, False)
    center = trace[33*8+j, 64]
    return total, center, 1 if total >= 5 else -1, 1 if center <= .6 else -1


def simulate(level):
    m = line.Corridor(level)
    tests, controls = {}, {}
    for row in launches():
        group, n, a, amp, ref, sign = row
        y = m.prepare((0, n, a, amp, ref, 1, sign))
        start = m.energy(y)
        readings = []
        for k in range(37*8+1):
            if k:
                m.advance(y)
            readings.append(n*n*(1-abs(y[2, ::m.stride][line.Y])**2))
            if k % 8 == 0:
                m.balance = max(m.balance, abs(m.energy(y)/start-1))
                far = y[:, m.edge_mask]
                far[[0, 2]] -= 1
                m.edge = max(m.edge, np.max(abs(far)))
        data = np.array(readings)
        for j in range(-2, 3):
            key = row+(j,)
            total, center, first, second = evaluate(data, j)
            finer = line.integrate(data[:289+4*j], 1, False)[0]
            tests[key] = (total, center, finer, first, second)
            for gain, bias in product((95, 100, 105), (-1, 0, 1)):
                shifted = data*(gain/100)+(bias*1e-5)*n*n
                controls[key+(gain, bias)] = evaluate(shifted, j)
    print(level, "energy", m.balance, "edge", m.edge, flush=True)
    assert len(tests) == 260 and len(controls) == 2340
    assert m.balance < 1e-5 and m.edge < 1e-7
    return tests, controls


def report(tests, controls):
    for group in (0, 1):
        for j in range(-2, 3):
            basic = [(k[5], v) for k, v in tests.items() if k[0] == group and k[6] == j]
            all_cases = [(k[5], v) for k, v in controls.items() if k[0] == group and k[6] == j]
            print(group, j, "correct", [sum(p == v[i] for p, v in basic) for i in (-2, -1)],
                  "of", len(basic), "with errors",
                  [sum(p == v[i] for p, v in all_cases) for i in (-2, -1)], "of", len(all_cases))
    print("quadrature", max(abs(v[0]-v[2]) for v in tests.values()))
    print("least distances", min(abs(v[0]-5) for v in controls.values()),
          min(abs(v[1]-.6) for v in controls.values()))


def save(name, extra, data):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(HEADER.split()+extra.split())
        for k, v in sorted(data.items()):
            writer.writerow((*k, *(round(x*1e8) for x in v[:-2]), *v[-2:]))
    print(name, len(data))


if __name__ == "__main__":
    coarse = simulate(1)
    fine = simulate(2)
    for a, b in zip(coarse, fine):
        error = max(abs(x-y)/max(1, abs(y)) for k in b for x, y in zip(a[k], b[k]))
        print("refinement", error)
        assert error < 1e-5
    report(*fine)
    save("tests.csv", "total center finer answer1 answer2", fine[0])
    save("controls.csv", "gain bias total center answer1 answer2", fine[1])
