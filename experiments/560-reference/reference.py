"""Two intensity readings, fixed threshold. Use actual v throughout."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source551.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"551-packets"/"packets.py"
SPEC = spec_from_file_location("source551", SOURCE)
packet = module_from_spec(SPEC)
SPEC.loader.exec_module(packet)
T = .57453
SIGNS = (-1, 1)
COLUMNS = ("grid den a signal reference sigma rho j i intensity margin "
           "answer drift robust raw_wrong").split()


def variations():
    for den, shift in product((20, 40, 80), (-7, -3, 3, 7)):
        yield 0, den, shift, 70, 70
    for den, shift, a, b in product((20, 80), (-7, 7), (63, 77), (63, 77)):
        yield 1, den, shift, a, b


def compare(p, q, parity):
    # No launch parameter is an input to the comparator.
    normalized = q/p
    margin = parity*(T-normalized)
    answer = 1 if T*p >= q else -1
    robust = raw_errors = 0
    for gain in (.1, 1., 10.):
        for x, y in product((-.001, .001), repeat=2):
            first = gain*p+x
            last = gain*q+y
            raw = 1 if T*first >= last else -1
            corrected = 1 if T*(first-x) >= last-y else -1
            assert corrected == answer
            raw_errors += int(raw != parity)
        worst = min(parity*(T*(gain*p+1e-7*e)-gain*(1+u*.01)*q-1e-7*f)
                    for u, e, f in product(SIGNS, repeat=3))
        estimate = gain*p*(margin-.01*normalized)-(1+T)*1e-7
        assert abs(worst-estimate) < 1e-15
        robust += int(worst > 0)
    return normalized, margin, answer, margin/normalized, robust, raw_errors


def advance(y, method, ticks):
    # Use 551's split steps with 1/16-time output intervals.
    packet.kick(y, method.a/2, 2)
    for step in range(ticks*(method.rate//16)):
        if step:
            packet.kick(y, method.a, 2)
        packet.drift(y, method.long)
        packet.kick(y, (method.a+method.b)/2, 2)
        packet.drift(y, method.reverse)
        packet.kick(y, (method.a+method.b)/2, 2)
        packet.drift(y, method.long)
    packet.kick(y, method.a/2, 2)


def simulate(level):
    method = packet.Simulation(level)
    x = method.x
    site = [int(np.argmin(abs(x+8.375-i/8))) for i in (-1, 0, 1)]
    initial = int(np.argmin(abs(x-9)))
    assert x[initial] == 9 and list(x[site]) == [-8.5, -8.375, -8.25]
    boundary = np.abs(x) >= 40
    energy = edge = sign_error = 0.
    samples = {}
    for tag in variations():
        area, n, a, amp, ref = tag
        f, df = packet.bump(x+9-a/8)
        h, dh = packet.bump(x-9)
        assert not np.any(f*h)
        recorded = {}
        for s, r in product(SIGNS, repeat=2):
            y = packet.launch(x, -1, n)
            y[0] = np.exp(.01j*(s*amp*f+r*ref*h))
            y[2] = .01j*(-s*amp*df+r*ref*dh)*y[0]
            p = abs(y[1, initial])**2
            e0 = method.energy(y, 2)
            for j in range(-2, 3):
                advance(y, method, 318 if j == -2 else 1)
                energy = max(energy, abs(method.energy(y, 2)/e0-1))
                far = y[:, boundary]
                far[0] -= 1
                edge = max(edge, np.max(np.abs(far)))
                for i, pos in zip((-1, 0, 1), site):
                    samples[tag+(s, r, j, i)] = compare(p, abs(y[1, pos])**2, s*r)
                if s == -1:
                    recorded[r, j] = y.copy()
                else:
                    pair = recorded[-r, j]
                    pair[::2] = pair[::2].conj()
                    sign_error = max(sign_error, np.max(np.abs(pair-y)))
    print("level", level, "drift", energy, "edge", edge, "symmetry", sign_error, flush=True)
    assert energy < 1e-5 and edge < 1e-7 and sign_error < 1e-8
    return samples


def report(table):
    for area in [0, 1]:
        for central in (True, False):
            group = [(k, v) for k, v in table.items() if k[0] == area
                     and ((k[7:] == (0, 0)) == central)]
            print("grid", area, "central", central, "correct",
                  sum(k[5]*k[6] == v[2] for k, v in group), "of", len(group),
                  "robust histogram", [sum(v[4] == i for k, v in group) for i in range(4)],
                  "raw errors", sum(v[5] for k, v in group),
                  "min margin", min(v[1] for k, v in group))


if __name__ == "__main__":
    first = simulate(1)
    final = simulate(2)
    change = max(abs(x-y) for k in first for x, y in zip(first[k], final[k]))
    print("largest change", change)
    assert change < 1e-5
    report(final)
    for central, name in ((True, "tests.csv"), (False, "controls.csv")):
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(COLUMNS)
            count = 0
            for key, values in final.items():
                if central and key[-2:] != (0, 0):
                    continue
                i, m, a, d, robust, raw = values
                out.writerow((*key, round(1e7*i), round(1e7*m), a, round(1e7*d), robust, raw))
                count += 1
            print(name, count)
