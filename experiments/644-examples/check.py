"""Replay the example grid in reverse with a Taylor solver and harmonic arcs."""

import argparse
import csv
import importlib.util
import math
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT / "replay632.py"
if not PATH.exists():
    PATH = ROOT.parent / "632-contrast" / "check.py"
SPEC = importlib.util.spec_from_file_location("replay632", PATH)
REPLAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPLAY)
OMEGA = math.sqrt(2)
PERIOD = math.tau/OMEGA


def keys(controls):
    groups = ((m, 3) for m in range(1, 8)) if controls else [(0, 1), (0, 3), (0, 5)]
    for m, n in groups:
        for j, i, s, k in product((1, 4), range(4, 12), range(-1, 2), range(1 << n)):
            yield m, n, j, 100*i+23, s, k


def schedule(key):
    m, n, j, y100, s, k = key
    y = y100/100
    mu = {3: y+1, 4: y, 5: y-1}.get(m, y-s)
    bits = format(k, f"0{n}b")[::-1]
    noise = [1 if b == "1" else -1 for b in bits]
    h = j/32
    width = h/n
    period = PERIOD+.1*((m == 7)-(m == 6))
    for i, q in enumerate(noise):
        gap = period-width if i else 0.
        yield gap, width, mu+(noise[0] if m == 1 else q), False
    yield PERIOD/2-width, h, y, m == 2


def rotate(state, t, center=0.):
    x, p = state
    c, s = math.cos(OMEGA*t), math.sin(OMEGA*t)
    return center+(x-center)*c+p*s/OMEGA, p*c-OMEGA*(x-center)*s


def labels(scores, n):
    out = [0 if abs(d) <= .5 else (1 if d > 0 else -1) for d in scores]
    decision = 9
    if n == 1:
        for center, sign in zip(range(-2, 3), (-1, 0, -1, 0, 1)):
            if center-.5 < scores[-1] < center+.5:
                decision = sign
    return *out, decision


class Grid(REPLAY.Replay):
    @lru_cache(maxsize=None)
    def step(self, point, gap, length, level, reset):
        c, p = point
        if gap:
            start = REPLAY.free(c, p)
            c, p, _ = REPLAY.advance(c, p, gap, self.rate)
            self.check(REPLAY.free(c, p)-start)
        work = 0.
        if reset:
            work = -REPLAY.free(c, p)
            c, p = 1., 0.
        c, p, budget, _ = self.meet(c, p, length, level, 0, False)
        return (c, p), (*budget, work)

    def compute(self, key):
        n = key[1]
        linear = (0., 0.)
        nonlinear = (1., 0.)
        energy = [0.]*5
        total = 0.
        for i, entry in enumerate(schedule(key)):
            gap, length, level, reset = entry
            linear = (0., 0.) if reset else rotate(linear, gap)
            linear = rotate(linear, length, -level/100)
            nonlinear, ledger = self.step(nonlinear, *entry)
            for k, value in enumerate(ledger):
                energy[k] += value
            if i < n:
                total += level
            else:
                d = level-(0 if reset else total/n)
                scores = (d, -50*linear[1]/length, -50*nonlinear[1]/length)
        energy.append(REPLAY.free(*nonlinear))
        self.check(balance(energy))
        return *scores, *labels(scores, n), *energy


def balance(ledger):
    initial, on, off, released, reset, final = ledger
    return initial+on+off+reset-released-final


def load(controls):
    fields = ("m n j y s word arithmetic linear wave arithmeticLabel linearLabel "
              "waveLabel oracle source on off departing reset final").split()
    name = "controls.csv" if controls else "tests.csv"
    data = {}
    with (ROOT/name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == fields
        for key, row in zip(keys(controls), rows, strict=True):
            assert len(row) == len(fields)
            assert tuple(map(int, row[:6])) == key
            result = tuple(int(z) if 9 <= i <= 12 else int(z)/1e12
                           for i, z in enumerate(row[6:], 6))
            assert labels(result[:3], key[1]) == result[3:7]
            assert abs(balance(result[7:])) < 1e-8
            data[key] = result
    return data


def compare(a, b):
    assert all(a[key][3:7] == b[key][3:7] for key in a)
    scores, energies = (max(abs(a[key][i]-b[key][i]) for key in a for i in columns)
                        for columns in (range(3), range(7, 13)))
    assert scores < 1e-7 and energies < 1e-8
    return scores, energies


def report(rows):
    for group in sorted(set(key[:3] for key in rows)):
        pairs = [(k, v) for k, v in rows.items() if k[:3] == group]
        hits = [sum(v[i] == k[4] for k, v in pairs) for i in range(3, 7)]
        robust = [sum(v[i+3] == k[4] and abs(abs(v[i])-.5) > .05
                      for k, v in pairs) for i in range(3)]
        interior = [v[5] == k[4] for k, v in pairs if 523 <= k[3]-100*k[4] <= 1023]
        print(group, len(pairs), "hits", hits, "robust", robust,
              "interior wave", sum(interior), "/", len(interior),
              "wave vs linear decisions", sum(v[4] != v[5] for _, v in pairs),
              "wave vs arithmetic", sum(v[3] != v[5] for _, v in pairs))


def verify(details):
    solvers = Grid(8), Grid(16)
    for controls in (False, True):
        saved = load(controls)
        low, high = ({key: solver.compute(key) for key in reversed(saved)}
                     for solver in solvers)
        for (m, n, j, y, s, word), row in saved.items():
            if 2 <= m <= 5:
                assert row[:6] == saved[m, n, j, y, 0, word][:6]
        print(len(saved), "refinement", compare(low, high), "replay", compare(high, saved))
        if details:
            report(saved)
    worst = max(max(solver.energy, solver.angular) for solver in solvers)
    assert worst < 1e-8
    print("644 verified 2016 cases and 2688 controls, worst balance", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
