"""Reverse-order replay from real source invariants and exact oscillator flows."""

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
W = math.sqrt(2)
T = math.pi/W
A = 5.5+6*math.cos(.2*W)
B = 6+6.5*math.cos(.2*W)
MODELS = ("impulse", "linear", "wave")
READERS = ("D", "B", "F", "R")


def inputs(key):
    mode, j, k, y100, sign = key
    level = y100/100
    x = {3: level+1, 4: level, 5: level-1}.get(mode, level-sign)
    h = j/96
    d, e = T, T
    if 1 <= k <= 6:
        d += (-1)**k*(35, 54, 59)[(k-1)//2]/100
    if k in (7, 8):
        e += (-1)**k*3/100
    if k == 9:
        d = 2*T
    return h, (0, d-h, e-h), (x, level, 12.), mode == 1, mode == 2


def turn(point, duration, center=0.):
    x, p = point
    x -= center
    c = math.cos(W*duration)
    s = math.sin(W*duration)
    return center+x*c+p*s/W, p*c-W*x*s


def oscillator(h, gaps, levels, block, clear, impulse):
    point = 0., 0.
    states = []
    for i, (duration, level) in enumerate(zip(gaps, levels, strict=True)):
        point = turn(point, duration)
        if clear and i == 1:
            point = 0., 0.
        z = level/100 if i or not block else 0.
        if impulse:
            x, p = turn(point, h)
            point = x, p-2*z*h
        else:
            point = turn(point, h, -z)
        states.append(point)
    return states


class Nonlinear(REPLAY.Replay):
    @lru_cache(maxsize=None)
    def flow(self, h, x, p, seconds, level, block, clear):
        u, q, _ = REPLAY.advance(x, p, seconds, self.rate) if seconds else (x, p, None)
        self.check(REPLAY.free(u, q)-REPLAY.free(x, p))
        if clear:
            u, q = 1., 0.
        return self.meet(u, q, h, level, int(block), True)[:2]

    def states(self, h, gaps, levels, block, clear):
        point = 1., 0.
        result = []
        for i, (seconds, level) in enumerate(zip(gaps, levels, strict=True)):
            point = self.flow(h, *point, seconds, level, block and i == 0, clear and i == 1)
            result.append((point[0]-1, point[1]))
        return result


def measure(points, h, nonlinear):
    (_, (x, p), _) = points
    denom = h/50

    def radius(point):
        u, speed = point
        corrected = u*(1+u/2) if nonlinear else u
        return math.hypot(speed, W*corrected)/denom

    return (-p/denom, radius(points[1]),
            math.hypot(p+12*denom, W*x)/denom, radius(points[2]))


def labels(scores):
    d, b, f, r = scores

    def middle(v):
        return 1 if v < A else -1 if v > B else 0
    return (0 if abs(d) <= .5 else (1 if d > 0 else -1),
            int(b*b > .5), middle(f), middle(r))


def encode(values):
    return sum((v+extra)*weight for v, extra, weight in
               zip(labels(values), (1, 0, 1, 1), (1000, 100, 10, 1), strict=True))


def record(v):
    return (*v, encode(v))


def load(name):
    controls = name == "controls.csv"
    conditions = (range(1, 6), (2, 8, 32), (0, 1, 2)) if controls else (
        (0,), [2**n for n in range(6)], range(10))
    keys = product(*conditions, [n*100+17 for n in range(4, 12)], range(-1, 2))
    result = {}
    with (ROOT / name).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == ["m", "j", "k", "y", "s"]+[
            prefix+ending for prefix in MODELS for ending in (*READERS, "Code")]
        for key, row in zip(keys, rows, strict=True):
            assert tuple(map(int, row[:5])) == key
            assert len(row) == 20
            scores = tuple(int(v) if i % 5 == 4 else int(v)/1e12
                           for i, v in enumerate(row[5:]))
            for i in (0, 5, 10):
                assert encode(scores[i:i+4]) == scores[i+4]
            result[key] = scores
    return result


def report(rows):
    def counts(title, items):
        values = [0]*12
        robust = [0]*12
        for key in items:
            case = rows[key]
            s = key[-1]
            for i in range(3):
                data = case[5*i:5*i+4]
                margin = (abs(abs(data[0])-.5), abs(data[1]-1/W),
                          *(min(abs(v-A), abs(v-B)) for v in data[2:]))
                for l, (wanted, given) in enumerate(zip((s, abs(s), s, s), labels(data))):
                    values[4*i+l] += wanted == given
                    robust[4*i+l] += wanted == given and margin[l] > .05
        print(title, len(items), values, "robust", robust)

    if next(iter(rows))[0]:
        for code in (1, 2, 3):
            counts("controls "+str(code), [key for key in rows if min(key[0], 3) == code])
        return
    for k in range(10):
        counts("clock "+str(k), [key for key in rows if key[2] == k])
    for j in (1, 2, 4, 8, 16, 32):
        counts("nominal "+str(j), [key for key in rows if key[1:3] == (j, 0)])
    for i, name in enumerate(READERS):
        table = [0]*4
        for key, row in rows.items():
            a, b = labels(row[5:9])[i], labels(row[10:14])[i]
            s = abs(key[-1]) if i == 1 else key[-1]
            table[int(a == s)*2+int(b == s)] += 1
        print(name, "accuracy table", table, "disagreements",
              sum(labels(v[5:9])[i] != labels(v[10:14])[i] for v in rows.values()),
              "largest difference", max((abs(row[5+i]-row[10+i]), key)
                                        for key, row in rows.items()))


def verify(details):
    methods = [Nonlinear(8), Nonlinear(16)]
    for name in ("tests.csv", "controls.csv"):
        rows = load(name)
        gap, refinement = (0.,), (0.,)
        for key in reversed(rows):
            args = inputs(key)
            h = args[0]
            direct = [record(measure(oscillator(*args, impulse), h, False))
                      for impulse in (True, False)]
            coarse, fine = (record(measure(method.states(*args), h, True))
                            for method in methods)
            expected = (*direct[0], *direct[1], *fine)
            saved = rows[key]
            gap = max(gap, *( (abs(x-y), key, i)
                              for i, (x, y) in enumerate(zip(expected, saved, strict=True))))
            refinement = max(refinement, *( (abs(x-y), key, i)
                                            for i, (x, y) in enumerate(zip(coarse, fine))))
            if key[0] == 2:
                assert saved == rows[1, *key[1:]]
            if key[0]:
                assert saved == rows[*key[:-1], 0]
        if details:
            report(rows)
        print(name, "refinement", refinement, "gap", gap)
        assert max(refinement[0], gap[0]) < 1e-7
    worst = max(max(m.energy, m.angular) for m in methods)
    assert worst < 1e-8
    print("638 verified 1440 held-out and 1080 controls, worst balance error", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
