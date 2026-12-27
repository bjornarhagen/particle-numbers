"""Intensity and speed equations, advanced independently by Taylor series."""

import argparse
import csv
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ORDER = 15


def coeff(u, v, n):
    return sum(u[i]*v[n-i] for i in range(n+1))


def evaluate(series, step):
    result = 0.
    for x in reversed(series):
        result = result*step+x
    return result


def advance(x0, w0, seconds, rate, beam=None, link=1):
    steps = math.ceil(seconds*rate)
    dt = seconds/steps
    for _ in range(steps):
        x, w, mass, potential = [x0], [w0], [], []
        if beam is not None:
            i, j, speed = ([value] for value in beam)
            f = []
        for n in range(ORDER):
            mass.append(coeff(x, x, n))
            potential.append(float(n == 0)-mass[n])
            if beam is not None:
                potential[n] -= 2*link*i[n]
                f.append(float(n == 0)-16*i[n]-2*link*mass[n])
                i.append(j[n]/(n+1))
                j.append(2*(speed[n]+coeff(f, i, n))/(n+1))
                speed.append(coeff(f, j, n)/(n+1))
            x.append(w[n]/(n+1))
            w.append(coeff(potential, x, n)/(n+1))
        x0, w0 = evaluate(x, dt), evaluate(w, dt)
        if beam is not None:
            beam = tuple(evaluate(v, dt) for v in (i, j, speed))
    return x0, w0, beam


def free(x, w):
    return ((1-x)*(1+x)/2)**2+w**2/2


def cost(i, speed):
    return speed/2+((16*i-1)/8)**2


class Replay:
    def __init__(self, rate):
        self.rate = rate
        self.energy = self.angular = 0.

    def check(self, gap):
        self.energy = max(self.energy, abs(gap))

    def meet(self, x, w, h, amp, m, first):
        u = amp/100
        initial = 0. if m == 12 else (1+16*u)*u
        source = cost(u, initial)
        coupling = int(not (first and m == 1))
        on = coupling*x*x*u
        start = source+on+free(x, w)
        x, w, (i, j, v) = advance(x, w, h, self.rate, (u, 0., initial), coupling)
        off = -coupling*x*x*i
        end = cost(i, v)
        self.check(start+off-end-free(x, w))
        self.angular = max(self.angular, abs(i*v-j*j/4-u*initial))
        return x, w, (source, on, off, end), i-u

    @lru_cache(maxsize=None)
    def prepare(self, n, previous, m):
        h = n/32
        x, w, train, _ = self.meet(1., 0., h, previous, m, True)
        stored = free(x, w)
        delta = math.pi/math.sqrt(2)
        if m == 5:
            delta += delta
        if 6 <= m <= 9:
            delta += (-1, 1, -4, 4)[m-6]/16
        x, w, _ = advance(x, w, delta-h, self.rate)
        self.check(free(x, w)-stored)
        if m == 2:
            return 1., 0., (*train, stored), -free(x, w)
        return x, w, (*train, stored), 0.

    def finish(self, n, first, last, m):
        x, w, ledger, reset = self.prepare(n, first, m)
        jiggle = -1 if m == 10 else int(m == 11)
        h = n*(20+jiggle)/640
        x, w, probe, kick = self.meet(x, w, h, last, m, False)
        return x, w, (*ledger, *probe, free(x, w), kick), reset

    def run(self, key):
        n, y, s = key[-3:]
        m = key[0] if len(key) == 4 else 0
        first = {3: 16-y, 4: y-s+1}.get(m, y-s)
        x, w, ledger, reset = self.finish(n, first, y, m)
        h = n/32
        velocity = -16*w/n
        e = free(x, w)
        direction = 0 if abs(w) <= h/100 else (1 if w < 0 else -1)
        novelty = int(e > (h/100)**2)
        if m:
            xc, wc, _ = advance(x, w, 3., self.rate)
            later = free(xc, wc)
            self.check(later-e)
            return velocity, e/h**2, direction, novelty, reset, e, later
        mixed = sum((1 if train == fresh else -1)
                    *self.finish(n, train*first, fresh*y, 0)[1]
                    for train, fresh in product((0, 1), repeat=2))
        return ((x-1)/h**2, velocity, (w+.02*s*h)/h**3, mixed/h**3,
                e/h**2, direction, novelty, *ledger)


def table(file, names, keys):
    out = {}
    with (ROOT/file).open(newline="") as stream:
        reader = csv.reader(stream)
        labels = names.split()
        assert next(reader) == labels
        for key, row in zip(keys, reader, strict=True):
            vals = [int(x) for x in row]
            assert tuple(vals[:len(key)]) == key
            out[key] = tuple(x if h in {"direction", "change"} else x/10**12
                             for h, x in zip(labels[len(key):], vals[len(key):], strict=True))
    return out


def verify(details):
    main = table("tests.csv",
                 "j y s position velocity cubic mixed novel direction change train0 on1 "
                 "off1 train1 stored probe0 on2 off2 probe1 observer kick",
                 product([1, 2, 4, 8, 16], range(4, 13), [-1, 0, 1]))
    controls = table("controls.csv",
                     "code j y s velocity novel direction change reset observer later",
                     product(range(1, 13), [2, 4], range(4, 13), [-1, 0, 1]))
    grids = [Replay(8), Replay(16)]
    for rows in [main, controls]:
        changes = gap = (0.,)
        counts = Counter()
        for key, expected in rows.items():
            low, high = (solver.run(key) for solver in grids)
            for i, (a, b, wanted) in enumerate(zip(low, high, expected, strict=True)):
                changes = max(changes, (abs(a-b), key, i))
                gap = max(gap, (abs(b-wanted), key, i))
            idx = 5 if len(key) == 3 else 2
            counts[key[0], "direction"] += int(high[idx] == key[-1])
            counts[key[0], "novelty"] += int(high[idx+1] == abs(key[-1]))
        if details:
            print(len(rows), "refine", changes, "cross", gap, "correct", counts)
        assert max(changes[0], gap[0]) < 1e-7
    for grid in grids:
        if details:
            print(grid.rate, "energy and angular errors", grid.energy, grid.angular)
        assert max(grid.energy, grid.angular) < 1e-8
    print("632 verified", len(main), "comparisons and", len(controls), "controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
