"""Independent intensity-space replay and complex-step sensitivity calculation."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"replay632.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("tay", SOURCE)
TAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(TAY)
W = math.sqrt(2)
SMALL = 1e-25


class Replay:
    def __init__(self, rate):
        self.rate = rate
        self.energy = 0.

    def evolve(self, x, p, duration, source=None):
        before = TAY.free(x, p)
        beam = None
        if source is not None:
            a = .01*source
            velocity = a*(1+16*a)
            beam = (a, 0., velocity)
            before += TAY.cost(a, velocity)+a*x*x
        x, p, field = TAY.advance(x, p, duration, self.rate, beam)
        after = TAY.free(x, p)
        if field is not None:
            i, _, v = field
            after += TAY.cost(i, v)+i*x*x
        self.energy = max(self.energy, abs(after-before))
        return x, p

    def case(self, code, j, sign):
        h = j/32
        scale = -50/h
        target_x = (8., 35/13, 12/13)[code]
        target_y = (8., math.sqrt(5547)/13, 59/13)[code]

        def trial(y, delay, variation=0):
            # Differentiate the delay with the exact free vector field at its endpoint.
            c, p = self.evolve(1., 0., h, y-sign)
            c, p = self.evolve(c, p, delay-h)
            if variation:
                c, p = c+1j*variation*p, p+1j*variation*c*(1-c*c)
            c, p = self.evolve(c, p, h, y)
            return scale*p, W*scale*(c-1)

        def partials(y, d):
            Y = trial(y+1j*SMALL, d)
            D = trial(y, d, SMALL)
            a, b, c, e = [v.imag/SMALL for v in (Y[0], D[0], Y[1], D[1])]
            det = a*e-b*c
            return e/det, -b/det, -c/det, a/det, det

        y = (target_x+sign+target_y**2/(target_x-sign))/2
        d = math.acos((target_x-y)/(y-sign))/W
        initial = (y, d)
        for _ in range(40):
            val = trial(y, d)
            r, t = val[0]-target_x, val[1]-target_y
            if math.hypot(r, t) < 3e-12:
                break
            a, b, c, e, _ = partials(y, d)
            dy, dd = a*r+b*t, c*r+e*t
            for i in range(28):
                f = .5**i
                py, pd = y-f*dy, d-f*dd
                if not (max(0, sign)+.003 < py < 50 and h+.003 < pd < 6):
                    continue
                u, v = trial(py, pd)
                if math.hypot(u-target_x, v-target_y) < math.hypot(r, t):
                    y, d = py, pd
                    break
            else:
                break
        xz, yz = trial(y, d)
        a, b, c, e, det = partials(y, d)
        inv = max(abs(a)+abs(b), abs(c)+abs(e))
        position = 1+yz/(W*scale)
        velocity = xz/scale
        energy = TAY.free(position, velocity)
        hit = int(math.hypot(xz-target_x, yz-target_y) < 1e-8)
        valid = hit*int(4 <= y <= 12 and d >= h)
        main = (*initial, y, d, xz, yz, det, inv, energy, hit, valid)
        shifts = [trial(y+i/10000, d+k/10000)
                  for i, k in [(0, -1), (0, 1), (-1, 0), (1, 0)]]
        changes = [math.hypot(xz-u, yz-v) for u, v in shifts]
        start = self.evolve(position, velocity, 3.)
        goal = self.evolve(1+target_y/(scale*W), target_x/scale, 3.)
        gap = abs(scale)*math.hypot(W*(start[0]-goal[0]), start[1]-goal[1])
        return main, (*changes, gap)


def read(file, columns):
    out = {}
    with (ROOT/file).open() as stream:
        reader = csv.reader(stream)
        header = ("code j s "+columns).split()
        assert next(reader) == header
        for row in reader:
            key = tuple(map(int, row[:3]))
            assert key not in out
            out[key] = tuple(int(x) if name in ("solved", "valid") else int(x)/10**12
                             for x, name in zip(row[3:], header[3:], strict=True))
    return out


def verify(details):
    trials = read("tests.csv", "initialY initialD Y d real imag determinant inverse "
                  "energy solved valid")
    moves = read("controls.csv", "early late low high future")
    keys = [k for k in product(range(3), (1, 2, 4, 8, 16), (-1, 0, 1))
            if k[0] < 2 or k[2] < 1]
    assert list(trials) == list(moves) == keys
    coarse, fine = Replay(8), Replay(16)
    error = (0.,)
    gap = (0.,)
    for k in keys:
        rows = (coarse.case(*k), fine.case(*k), (trials[k], moves[k]))
        for i, values in enumerate(zip(*rows, strict=True)):
            for j, (u, v, w) in enumerate(zip(*values, strict=True)):
                error = max(error, (abs(u-v), k, i, j))
                gap = max(gap, (abs(v-w), k, i, j))
    if details:
        print("Energy errors", coarse.energy, fine.energy)
        print("Refinement", error, "cross", gap)
        print("Flags", Counter(row[-2:] for row in trials.values()))
    assert max(error[0], gap[0]) < 1e-6
    assert max(coarse.energy, fine.energy) < 1e-8
    print("635 verified 40 shoots plus sensitivity and free propagation")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
