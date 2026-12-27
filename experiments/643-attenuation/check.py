"""Replay split-wave references in I, I', and |b'|²."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay632.py"
if not FILE.exists():
    FILE = ROOT.parent/"632-contrast"/"check.py"
SPEC = importlib.util.spec_from_file_location("replay", FILE)
M = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(M)


def initial(level):
    i = level/100
    return i, 0., i+16*i*i


def cost(beam):
    if beam is None:
        return 0.
    return M.cost(beam[0], beam[2])


def invariant(beam):
    if beam is None:
        return 0.
    i, j, k = beam
    return i*k-j*j/4


def answer(energy, h):
    limit = (.01*h)**2
    if energy == limit/2 or energy == 2*limit:
        return 2
    if energy > 2*limit:
        return -1
    return int(energy > limit/2)


class Replay(M.Replay):
    @lru_cache(maxsize=None)
    def step(self, c, p, beam, duration, link):
        x, w, outgoing = M.advance(c, p, duration, self.rate, beam, link)
        on = c*c*beam[0] if link else 0.
        off = -x*x*outgoing[0] if link else 0.
        self.check(M.free(c, p)+cost(beam)+on+off-cost(outgoing)-M.free(x, w))
        self.angular = max(self.angular, abs(invariant(beam)-invariant(outgoing)))
        return x, w, outgoing, (cost(beam), on, off, cost(outgoing))

    def attenuate(self, beam, n):
        keep = tuple(q/n for q in beam)
        lost = tuple(q-k for q, k in zip(beam, keep, strict=True))
        delta = cost(keep)+cost(lost)-cost(beam)-1/64
        self.check(delta+8*keep[0]*lost[0])
        self.angular = max(self.angular, abs(invariant(beam)/n**2-invariant(keep)))
        return keep, delta, cost(lost)

    def trial(self, key):
        j, u, v, y8, sign, mode = key
        y, h = y8/8, j/512
        gap = math.pi/math.sqrt(2)-h
        c, p, _, _ = self.step(1., 0., initial(y-sign), h, 1)
        c, p, _, _ = self.step(c, p, None, gap+u/100, 0)
        c, p, out, _ = self.step(c, p, initial(y), h, 1)
        c, p, _, _ = self.step(c, p, None, gap+v/100, 0)

        def flight(beam):
            return self.step(1., 0., beam, gap+v/100, 0)[2]

        if mode:
            extra = 1/64
            if mode == 1:
                out = initial(y)
                extra += cost(out)
            if mode in (3, 5, 6):
                out = flight(out)
            b, work, dump = self.attenuate(out, [0, 32, 32, 32, 32, 64, 48][mode])
            if mode == 4:
                b = flight(b)
        else:
            b = initial(y/32)
            extra, work, dump = cost(b), 0., 0.
        c, p, _, ledger = self.step(c, p, b, h, 1)
        e = M.free(c, p)
        return (*b, 100*math.sqrt(e/2)/h, answer(e, h), extra, work, dump, *ledger, e)


def verify(details):
    grids = Replay(8), Replay(16)
    rows = {}
    for file in ["tests.csv", "controls.csv"]:
        controls = file.startswith("controls")
        durations = [1, 8, 64] if controls else [1, 2, 4, 8, 32, 64, 128, 256]
        pairs = [(-2, 0), (2, 0), (0, -40), (0, 40), (-2, 40), (2, -40)]
        order = product(durations, pairs if controls else [(0, 0)],
                        [32, 39, 46, 53, 64, 75, 82, 89, 96], range(-1, 2), range(7))
        refine = cross = 0.
        closest = math.inf
        scores = Counter()
        flips = count = 0
        with (ROOT/file).open(newline="") as stream:
            table = csv.reader(stream)
            assert next(table) == ("j u100 v100 y8 s mode I J K R answer supplied split "
                                   "discard source on off outgoing E").split()
            for (j, (u, v), y, s, m), row in zip(order, table, strict=True):
                key = j, u, v, y, s, m
                nums = tuple(map(int, row))
                assert nums[:6] == key and key not in rows
                stored = tuple(t if i == 4 else t/10**12 for i, t in enumerate(nums[6:]))
                a, b = (solver.trial(key) for solver in grids)
                for low, high, expected in zip(a, b, stored, strict=True):
                    refine = max(refine, abs(low-high))
                    cross = max(cross, abs(high-expected))
                assert a[4] == b[4] == stored[4]
                closest = min(closest, abs(b[3]-.5), abs(b[3]-1))
                scores[j, m] += b[4] == s
                flips += answer(stored[-1], j/512) != b[4]
                count += 1
                rows[key] = stored
        assert count == (3402 if controls else 1512) and max(refine, cross) < 1e-7
        if details:
            print(file, "refine cross closest rounded E flips", refine, cross, closest, flips)
            print("hits", sorted(scores.items()))
    for solver in grids:
        if details:
            print("rate energy angular", solver.rate, solver.energy, solver.angular)
        assert max(solver.energy, solver.angular) < 1e-8
    print("643 verified", len(rows), "split and fresh source comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
