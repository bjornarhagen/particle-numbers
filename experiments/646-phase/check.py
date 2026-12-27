"""Independent intensity replay, recursive pulse predictions and sensitivity."""

import argparse
import csv
import importlib.util
import math
from collections import Counter
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FILE = ROOT/"replay639.py"
if not FILE.exists():
    FILE = ROOT.parent/"639-copy"/"check.py"
SPEC = importlib.util.spec_from_file_location("intensity", FILE)
REPLAY = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(REPLAY)
RATE = math.sqrt(2)
K = 64/31-1/32
S = 10**12


def approximation(h, u, v, x, y, z, flags):
    # P is the leading, uncorrected train, Q its corrected version.
    p = q = complex(x, 0)
    for offset, level in [(u, y), (v, z)]:
        turn = RATE*offset
        end = -complex(math.cos(turn), math.sin(turn))*p
        if flags & 1:
            turn += RATE*h*(end.real-p.real)/100
        if flags & 2:
            level_now = level*(1-RATE*h*end.imag/100)
        else:
            level_now = level
        p = end+level
        q = level_now-complex(math.cos(turn), math.sin(turn))*q
    return abs(q)


def location(data, extent, i):
    left, center, right = (data[a][i]**2 for a in (-extent, 0, extent))
    assert left+right > 2*center
    return extent*(left-right)/(2*(left+right-2*center))


def inspect(file, grids, details):
    controls = file == "controls.csv"
    timings = [(a, 0) for a in [-6, -3, 0, 3, 6]]
    if controls:
        timings = [(0, 0), (-190, 0), (190, 0), (-205, 0), (205, 0),
                   (0, -4000), (0, 4000), (-190, 4000), (190, -4000)]
    order = product([2**i for i in range(7)], [32, 37, 51, 64, 77, 91, 96],
                    range(-1, 2) if controls else [0], [0, 8, 12] if controls else [0], timings)
    peak = {}
    hits, errors = Counter(), Counter()
    refine = cross = 0.
    count = flips = 0
    closest = math.inf
    with (ROOT/file).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == "j y8 s M a b u R bare time area both answer E".split()
        for (j, y8, s, m, (a, b)), row in zip(order, table, strict=True):
            key = j, y8, s, m, a, b
            raw = tuple(map(int, row))
            assert len(raw) == 14 and raw[:6] == key
            h, y = j/512, y8/8
            u = (a/10000+.01*h*m*K) if controls else .01*h*y*a
            args = h, u, b/10000, y-s, y, y/32
            low, high = (solver.observation(*args) for solver in grids)
            assert low[4] == high[4] == raw[12]
            refine = max(refine, abs(low[1]-high[1]), abs(low[-1]-high[-1]))
            cross = max(cross, abs(raw[6]/S-u), abs(raw[7]/S-high[1]), abs(raw[-1]/S-high[-1]))
            closest = min(closest, abs(high[1]-.5), abs(high[1]-1))
            flips += REPLAY.energy_label(raw[-1]/S, h) != raw[12]
            for flags in range(4):
                predicted = approximation(*args, flags)
                cross = max(cross, abs(predicted-raw[8+flags]/S))
                errors[j, flags] = max(errors[j, flags], abs(predicted-high[1]))
            if not controls:
                peak.setdefault((j, y8), {})[a] = low[1], high[1], raw[7]/S, round(high[1]*S)/S
            hits[j, m] += high[4] == s
            count += 1
    if details:
        print(file, "refine cross closest rounded E flips", refine, cross, closest, flips)
        print("hits", sorted(hits.items()), "errors", sorted(errors.items()))
    assert count == (3969 if controls else 245)
    assert max(refine, cross) < 1e-7
    if peak:
        changes = [0., 0., 0.]
        for data, step in product(peak.values(), (3, 6)):
            a, b, c, d = [location(data, step, i) for i in range(4)]
            changes = [max(old, abs(v-b)) for old, v in zip(changes, [a, c, d], strict=True)]
        if details:
            print("location differences, Taylor refinement, stored vs Taylor, rounding", changes)


def verify(details):
    grids = REPLAY.Audit(8), REPLAY.Audit(16)
    inspect("tests.csv", grids, details)
    inspect("controls.csv", grids, details)
    for solver in grids:
        if details:
            print("rate energy angular", solver.rate, solver.energy, solver.angular)
        assert max(solver.energy, solver.angular) < 1e-8
    print("646 verified 245 minimum probes and 3969 timing controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
