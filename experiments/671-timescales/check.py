"""Replay with explicit thresholds, joint law groups and direct fresh ticket counts."""

import argparse
from bisect import bisect_left
import csv
import math
from pathlib import Path
import random


HERE = Path(__file__).resolve().parent
NOISE = ((6, 16, 1), (24, 4, 4))
FIXED = (*range(1, 7), 8, 10, 12, *range(16, 41, 4), 48, 56, 64, 80, 128)
RULES = (-2, -1, 0, *FIXED)
MASSES = [[q for q in range(-2, 3) for _ in range(row[abs(q)])] for row in NOISE]


def data(alias, folder):
    source = HERE/alias
    if not source.exists():
        source = HERE.parent/folder/"tests.csv"
    with source.open(newline="") as stream:
        return {(int(r["y"]), int(r["d"])): r for r in csv.DictReader(stream) if r["j"] == "1"}


def signals():
    raw = data("pointer_table.csv", "654-pointer")
    proof = data("enclosure_table.csv", "659-enclosure")
    cuts, drives = {}, {}
    for pos in range(8):
        level = 431+pos*100
        for d in range(-3, 4):
            key = level, d
            for coord in ("W", "D"):
                center = int(proof[key][coord+"lo"])+1
                assert center == int(proof[key][coord+"hi"])-1
                assert abs(int(raw[key][coord])-100000*center) < 100000
            offset = (int(raw[key]["W"])-d*10**12)*1e-12
            drives[pos, d] = (-1)**d*math.cos(math.pi*offset)
            D = int(raw[key]["D"])*1e-12
            assert abs(D-d) < .000651
            if d in (-1, 0):
                cuts[pos, d] = tuple(2*(d-D)+i/32 for i in range(13))
    return cuts, drives


def sample(seed):
    rng = random.Random(seed)

    def take(size):
        while True:
            draw = rng.getrandbits(size.bit_length())
            if draw < size:
                return draw

    return [(take(8192), take(4000), take(8), take(3)-1, take(40)) for _ in range(16384)]


def votes(law):
    table = [[0]*3 for _ in range(7)]
    for q in MASSES[law]:
        for label in (-1, 0, 1):
            table[label-q+3][label+1] += 1
    still = sum(table[d+3][2 if d > 0 else 0] for d in (-3, -2, 1, 2, 3))
    assert still == 40
    moving = []
    for d in (-1, 0):
        row = table[d+3]
        moving.append((row[d+1], row[d+2], sum(row)))
    assert moving[0][:2] == moving[1][:2]
    return moving


VOTES = [votes(regime) for regime in (0, 1)]


def replay(arm, seed, cuts, drives):
    draws = sample(seed)
    hold = 64 if arm == 3 else 1
    speed = (2, 60) if arm == 2 else (1, 80)
    # For each rule and group count how many cut values lie to the left
    # of m, recording votes at d=-1 and d=0 separately from the others.
    bins = [[[0]*14 for _ in RULES] for _ in range(4)]
    sizes = [0]*4
    true_rate = secure = different = 0
    probes = [0, 0]
    for path in range(4):
        law, rate = divmod(path, 2)
        u, v = 0., 13/500
        state = [0.]*24
        gain = [0.]*3+[1-k/640 for k in FIXED]
        for step, (a, b, pos, label, draw) in enumerate(draws):
            if step > 0:
                if a < hold:
                    rate ^= 1
                if b < speed[rate]:
                    law ^= 1
            slot = 2*int(v > 13/500)+law
            x = drives[pos, label-MASSES[law][draw]]
            counts = bins[slot]
            sizes[slot] += 1
            true_rate += (1-rate == slot//2)
            x1 = cuts[pos, -1]
            x2 = cuts[pos, 0]

            secure += 40
            if step > 0:
                probes[0] += 40
                probes[1] += 40
            for thresholds, (low, high, mass) in zip((x1, x2), VOTES[law]):
                limit = thresholds[4]
                if state[2] > limit+.02:
                    secure += high
                if state[2] < limit-.02:
                    secure += low
                if step > 0:
                    probes[0] += high if left > limit else low
                    probes[1] += high if right > limit else low
                    different += mass*((left > limit) != (right > limit))
            left = state[2]+(x-state[2])/20
            right = state[2]+(x-state[2])/320

            # Center the cubic at .027 for an independent expansion.
            z = min(1., max(-1., 125*v-3.375))
            deviation = (3/256)*z*(3-z*z)
            gain[0] = 623/640-deviation
            gain[1] = 19/20 if rate else 319/320
            gain[2] = 623/640+deviation
            for i, retention in enumerate(gain):
                m = state[i]
                hist = counts[i]
                hist[bisect_left(x1, m)] += 1
                hist[bisect_left(x2, m)] += 1
                state[i] = retention*m+(1-retention)*x
            u = (99*u+x)/100
            v = (1999*v+u*u)/2000

    result = {}
    for i, k in enumerate(RULES):
        for cut in range(13):
            totals = [0, 0]
            for slot, n in enumerate(sizes):
                low, high, _ = VOTES[slot % 2][0]
                dist = bins[slot][i]
                assert sum(dist) == 2*n
                totals[slot//2] += 40*n+low*sum(dist[:cut+1])+high*sum(dist[cut+1:])
            result[k, cut] = totals
    control = [arm, seed, sum(sizes[:2]), sum(sizes[2:]), true_rate, secure, *probes, different]
    return result, control


def verify(details):
    cuts, drives = signals()
    nrows = 0
    with (HERE/"tests.csv").open(newline="") as one, (HERE/"controls.csv").open(newline="") as two:
        rows, controls = csv.reader(one), csv.reader(two)
        assert next(rows) == "arm seed rule i low high".split()
        assert next(controls) == "arm seed first second matched safe probe_low probe_high differ".split()
        for arm in range(4):
            for index in range(6 if arm else 4):
                seed = (671201 if arm else 671101)+index
                found, extra = replay(arm, seed, cuts, drives)
                assert extra == list(map(int, next(controls))), extra
                for (rule, threshold), scores in sorted(found.items()):
                    expected = [arm, seed, rule, threshold, *scores]
                    saved = list(map(int, next(rows)))
                    assert expected == saved, (expected, saved)
                    nrows += 1
                if details:
                    print(arm, seed, "adaptive", sum(found[0, 4]), flush=True)
        assert next(rows, None) is None and next(controls, None) is None
    assert nrows == 6864
    print("671 verified 6864 threshold rows and 22 intervention totals")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
