"""Normalized retention controller and retrospective threshold sweeps."""

import csv
import math
from pathlib import Path
from random import Random


ROOT = Path(__file__).resolve().parent
GRID = (-2, -1, 0, 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 28, 32,
        36, 40, 48, 56, 64, 80, 128)
NOISE = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
RATES = ((1, 80), (1, 80), (2, 60), (1, 80))


def table(alias, folder):
    path = ROOT/alias
    if not path.exists():
        path = ROOT.parent/folder/"tests.csv"
    with path.open(newline="") as stream:
        data = csv.reader(stream)
        next(data)
        for row in data:
            j, y, d, *measurements = map(int, row)
            if j == 1:
                yield (y, d), measurements


def signals():
    boxes = dict(table("enclosure_table.csv", "659-enclosure"))
    cache = {}
    for key, (velocity, position, *_) in table("pointer_table.csv", "654-pointer"):
        left, right, low, high = boxes[key]
        assert left*100000 <= velocity <= right*100000
        assert low*100000 <= position <= high*100000
        d = key[1]
        assert abs(velocity/1e12-d) < .000651 and abs(position/1e12-d) < .001028
        cache[key] = 2*(velocity/1e12-d), math.cos(math.pi*(position/1e12))
    assert len(cache) == len(boxes) == 56
    return cache


def records(seed, arm, fast, law):
    rng = Random(seed)
    j = 64 if arm == 3 else 1
    for step in range(16384):
        switch = rng.randrange(8192)
        flip = rng.randrange(4000)
        if step:
            fast ^= switch < j
            law ^= flip < RATES[arm][fast]
        y = 431+100*rng.randrange(8)
        s = rng.randrange(3)-1
        ticket = rng.randrange(40)
        for q, tickets in enumerate(NOISE[law], -2):
            ticket -= tickets
            if ticket < 0:
                break
        yield step, law, fast, y, s-q


def trials(seed, arm, data):
    # For each state and cue bin accumulate the marginal benefit of
    # changing a decision for precisely the first l threshold values.
    counts = [[[0]*14 for _ in GRID] for _ in (0, 1)]
    baseline = [0, 0]
    groups = [0, 0]
    safe = matched = 0
    interventions = [0, 0]
    different = 0
    closest = 1.
    for speed in (0, 1):
        for initial in (0, 1):
            memory = [0.]*len(GRID)
            drive = [k/640 for k in GRID]
            u, v = 0., .026
            for n, law, fast, level, d in records(seed, arm, speed, initial):
                if n:
                    closest = min(closest, abs(v-.026))
                cue = v > .026
                groups[cue] += 1
                matched += cue != fast
                if law:
                    base, delta, low, high = 88, -20, 24, 4
                else:
                    base, delta, low, high = 52, 10, 6, 16
                baseline[cue] += base
                table = counts[cue]
                t = min(1., max(0., (v-.019)/.016))
                blend = t*t*(3-2*t)
                drive[0] = .05-.046875*(1-blend)
                drive[1] = .05 if fast else .003125
                drive[2] = .05-.046875*blend

                offsets = (data[level, -1][0], data[level, 0][0])
                x = data[level, d][1]
                old = memory[2]
                safe += 40
                if n:
                    interventions[0] += 40
                    interventions[1] += 40
                for pos, offset in enumerate(offsets):
                    diff = old+offset-.125
                    closest = min(closest, abs(abs(diff)-.02)/2)
                    if abs(diff) > .02:
                        safe += high if diff > 0 else low

                    if n:
                        before = first+offset-.125
                        after = second+offset-.125
                        closest = min(closest, abs(before)/2, abs(after)/2)
                        interventions[0] += high if before > 0 else low
                        interventions[1] += high if after > 0 else low
                        if (before > 0) != (after > 0):
                            different += (32, 32)[pos] if law else (23, 38)[pos]
                first = .95*old+.05*x
                second = .996875*old+.003125*x
                assert abs((second-first)/2-.046875*(old-x)/2) < 1e-9

                left, right = offsets
                for ix, m in enumerate(memory):
                    # A cut moves if i < 32*(m+offset). Reject near ties.
                    row = table[ix]
                    for raw in ((m+left)*32, (m+right)*32):
                        if raw < -1e-9:
                            continue
                        if raw > 12+1e-9:
                            row[13] += delta
                        else:
                            k = math.floor(raw)
                            gap = raw-k
                            if gap <= 64e-12 or gap >= 1-64e-12:
                                raise ArithmeticError((arm, seed, speed, initial, n, ix, raw))
                            if k >= 0:
                                row[k+1] += delta
                    memory[ix] = m+drive[ix]*(x-m)
                u = .99*u+.01*x
                v = .9995*v+.0005*u*u

    assert closest > 1e-12
    assert sum(groups) == 65536 and sum(baseline) == 70*65536
    rows = []
    for ix, k in enumerate(GRID):
        for i in range(13):
            total = [baseline[g]+sum(counts[g][ix][i+1:]) for g in (0, 1)]
            rows.append((arm, seed, k, i, *total))
    extra = (arm, seed, *groups, matched, safe, *interventions, different)
    return rows, extra


def main():
    data = signals()
    with (ROOT/"tests.csv").open("w", newline="") as a, (ROOT/"controls.csv").open("w", newline="") as b:
        out, checks = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        out.writerow("arm seed rule i low high".split())
        checks.writerow("arm seed first second matched safe probe_low probe_high differ".split())
        for arm in range(4):
            for seed in (range(671201, 671207) if arm else range(671101, 671105)):
                rows, extra = trials(seed, arm, data)
                out.writerows(rows)
                checks.writerow(extra)
                print("671", extra, flush=True)


if __name__ == "__main__":
    main()
