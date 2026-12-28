"""Train once on the slow-dwell calibration arm, then replay all six rules."""

import csv
import random
from collections import Counter
from decimal import Decimal, localcontext
from itertools import product
from math import ceil
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ARMS = ((2, 200, 667101), (2, 200, 667201), (5, 150, 667201),
        (10, 300, 667201), (2, 200, 669301))
KS = (*range(1, 33), 40, 48, 64, 80, 96, 128, 160)
Q = ([-2]+[-1]*16+[0]*6+[1]*16+[2], [-2]*4+[-1]*4+[0]*24+[1]*4+[2]*4)
NEAR = Counter()


def sensitive_cue(trace, n):
    # Check both comparisons at two precisions if close to either boundary.
    answers = []
    for prec in (60, 120):
        with localcontext() as ctx:
            ctx.prec = prec
            v = Decimal(".04")
            u = m = Decimal(0)
            for _, x, *_ in trace[:n]:
                f = min(Decimal(1), max(Decimal(0), (v-Decimal(".03"))*50))
                a = Decimal(".8")+Decimal(".1875")*f*f*(3-2*f)
                m = a*m+Decimal(x)/80
                u = (19*u+x)/20
                v = (499*v+u*u)/500
            gaps = v-Decimal(".04"), m-Decimal(".125")
            assert min(map(abs, gaps)) > Decimal("1e-40"), (n, gaps)
            answers.append(tuple(g > 0 for g in gaps))
    assert answers[0] == answers[1]
    return answers[0]


def paths(arm, j, seed):
    rates = ARMS[arm][:2]
    rng = random.Random(seed)
    draws = [tuple(rng.randrange(i) for i in (2048, 1000, 8, 3, 40))
             for _ in range(4096)]
    for law, fast in product((0, 1), repeat=2):
        trace = []
        u = m = 0.
        v = .040
        for n, (rate_draw, law_draw, _, label, quantile) in enumerate(draws):
            if n:
                fast ^= rate_draw < j
                law ^= law_draw < rates[fast]
            d = label-1-Q[law][quantile]
            x = 1 if d % 2 == 0 else -1
            cue, active = v > .040, m > .125
            if n and min(abs(v-.040), abs(m-.125)) <= 1e-12:
                NEAR["adaptive"] += 1
                fixed = sensitive_cue(trace, n)
                NEAR["adaptive changes"] += fixed != (cue, active)
                cue, active = fixed
            trace.append((law, x, cue, active))
            f = max(0., min(1., (v-.030)/.020))
            m = (.8+.1875*f*f*(3-2*f))*m+.0125*x
            u = .95*u+.05*x
            v = .998*v+.002*u*u
        yield trace


def ranks(trace, k):
    # Number of finite thresholds strictly below the pre-query z.
    c = 1-k/320
    z = 0.
    for n, (_, x, *_) in enumerate(trace):
        y = 128*z
        rank = 0 if y <= 0 else 65 if y > 64 else ceil(y)
        if n and -1e-9 < y < 64+1e-9 and abs(y-round(y)) <= 128e-12:
            num, den = 0, 1
            for _, old, *_ in trace[:n]:
                num = (320-k)*num+k*old*den
                den *= 320
            exact = max(0, min(65, -((-128*num)//den)))
            NEAR["fixed"] += 1
            NEAR["exact ties"] += (128*num) % den == 0
            NEAR["rank changes"] += exact != rank
            rank = exact
        yield rank
        z = c*z+(1-c)*x


def expected(a, b, on_a, on_b):
    return 52*a+88*b+20*on_a-40*on_b


def calibrate():
    hist = {k: [[[0]*66 for _ in range(2)] for _ in range(2)] for k in KS}
    for seed in range(667101, 667117):
        for trace in paths(0, 1, seed):
            for k, bins in hist.items():
                for (law, _, cue, _), rank in zip(trace, ranks(trace, k), strict=True):
                    bins[cue][law][rank] += 1
    records = []
    fixed, split = [], []
    for k, bins in hist.items():
        scores = [[], []]
        for cue, (left, right) in enumerate(bins):
            a, b = sum(left), sum(right)
            for t in range(66):
                on_a, on_b = sum(left[t+1:]), sum(right[t+1:])
                val = expected(a, b, on_a, on_b)
                scores[cue].append(val)
                records.append((k, cue, t, a, b, on_a, on_b, val))
        assert sum(sum(h) for group in bins for h in group) == 16*16384
        for t in range(66):
            fixed.append((-(scores[0][t]+scores[1][t]), k, t, t))
        split.append((-sum(map(max, scores)), k, *(row.index(max(row)) for row in scores)))
    return records, min(fixed), min(split)


def test(arm, j, seed, fixed, split):
    settings = {0: (-1, -1, -1), 7: (-1, -1, -1), 11: (4, 65, 16),
                204: (4, 16, 16), 900: fixed, 901: split}
    calls = {rule: [0, 0] for rule in settings}
    counts = [0, 0]
    for trace in paths(arm, j, seed):
        readers = {k: list(ranks(trace, k)) for k in sorted({4, fixed[0], split[0]})}
        for i, (law, _, cue, active) in enumerate(trace):
            counts[law] += 1
            calls[7][law] += active
            for rule in (11, 204, 900, 901):
                k, t0, t1 = settings[rule]
                calls[rule][law] += readers[k][i] > (t1 if cue else t0)
    assert counts == [8192, 8192]
    for rule, params in settings.items():
        score = expected(*counts, *calls[rule])
        yield arm, j, seed, rule, *params, sum(counts), *calls[rule], score


def save(filename, header, rows):
    with (ROOT/filename).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    controls, fixed, split = calibrate()
    print("669 calibration", fixed, split, dict(NEAR), flush=True)
    NEAR.clear()
    rows = []
    for arm, (_, _, start) in enumerate(ARMS):
        for j in (1, 16):
            for seed in range(start, start+16):
                rows.extend(test(arm, j, seed, fixed[1:], split[1:]))
    assert len(rows) == 960 and len(controls) == 5148
    for rule, choice in ((900, fixed), (901, split)):
        assert sum(r[-1] for r in rows if r[:2] == (0, 1) and r[3] == rule) == -choice[0]
    save("controls.csv", "k cue t casesA casesB onA onB expected", controls)
    save("tests.csv", "arm j seed rule k t0 t1 cases onA onB expected", rows)
    print("669 test boundaries", dict(NEAR))


if __name__ == "__main__":
    main()
