"""Replay by path, signed likelihood differences, separate memories and bit masks."""

import argparse
import csv
import random
from collections import Counter
from itertools import product
from pathlib import Path

BASE = Path(__file__).resolve().parent
HAZARDS = ((.002, .20), (.002, .20), (.005, .15), (.01, .30))
WEIGHT = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
GRID = sorted(set(range(4, 33)) | {64})
CANDIDATES = [(k, (320-k)/320) for k in GRID]
RULES = list(range(12))+[100*g+k for g, k in product((1, 2, 3), GRID)]
TRACE = [r for r in RULES if r < 12 or r % 100 in (4, 16)]
LENGTH = 4096
ALL = (1 << LENGTH)-1


def answer(d, high):
    score = 16*d+7+2*high
    return -1 if score < -8 else 1 if score > 8 else 0


def data():
    emission = []
    rewards = []
    for row in WEIGHT:
        counts = Counter()
        totals = [0, 0]
        for label in (-1, 0, 1):
            for noise, w in enumerate(row, -2):
                d = label-noise
                counts[d % 2] += w
                counts[d+10] += w
                for action in (0, 1):
                    totals[action] += w*int(answer(d, action) == label)
        emission.append(counts)
        rewards.append(totals)
    ratio = {key: (value-emission[1][key])/(value+emission[1][key])
             for key, value in emission[0].items()}
    return ratio, rewards


EVIDENCE, REWARD = data()


def bounded(rng, size):
    while True:
        value = rng.getrandbits(size.bit_length())
        if value < size:
            return value


def stream(seed):
    rng = random.Random(seed)
    for _ in range(LENGTH):
        yield tuple(bounded(rng, n) for n in (2048, 1000, 8, 3, 40))


def difference(label, index, source):
    for q, weight in enumerate(WEIGHT[source], -2):
        index -= weight
        if index < 0:
            return label-q
    raise AssertionError


class Beliefs:
    """S,F masses and their signed excess of law A over B, before the next d."""
    def __init__(self, arm, j):
        self.p, self.a, self.b = .5, 0., 0.
        self.decays = tuple(1-2*h for h in HAZARDS[arm])
        self.swap = j/2048

    def take(self, factor):
        p, a, b = self.p, self.a, self.b
        high = a+b > 1/3
        q = 1-p
        norm = 1+factor*(a+b)
        x, y = a+factor*p, b+factor*q
        u, v = p+factor*a, q+factor*b
        self.p = (u+self.swap*(v-u))/norm
        self.a = self.decays[0]*(x+self.swap*(y-x))/norm
        self.b = self.decays[1]*(y+self.swap*(x-y))/norm
        return high


def retention(y):
    if y <= .03:
        return .8
    if y >= .05:
        return .9875
    z = 50*y-2
    return .89375+z*(.28125-.375*z*z)


def replay(draws, arm, j, law, fast):
    active = dict.fromkeys(RULES, 0)
    groups = [0]*12
    low_ok = high_ok = in_b = slow_calls = 0
    parity, assume, full = Beliefs(arm, j), Beliefs(0, j), Beliefs(arm, j)
    excess = 0.
    last = -1
    mode = 0
    m = reverse = told = normalized = u = 0.
    v = .04
    fixed = [0.]*65
    normal = [0.]*65
    for t, (event, switch, level, label, quantile) in enumerate(draws):
        if t > 0 and event < j:
            fast = 1-fast
            last = t
        hazard = HAZARDS[arm][fast]
        if t > 0 and switch < round(1000*hazard):
            law = 1-law
        dt = t-last
        age = (0 if last == -1 else 1 if dt < 32 else 2 if dt < 128 else
               3 if dt < 512 else 4 if dt < 1024 else 5)
        mark = 1 << t
        groups[fast*6+age] |= mark
        s = label-1
        d = difference(s, quantile, law)
        x = 1-2*(d % 2)
        if answer(d, False) == s:
            low_ok |= mark
        if answer(d, True) == s:
            high_ok |= mark
        if law == 1:
            in_b |= mark
        if v > .04:
            slow_calls |= mark
        excess *= 1-2*hazard
        factor = EVIDENCE[d % 2]
        actions = (False, not law, parity.take(factor), assume.take(factor),
                   full.take(EVIDENCE[d+10]), excess > 1/3, mode == 7, m > .125,
                   reverse > .125, told > .125, normalized > .125,
                   fixed[4] > .125 and v > .04)
        for rule, yes in enumerate(actions):
            if yes:
                active[rule] |= mark
        excess = (excess+factor)/(1+excess*factor)
        mode = ((mode << 1) | int(d % 2 == 0)) & 7
        keep = retention(v)
        back = retention(.08-v)
        amp = .0125/(1-keep)
        impulse = x/80
        for k, decay in CANDIDATES:
            f, n = fixed[k], normal[k]
            if f > .125:
                active[100+k] |= mark
            if n > .125:
                active[200+k] |= mark
            if amp*n > .125:
                active[300+k] |= mark
            fixed[k] = f*decay+impulse
            normal[k] = x+decay*(n-x)
        m = keep*m+impulse
        reverse = back*reverse+impulse
        told = (.9875 if not fast else .8)*told+impulse
        normalized = x+keep*(normalized-x)
        u += (x-u)/20
        v += (u*u-v)/500
    assert sum(groups) == ALL
    return active, groups, low_ok, high_ok, in_b, slow_calls


def add(rows, keys, mask, run):
    active, _, low, high, b, slow = run
    aa, bb = mask & ~b, mask & b
    for r in keys:
        action = active[r]
        good = mask & ((~action & low) | (action & high))
        mass = 0
        for subset, weights in zip((aa, bb), REWARD):
            mass += weights[0]*(subset & ~action).bit_count()+weights[1]*(subset & action).bit_count()
        row = rows[r]
        row[0] += mask.bit_count()
        row[1] += (aa & action).bit_count()
        row[2] += (bb & action).bit_count()
        row[3] += good.bit_count()
        row[4] += mass
        row[5] += (slow & mask).bit_count()


def compare(details, primary, control):
    assert next(primary) == "arm j seed rule cases onA onB hits expected".split()
    assert next(control) == "arm j fast age rule cases onA onB hits expected slowCalls".split()
    for arm, j in product(range(4), (1, 16)):
        first = 667201 if arm else 667101
        groups = [{r: [0]*6 for r in TRACE} for _ in range(12)]
        results = Counter()
        for seed in range(first, first+16):
            draws = tuple(stream(seed))
            totals = {r: [0]*6 for r in RULES}
            for law, rate in product((0, 1), repeat=2):
                run = replay(draws, arm, j, law, rate)
                add(totals, RULES, ALL, run)
                for table, group in zip(groups, run[1]):
                    if group:
                        add(table, TRACE, group, run)
            for r, values in totals.items():
                row = tuple(map(int, next(primary)))
                assert row == (arm, j, seed, r, *values[:5]), (row, values)
                results[r] += values[4]
            assert totals[104] == totals[204]
            if arm <= 1:
                assert totals[2] == totals[3]
        for key, group in enumerate(groups):
            for r, values in group.items():
                row = tuple(map(int, next(control)))
                assert row == (arm, j, *divmod(key, 6), r, *values), (row, values)
        if details:
            fixed = max((r for r in RULES if 100 <= r < 300), key=results.get)
            variable = max((r for r in RULES if 300 <= r), key=results.get)
            print(arm, j, "best fixed", fixed, "threshold", variable, "weighted",
                  {r: results[r] for r in [*range(12), fixed, variable]}, flush=True)
    assert not list(primary) and not list(control)
    print("667 verified 13056 reader totals and 1728 age groups")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    with ((BASE/"tests.csv").open(newline="") as t,
          (BASE/"controls.csv").open(newline="") as c):
        compare(parser.parse_args().details, csv.reader(t), csv.reader(c))
