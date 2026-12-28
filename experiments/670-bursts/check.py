"""Direct flow balance and joint evolution, without assigning an effective rate."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HOME = Path(__file__).resolve().parent
SCALE = 10**15
PAIRS = ((2, 75), (0, 75), (2, 200), (5, 150), (10, 300), (0, 500), (0, 0), (500, 500))
STATES = tuple(product((0, 1), repeat=2))  # law, rate
DEN = 2048*1000


def emissions(weights):
    even = delta = 0
    for s in range(-1, 2):
        for noise, weight in enumerate(weights, -2):
            d = s-noise
            low = (d > 0)-(d < 0)
            high = 1 if d == 0 else 0 if abs(d) == 1 else low
            even += weight*int(d % 2 == 0)
            delta += weight*(int(high == s)-int(low == s))
    return even, delta


OBS = tuple(map(emissions, ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))))


def hidden(rates, j):
    rows = []
    for law, rate in STATES:
        out = [0]*4
        for flip, a in enumerate((2048-j, j)):
            h = rate ^ flip
            for change, b in enumerate((1000-rates[h], rates[h])):
                out[2*(law ^ change)+h] += a*b
        rows.append(out)
    assert all(sum(row) == DEN for row in rows)
    assert all(sum(col) == DEN for col in zip(*rows))
    return rows


def solve(matrix):
    prev = 1
    for i in range(3):
        pivot = matrix[i][i]
        assert pivot
        for row in matrix[i+1:]:
            for j in range(i+1, 5):
                x = row[j]*pivot-matrix[i][j]*row[i]
                row[j], remainder = divmod(x, prev)
                assert remainder == 0
            row[i] = 0
        prev = pivot
    result = [Q(0)]*4
    for i in range(3, -1, -1):
        row = matrix[i]
        result[i] = (row[4]-sum((row[j]*result[j] for j in range(i+1, 4)), Q(0)))/row[i]
    return tuple(result)


def flow(rows, coins, den, derivative=False):
    if not any(coins):
        return (Q(0),)*4
    x, y, z, w = coins
    on = []
    retain = []
    for law, rate in STATES:
        even, _ = OBS[law]
        odd = 120-even
        up = even*x+odd*y
        drop = even*z+odd*w
        on.append(even if derivative else up)
        retain.append(120*den-up-drop)
    system = []
    for i, incoming in enumerate(zip(*rows)):
        line = [int(i == j)*DEN*120*den-k*retain[j] for j, k in enumerate(incoming)]
        line.append(sum(a*b for a, b in zip(incoming, on)))
        system.append(line)
    result = solve(system)
    if not derivative:
        assert all(0 <= t <= 1 for t in result)
    return result


def reward(state):
    return sum(p*OBS[i][1] for p, (i, _) in zip(state, STATES))/480


def startup(rows, m, gain):
    # Joint law of the bit, current law, and current rate.
    off, on = [1]*4, [0]*4
    total = 4
    base = 120*m*DEN
    extra = 0
    for t in range(1, 257):
        extra += sum(p*OBS[i][1] for p, (i, _) in zip(on, STATES))
        if t == 128:
            early = extra*SCALE//(total*120*t)
        if t == 256:
            break
        off2, on2 = [0]*4, [0]*4
        for i, row in enumerate(rows):
            even = OBS[i//2][0]
            keep = even*(off[i]+m*on[i])
            clear = 120*m*(off[i]+on[i])-keep
            for k, w in enumerate(row):
                off2[k] += w*clear
                on2[k] += w*keep
        off, on = off2, on2
        total *= base
        extra *= base
    assert sum(off)+sum(on) == total
    total_gain = Q(extra, 120*total)+(4096-256)*gain
    error = 4096*Q(3, 5)**256
    bounds = [(total_gain+sign*error)*SCALE//4096 for sign in (-1, 1)]
    assert bounds[0] == bounds[1]
    return early, bounds[0]


def check_controls(matrix):
    slope = 8*reward(flow(matrix, (0, 0, 0, 1), 1, derivative=True))
    # Invert 663's derivative at p=0 to recover the proposed rare rate.
    rate = (1-6*slope)/(27+13*slope)
    assert 0 <= rate <= Q(1, 2)
    checked = positives = 0
    for coin in product((0, 1, 128, 256), repeat=4):
        state = flow(matrix, coin, 256)
        checked += 1
        positives += int(reward(state) > 0)
        if slope <= 0:
            assert reward(state) <= 0 and reward([1-x for x in state]) <= 0
    return rate.numerator, rate.denominator, int(slope > 0), checked, positives


def check_tests(matrix, m):
    gain = reward(flow(matrix, (1, 0, 0, m), m))
    return gain.numerator, gain.denominator, *startup(matrix, m, gain)


def replay(tests, controls, details):
    assert next(tests) == "arm j m num den first128 first4096".split()
    assert next(controls) == "arm j rareNum rareDen possible checked positive".split()
    for arm, rates in enumerate(PAIRS):
        for j in (0, 1, 16, 128, 256, 512, 1024):
            matrix = hidden(rates, j)
            check = check_controls(matrix)
            row = tuple(map(int, next(controls)))
            assert row == (arm, j, *check), row
            gains = []
            for coin in (32, 256, 1024):
                current = check_tests(matrix, coin)
                row = tuple(map(int, next(tests)))
                assert row == (arm, j, coin, *current), (row, current)
                gains.append(current[0]/current[1])
            if details:
                print(arm, j, check[0]/check[1], check[-1], gains, flush=True)
    assert not list(tests) and not list(controls)
    print("670 verified 168 gains, 56 limits and 14336 update comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    with ((HOME/"tests.csv").open(newline="") as t, (HOME/"controls.csv").open(newline="") as c):
        replay(csv.reader(t), csv.reader(c), parser.parse_args().details)
