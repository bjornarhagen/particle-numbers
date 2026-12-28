"""Motion of the joint distribution, keeping both bit values explicit."""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
LAWS = ((1, 16, 6, 16, 1), (4, 4, 24, 4, 4))
UNIT = 10**12
FACTOR = 120*100*512


def fresh(law):
    votes = [0, 0]
    even = 0
    for s in (-1, 0, 1):
        for q, weight in enumerate(law, -2):
            d = s-q
            even += (d % 2 == 0)*weight
            votes[0] += (s == (d > 0)-(d < 0))*weight
            high = (-1, -1, 0, 1, 0, 1, 1)[d+3]
            votes[1] += (s == high)*weight
    return even, votes


DATA = tuple(map(fresh, LAWS))


def gates(mode):
    if mode in (13, 14):
        return (4, 0) if mode == 13 else (0, 4)
    size = {8: 1, 9: 4, 10: 8}.get(mode, 2)
    return size, size


def select(x, widths):
    return [v[:widths[k//2]]+[0]*(64-widths[k//2]) for k, v in enumerate(x)]


def propagate(x, h, mode, widths):
    # First update the bit from the current sector, keeping both laws.
    table = [[0]*64 for _ in range(4)]
    for law in (0, 1):
        even = DATA[law][0]
        blank, set_bit = x[2*law:2*law+2]
        for pos in range(64):
            live = even*(set_bit[pos] + blank[pos]*(pos < widths[law]))
            dead = 120*(blank[pos]+set_bit[pos])-live
            for target, count in ((law, 100-h), (1-law, h)):
                table[2*target][pos] += dead*count
                table[2*target+1][pos] += live*count

    # Rotate the arrays before distributing the exchanged mass uniformly.
    keep = {1: 512, 2: 448, 3: 256, 4: 512, 5: 512, 6: 512,
            7: 448, 11: 512, 12: 512}.get(mode, 0)
    shift = {4: 1, 5: 2, 6: 32, 7: 2, 11: 2, 12: 2}.get(mode, 0)
    for k, row in enumerate(table):
        each = sum(row)*((512-keep)//64)
        rotated = row[-shift:]+row[:-shift]
        table[k] = [each+keep*m for m in rotated]
    return table


def chain(h, mode):
    widths = gates(mode)
    # Replay has a fixed offset. The stationary devices start uniformly.
    if mode in (11, 12):
        phase = [0]*64
        phase[0 if mode == 11 else 2] = 64
    else:
        phase = [1]*64
    x = [phase, [0]*64, phase, [0]*64]
    mass = 128
    opened = select(x, widths)
    first = UNIT*sum(map(sum, opened))//mass
    second = select(propagate(opened, h, mode, widths), widths)
    joint = UNIT*sum(map(sum, second))//(mass*FACTOR)
    accumulator = 0
    votes = DATA[0][1]+DATA[1][1]
    for index in range(160):
        marginal = list(map(sum, x))
        assert sum(marginal[:2]) == sum(marginal[2:]) == mass//2
        right = sum(v*w for v, w in zip(marginal, votes, strict=True))
        if not index:
            assert right*12 == mass*120*7
        if index == 128:
            a, b = [2*UNIT*marginal[k]//mass for k in (1, 3)]
            query = UNIT*right//(120*mass)
        accumulator = accumulator*FACTOR+right
        if index == 127:
            early = UNIT*accumulator//(120*mass*128)
            accumulator = 0
        if index == 159:
            late = UNIT*accumulator//(120*mass*32)
            break
        x = propagate(x, h, mode, widths)
        mass *= FACTOR
    return (h, mode, first, joint, a, b, query, early, late)


def certify(h):
    # Forward masses surviving an all-even filter, in common units.
    weights = [500**32]*2
    rows = []
    total = 0
    for length in range(1, 33):
        step = [0, 0]
        for i, amount in enumerate(weights):
            passed = amount*DATA[i][0]
            for k in range(2):
                step[k] += passed*(100-h if i == k else h)
        assert all(not (m % 12000) for m in step)
        weights = [m//12000 for m in step]
        diff = weights[0]-2*weights[1]
        total += diff
        rows.append([h, length, *weights, diff, total])
    # Compute slacks backwards by adding individual slope differences.
    slope = rows[-1][4]
    slack = 0
    for row in reversed(rows):
        assert (row[1] < 3 or row[4] > 0) and slack >= 0
        row.append(slack)
        slack += row[4]-slope
    return rows


def main(details):
    with (ROOT/"tests.csv").open(newline="") as a, (ROOT/"controls.csv").open(newline="") as b:
        tests = csv.reader(a)
        controls = csv.reader(b)
        assert next(tests) == "H mode open adjacent a b next first late".split()
        assert next(controls) == "H j a b surplus sum slack".split()
        for h in (0, 2, 10):
            for row in certify(h):
                assert row == list(map(int, next(controls)))
            for mode in range(15):
                actual = chain(h, mode)
                stored = tuple(map(int, next(tests)))
                assert actual == stored, (actual, stored)
                if details:
                    print(h, mode, "late", actual[-1])
        assert next(tests, None) is None and next(controls, None) is None
    print("665 verified 45 source cases and 96 exact supporting-line checks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
