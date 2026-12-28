"""Gate ages and exact conditional probabilities in the thermal model."""

import csv
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path


ROOT = Path(__file__).resolve().parent
# Advance in sectors, chance of exchange in eighths, open sectors.
SOURCES = ((0, 8, 2), (0, 0, 2), (0, 1, 2), (0, 4, 2),
           (1, 0, 2), (2, 0, 2), (32, 0, 2), (2, 1, 2),
           (0, 8, 1), (0, 8, 4), (0, 8, 8))


@lru_cache(maxsize=None)
def ages(mode):
    """Mass of an opening followed by j-1 closed gates, j=1,...,159."""
    step, fresh, width = SOURCES[mode]
    paths = [int(i < width) for i in range(64)]
    total = 64
    result = []
    for _ in range(159):
        count = sum(paths)
        result.append(Q(count, total))
        paths = [0 if i < width else
                 paths[(i-step) % 64] * (8-fresh)*64 + fresh*count
                 for i in range(64)]
        total *= 512
    return result


def advance(rate, a, b):
    """Append one even observation and transfer the law."""
    return ((3*(1-rate)*a + 2*rate*b)/5, (3*rate*a + 2*(1-rate)*b)/5)


def state(rate, mode, runs):
    history = [(Q(0), Q(0))]
    if mode < len(SOURCES):
        masses = ages(mode)
        first = masses[0]
        both = masses[0]-masses[1]
        for (a, b), weight in zip(runs, masses, strict=True):
            x, y = history[-1]
            history.append((x+weight*a, y+weight*b))
    elif mode < 13:
        # Deterministic tape. At the query itself, no new opening counts.
        offset = 0 if mode == 11 else 31
        first = Q(int(offset == 0))
        both = Q(0)
        for n in range(159):
            history.append(runs[(n-offset) % 32] if n >= offset else history[0])
    else:
        # The deliberately illegal openings depend on the previous law.
        x, y = (Q(1, 16), Q(0)) if mode == 13 else (Q(0), Q(1, 16))
        first = (x+y)/2
        both = (1-rate)*(x*x+y*y)/2
        for _ in range(159):
            a, b = history[-1]
            history.append(advance(rate, x+(1-x)*a, y+(1-y)*b))
    rewards = [Q(7, 12)+(a-2*b)/8 for a, b in history]
    return (first, both, *history[128], rewards[128],
            sum(rewards[:128])/128, sum(rewards[128:])/32)


def bracket(h, runs):
    start = runs[:32]
    differences = [a-2*b for a, b in start]
    total = sum(differences)
    partial = Q(0)
    for j, ((a, b), surplus) in enumerate(zip(start, differences, strict=True), 1):
        partial += surplus
        slack = total + (j-32)*differences[-1] - partial
        assert slack >= 0 and (j < 3 or surplus > 0)
        nums = [x*500**32 for x in (a, b, surplus, partial, slack)]
        assert all(n.denominator == 1 for n in nums)
        yield (h, j, *map(int, nums))


def save(filename, columns, rows):
    with (ROOT/filename).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def main():
    tests, controls = [], []
    for h in (0, 2, 10):
        rate = Q(h, 100)
        a = b = Q(1)
        runs = []
        for _ in range(159):
            a, b = advance(rate, a, b)
            runs.append((a, b))
        controls.extend(bracket(h, runs))
        for mode in range(15):
            row = state(rate, mode, runs)
            tests.append((h, mode, *(x*10**12 // 1 for x in row)))
            print(h, mode, "last, first, late (%)", *(round(100*float(x), 9)
                                                       for x in row[-3:]))
    save("tests.csv", "H mode open adjacent a b next first late", tests)
    save("controls.csv", "H j a b surplus sum slack", controls)


if __name__ == "__main__":
    main()
