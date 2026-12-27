"""324. One winding observation with a base-four digit error."""
from collections import Counter
import csv
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
LISTS = ("consecutive", "odd", "extra")


def candidates(name, n):
    if name == "consecutive":
        return list(range(1, n+1))
    odds = list(range(1, 2*n, 2))
    # For the packing scan the even count must already fit as we add odds.
    return [2]+odds if name == "extra" else odds


def overlaps(b):
    values = [1]
    for _ in range(b):
        prev = values
        values = []
        for i, v in enumerate(prev):
            values.extend((2*v, v, 0, prev[(i+1) % len(prev)]))
    return values


def grid(step, count, overlap):
    period = len(overlap)

    def first_gap(spacing):
        return next(d for d in range(1, count+1) if overlap[d*spacing % period])

    consecutive = first_gap(step)
    odd = first_gap(2*step)
    extra = 0
    while extra < min(odd, count-1):
        if overlap[(2*extra+1-2)*step % period]:
            break
        extra += 1
    return consecutive, odd, extra


def performance(b, overlap):
    period = len(overlap)
    offsets = [0]
    for _ in range(b):
        offsets = [4*x+d for x in offsets for d in (0, 1)]
    size = len(offsets)
    for n in (size//4, size//2, size):
        for name in LISTS:
            labels = sorted(candidates(name, n))
            gaps = {y-x for x in labels for y in labels if y > x}
            total = conflicts = 0
            best = None
            for a in range(1, period, 2):
                weights = [overlap[d*a % period] for d in gaps]
                cost = sum(weights)
                total += cost
                conflicts += sum(w > 0 for w in weights)
                if best is None or cost < best[0]:
                    best = cost, a
            cost, a = best
            winners = {}
            for x in labels:
                for r in offsets:
                    winners.setdefault((x*a+r) % period, x)
            scores = Counter(winners.values())
            worst = F(min(scores[x] for x in labels), size)
            mean = F(sum(scores.values()), size*len(labels))
            yield (b, n, name, a, F(2*total, period*size), F(2*conflicts, period),
                   F(cost, size), worst, mean, min(1, F(size, len(labels))))


def probes(labels):
    # The fractional part of Bx determines all carries.
    changes = {F(i, 3*n) for n in labels for i in range(3*n) if i % 3 != 1}
    ordered = sorted(changes | {F(1)})
    for left, right in zip(ordered, ordered[1:]):
        yield left
        yield (left+right)/2


def capacity(a, states, overlap):
    period = len(overlap)
    seen = []
    for i, (x, offsets) in enumerate(states):
        current = []
        for offset in offsets:
            start = x*a+offset
            for other in seen:
                if overlap[(start-other) % period]:
                    return i
            current.append(start)
        seen.extend(current)
    return len(states)


def unrestricted(name, count, overlap):
    extra = int(name == "extra")
    labels = candidates(name, count-extra)
    period = len(overlap)
    best = [(-1, period, 0), (-1, period, 0)]
    for v in probes(labels):
        usual, every = [], []
        for n in labels:
            first, tail = divmod(n*v.numerator, v.denominator)
            one, two = (first,), (first, first+1)
            usual.append((n, two if 3*tail > 2*v.denominator else one))
            every.append((n, two if 3*tail >= 2*v.denominator else one))
        same = usual == every
        for a in range(period):
            size = capacity(a, usual, overlap)-extra
            strict = size if same else capacity(a, every, overlap)-extra
            for i, found in enumerate((size, strict)):
                old, step, fraction = best[i]
                if found > old or (found == old and (a, v) < (step, fraction)):
                    best[i] = found, a, v
    return [(n, (step+v)/period) for n, step, v in best]


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    positions, choices, packing = [], [], []
    for b in range(1, 7):
        count = 2**b
        overlap = overlaps(b)
        period = len(overlap)
        grid_sizes = [grid(a, count, overlap) for a in range(period)]
        positions.extend((b, a, *sizes) for a, sizes in enumerate(grid_sizes))
        if b >= 2:
            choices.extend(performance(b, overlap))
        if b <= 4:
            for name, column in zip(LISTS, zip(*grid_sizes)):
                maximum = max(column)
                x = F(column.index(maximum), period)
                usual, every = unrestricted(name, count, overlap)
                packing.append((b, name, maximum, x, *usual, *every))
    save("positions.csv", "b a consecutive odd extra", positions)
    save("tradeoffs.csv", "b N list a mean_F mean_conflicts F worst mean upper", choices)
    save("packing.csv", "b list grid_N grid_x probability_N probability_x every_N every_x",
         packing)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
