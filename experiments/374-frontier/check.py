"""374. Check new gaps at crossings, branching on decisions in mask order."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent


def classroom():
    labels = {}
    for n in range(128, 512):
        if any(n % d == 0 for d in range(2, 9)):
            continue
        labels[n] = int(any(n % d == 0 for d in range(9, isqrt(n)+1)))
    assert len(labels) == 88 and sum(labels.values()) == 22
    assert sum(n < 256 for n in labels) == 30
    assert sum(label for n, label in labels.items() if n < 256) == 7
    return labels


def collect(labels, marks, groups):
    occupied = [0]*11
    instructions = {}
    for i, (n, label) in enumerate(labels.items()):
        if n >= 256:
            break
        mark = marks[n]
        occupied[mark] += 1 << i
        assert label == instructions.setdefault(mark, label)
    key = tuple(sorted(filter(None, occupied)))
    options = groups.setdefault(key, (set(), set()))
    choices = [(instructions[i],) if i in instructions else (0, 1) for i in range(11)]
    for index, calls in enumerate(product(*choices)):
        predicted = frozenset(n for n in labels if n >= 256 and calls[marks[n]])
        if index == 0:
            options[0].add(predicted)
        options[1].add(predicted)


def physical(j, left, right, events, index, mask):
    y = F(left.numerator+right.numerator, left.denominator+right.denominator)
    x = (j+y)/22
    low = (events[index][1]*y) % 1
    high = (events[index+1][1]*y) % 1 if index+1 < len(events) else 1
    assert low < high
    t = (low+high)/2
    rotation = (t-1419*x) % 1
    shift = 1419*x+rotation-t
    assert shift.denominator == 1
    physical_mask = 0
    for i in range(11):
        if mask & (1 << ((i-int(shift)) % 11)):
            physical_mask += 1 << i
    return x, rotation, physical_mask


def decisions(costs, low, best, cameras, event):
    # Each row gives the two actual mistake weights of one bin.
    # Unassigned bins pay their smaller cost until forced to a label.
    def search(i, a, b, mask):
        if best[a] <= b:
            return
        if i < 0:
            cameras[a] = physical(*event, mask)
            stop = a+1
            while stop < len(best) and best[stop] > b:
                stop += 1
            best[a:stop] = [b]*(stop-a)
            return
        p, c = costs[0][i]
        q, d = costs[1][i]
        a -= min(p, c)
        b -= min(q, d)
        # Answer prime first to keep masks in increasing numeric order.
        search(i-1, a+c, b+d, mask)
        search(i-1, a+p, b+q, mask+(1 << i))

    search(10, low[0], low[1], 0)


def sweep(labels):
    cuts = sorted(F(a, b) for b in range(1, 192) for a in range(b+1) if gcd(a, b) == 1)
    best = [1291]*323
    cameras, groups = {}, {}
    for j in range(6):
        for left, right in zip(cuts, cuts[1:]):
            if j == 5 and 2*left >= 1:
                break
            a, b = left.numerator, left.denominator
            marks, events = {}, []
            costs = [[[0, 0] for _ in range(11)] for _ in range(2)]
            for n, label in labels.items():
                u = (n-129)//2
                mark = (u*j+u*a//b) % 11
                marks[n] = mark
                side = int(n >= 256)
                weight = ((7, 23), (15, 43))[side][label]
                costs[side][mark][label] += weight
                events.append(((-a*u) % b or b, -u, n, side, label, weight))
            events.sort()
            low = [sum(min(pair) for pair in ranges) for ranges in costs]
            for index, (tick, _, n, side, label, weight) in enumerate(events):
                old = marks[n]
                new = (old+1) % 11
                src, dest = costs[side][old], costs[side][new]
                low[side] -= min(src)+min(dest)
                src[label] -= weight
                dest[label] += weight
                low[side] += min(src)+min(dest)
                marks[n] = new
                if a and (index+1 == len(events) or tick != events[index+1][0]):
                    continue
                if low[0] == 0:
                    collect(labels, marks, groups)
                if best[low[0]] > low[1]:
                    decisions(costs, low, best, cameras, (j, left, right, events, index))
    records = {}
    previous = 1291
    for a, b in enumerate(best):
        if b < previous:
            records[a, b] = cameras[a]
            previous = b
    return records, groups


def score(labels, camera):
    x, rotation, mask = camera
    valid = 0 <= x < 1 and 0 <= rotation < 1 and 0 <= mask < 2048
    losses = [0, 0]
    for n, label in labels.items():
        turns = 11*x*n+rotation
        value, rem = divmod(turns.numerator, turns.denominator)
        valid &= rem > 0
        if (mask >> (value % 11)) & 1 != label:
            which = int(n >= 256)
            losses[which] += ((7, 23), (15, 43))[which][label]
    return tuple(losses), valid


def tradeoffs(records):
    def rank(pair):
        a, b = pair
        return max(1290*a, 322*b), 1290*a+322*b, a

    compromise = min(records, key=rank)
    half = min(pair for pair in records if pair[1] <= 645)
    rows = []
    for pair, camera in records.items():
        a, b = pair
        first, second = F(322-a, 322), F(1290-b, 1290)
        rows.append((a, b, first, second, min(first, second), *camera,
                     int(pair == compromise), int(pair == half)))
    return rows


def failures(labels, groups):
    truth = {n for n in labels if n >= 256 and labels[n]}
    aggregate = (set(), set())
    for default, all_tables in groups.values():
        aggregate[0].update(default)
        aggregate[1].update(all_tables)
    rows = []
    scores = {}
    inclusion = True
    for i, key in enumerate([()]+sorted(groups)):
        options = groups[key] if key else aggregate
        inclusion &= options[0] <= options[1]
        for option, patterns in enumerate(options):
            wrong = {n for n in labels if n >= 256}
            rates = []
            for predicted in patterns:
                wrong &= truth ^ predicted
                rates.append(1-(F(len(predicted-truth), 43)+F(len(truth-predicted), 15))/2)
            primes = wrong-truth
            composites = wrong & truth
            bound = 1-(F(len(primes), 43)+F(len(composites), 15))/2
            scores[i, option] = set(rates)
            rows.append((i, option, len(key), len(patterns), len(set(rates)),
                         min(rates), max(rates), rates.count(max(rates)), len(primes),
                         len(composites), bound, min(primes, default=-1),
                         min(composites, default=-1)))
    return rows, scores, inclusion


class Tests:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.open = []

    def record(self, name, agrees, passed):
        if not agrees:
            self.open.append(name)
        elif passed:
            self.hits += 1
        else:
            self.misses.append(name)


def compare(name, header, rows):
    with (BASE/name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split()
        saved = list(reader)
    return saved == [list(map(str, row)) for row in rows]


def check(details):
    labels = classroom()
    records, groups = sweep(labels)
    pairs = tradeoffs(records)
    failure, scores, inclusion = failures(labels, groups)
    match = compare("tradeoffs.csv", "loss_A loss_B score_A score_B lesser x rotation "
                    "mask compromise half", pairs)
    ok = compare("failures.csv", "group option occupied vectors scores minimum maximum winners "
                 "wrong_primes wrong_composites ceiling first_prime first_composite", failure)
    tests = Tests()
    tests.record("frontier fields and count", match, True)
    tests.record("failure fields and count", ok, True)
    tests.record("physical witnesses", match, all(score(labels, camera) == (pair, True)
                 for pair, camera in records.items()))
    tests.record("frontier order", match, all(0 <= row[0] <= 322 and 0 <= row[1] <= 1290
                 for row in pairs) and all(a[0] < b[0] and a[1] > b[1] for a, b in zip(pairs, pairs[1:])))
    tests.record("unique flags", match, all(sum(row[i] for row in pairs) == 1 for i in (8, 9)))
    tests.record("default included", ok, inclusion)
    tests.record("failure counts", ok, all(1 <= r[4] <= r[3] <= 2**58 and 1 <= r[7] <= r[3]
                 and 0 <= r[8] <= 43 and 0 <= r[9] <= 15
                 and (r[2] == 0 if r[0] == 0 else 1 <= r[2] <= 11)
                 and ((r[11] == -1) == (r[8] == 0)) and ((r[12] == -1) == (r[9] == 0))
                 for r in failure))
    tests.record("common error bounds", ok, all(0 <= r[5] <= r[6] <= r[10] <= 1 for r in failure))
    tests.record("perfect endpoint", match and ok, pairs[0][2:4] == (1, failure[1][6]))
    tests.record("best B", match, pairs[-1][3] == F(77, 86))
    tests.record("known scores", ok, failure[0][4:7] == (5, F(268, 645), F(203, 430))
                 and F(551, 1290) in scores[0, 0])
    tests.record("aligned baseline", match, any(r[2] >= F(21, 23) and r[3] >= F(113, 215)
                 for r in pairs))
    tests.record("at most four groups", ok, len(groups) <= 4)
    tests.record("at most twenty vectors", ok, failure[1][3] <= 20)
    tests.record("all completions below half", ok, failure[1][6] < F(1, 2))
    tests.record("unchanged best", ok, failure[1][6] == F(203, 430))
    for option, name in enumerate(("default", "all completions")):
        tests.record(name+" global bound", ok, failure[option][10] < F(1, 2))
        tests.record(name+" grouped bounds", ok, all(r[10] < F(1, 2) for r in failure[2+option::2]))
    tests.record("at most ten pairs", match, len(pairs) <= 10)
    tests.record("guarantee above 4/5", match, max(r[4] for r in pairs) > F(4, 5))
    tests.record("A at least 45/46 with B at least half", match,
                 next(r[2] for r in pairs if r[9]) >= F(45, 46))
    if details:
        for row in pairs:
            print("Scores", *row)
        for row in failure:
            print("Group", *row)
    assert tests.hits+len(tests.misses)+len(tests.open) == 23
    print("374 checked", len(pairs), "frontier pairs and", len(groups), "training groups.")
    print("Hits", tests.hits)
    print("Misses", len(tests.misses), tests.misses)
    print("Unresolved", len(tests.open), tests.open)
    if tests.open:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
