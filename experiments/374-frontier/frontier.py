"""374. Sweep real positions and rotations, keeping every efficient score pair."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def classroom():
    prime = bytearray([1])*512
    allowed = bytearray([1])*512
    for p in range(2, isqrt(511)+1):
        if prime[p]:
            for i in range(p*p, 512, p):
                prime[i] = 0
            if p <= 8:
                for i in range(p, 512, p):
                    allowed[i] = 0
    items = [(n, prime[n]) for n in range(128, 512) if allowed[n]]
    assert len(items) == 88 and items[29][0] < 256 <= items[30][0]
    assert sum(label for _, label in items[:30]) == 23
    assert sum(label for _, label in items[30:]) == 43
    return items


def positions():
    for j in range(6):
        a, b, c, d = 0, 1, 1, 191
        while a < b and (j < 5 or 2*a < b):
            assert c*b-a*d == 1 and max(b, d) <= 191 < b+d
            yield j, a+c, b+d
            k = (191+b)//d
            a, b, c, d = c, d, k*c-a, k*d-b


def perfect(assignment, weights, groups):
    occupied = [0]*11
    later = [0]*11
    for i, mark in enumerate(assignment[:30]):
        occupied[mark] |= 1 << i
    for i, mark in enumerate(assignment[30:]):
        later[mark] |= 1 << i
    key = tuple(sorted(mask for mask in occupied if mask))
    if key not in groups:
        groups[key] = set(), set()
    default, all_tables = groups[key]
    forced = sum(mask for mask, w in zip(later, weights) if w < 0)
    default.add(forced)
    possible = [forced]
    for known, extra in zip(occupied, later):
        if not known and extra:
            possible.extend([mask | extra for mask in possible])
    all_tables.update(possible)


def choices(first, second):
    left, right, mask = 161, 645, 0
    conflicts = []
    for i, (a, b) in enumerate(zip(first, second)):
        if a >= 0 and b >= 0:
            continue
        if a <= 0 and b <= 0:
            left += a
            right += b
            mask |= 1 << i
        else:
            conflicts.append((a, b, 1 << i))
    # Appending the choices with each higher bit set puts the
    # composite masks in increasing numeric order, even on ties.
    tables = [(left, right, mask)]
    for a, b, bit in conflicts:
        tables.extend([(u+a, v+b, m | bit) for u, v, m in tables])
    return tables


def camera(j, r, s, lo, hi, mask):
    x = F(j*s+r, 22*s)
    t = F(lo+hi, 2*s)
    phase = t-11*129*x
    h = phase//1
    physical = sum(1 << ((i-h) % 11) for i in range(11) if mask & (1 << i))
    return x, phase-h, physical


def sweep(items):
    offsets = [(n-129)//2 for n, _ in items]
    weights = [(7 if prime else -23) if n < 256 else (15 if prime else -43)
               for n, prime in items]
    best = [1291]*323
    witness = {}
    groups = {}
    for j, r, s in positions():
        events = []
        sums = [0]*11, [0]*11
        assignment = []
        for i, u in enumerate(offsets):
            base, rem = divmod(u*r, s)
            assert rem
            mark = (j*u+base) % 11
            assignment.append(mark)
            group = int(i >= 30)
            sums[group][mark] += weights[i]
            events.append((s-rem, i, group, weights[i], mark, (mark+1) % 11))
        events.sort()
        lower = [base+sum(min(0, x) for x in bins) for base, bins in zip((161, 645), sums)]
        for index, (lo, i, group, w, old, new) in enumerate(events):
            row = sums[group]
            before = min(0, row[old])+min(0, row[new])
            row[old] -= w
            row[new] += w
            lower[group] += min(0, row[old])+min(0, row[new])-before
            assignment[i] = new
            if lower[0] == 0:
                perfect(assignment, sums[0], groups)
            if best[lower[0]] <= lower[1]:
                continue
            hi = events[index+1][0] if index+1 < len(events) else s
            for a, b, mask in choices(*sums):
                if b >= best[a]:
                    continue
                witness[a] = camera(j, r, s, lo, hi, mask)
                limit = a
                while limit <= 322 and best[limit] > b:
                    best[limit] = b
                    limit += 1
    pairs = [(a, b, *witness[a]) for a, b in enumerate(best)
             if b < (best[a-1] if a else 1291)]
    return pairs, groups


def replay(items, x, rotation, mask):
    losses = [0, 0]
    for n, prime in items:
        phase = 11*n*x+rotation
        assert phase % 1
        predicted = not (mask & (1 << (phase//1 % 11)))
        if predicted != prime:
            if n < 256:
                losses[0] += 7 if prime else 23
            else:
                losses[1] += 15 if prime else 43
    return tuple(losses)


def frontier(items, pairs):
    rows = []
    for a, b, x, rotation, mask in pairs:
        assert replay(items, x, rotation, mask) == (a, b)
        first, second = 1-F(a, 322), 1-F(b, 1290)
        rows.append((a, b, first, second, min(first, second), x, rotation, mask))
    winner = max(rows, key=lambda row: (row[4], row[2]+row[3], row[2]))
    half = next(row for row in rows if row[3] >= F(1, 2))
    return [(*row, int(row == winner), int(row == half)) for row in rows]


def failures(later, groups):
    truth = sum(1 << i for i, (_, prime) in enumerate(later) if not prime)
    global_sets = tuple(set().union(*(values[i] for values in groups.values())) for i in range(2))
    rows = []
    for number, partition in enumerate([()]+sorted(groups)):
        options = groups[partition] if number else global_sets
        assert options[0] <= options[1]
        for option, patterns in enumerate(options):
            union, common = 0, (1 << len(later))-1
            losses = []
            for mask in patterns:
                union |= mask
                common &= mask
                losses.append(15*(mask & ~truth).bit_count()+43*(truth & ~mask).bit_count())
            wrong_p = common & ~truth
            wrong_c = truth & ~union
            u, v = wrong_p.bit_count(), wrong_c.bit_count()
            bound = 1-F(15*u+43*v, 1290)
            first = [later[(bits & -bits).bit_length()-1][0] if bits else -1
                     for bits in (wrong_p, wrong_c)]
            rows.append((number, option, len(partition), len(patterns), len(set(losses)),
                         1-F(max(losses), 1290), 1-F(min(losses), 1290),
                         losses.count(min(losses)), u, v, bound, *first))
    return rows


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def run():
    items = classroom()
    pairs, groups = sweep(items)
    save("tradeoffs.csv", "loss_A loss_B score_A score_B lesser x rotation mask compromise half",
         frontier(items, pairs))
    save("failures.csv", "group option occupied vectors scores minimum maximum winners "
         "wrong_primes wrong_composites ceiling first_prime first_composite",
         failures(items[30:], groups))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
