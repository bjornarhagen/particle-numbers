"""368. Count the labels a grid can fit and carry every perfect grid forward."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
TRAIN = 128
M = 11


def classroom(start):
    end = 2*start
    z = isqrt(10*(start.bit_length()-1))
    prime = bytearray([1])*end
    allowed = bytearray([1])*end
    for p in range(2, isqrt(end-1)+1):
        if prime[p]:
            for i in range(p*p, end, p):
                prime[i] = 0
            if p <= z:
                for i in range(p, end, p):
                    allowed[i] = 0
    assert z <= isqrt(end-1)
    items = [(n, prime[n]) for n in range(start, end) if allowed[n]]
    p = sum(label for n, label in items)
    c = len(items)-p
    assert min(p, c) > 0
    return (start, z, p, c), items


def pieces(order):
    a, b, c, d = 0, 1, 1, order
    while a < b:
        assert b*c-a*d == 1 and max(b, d) <= order < b+d
        yield a, b, c, d
        k = (order+b)//d
        a, b, c, d = c, d, k*c-a, k*d-b
    assert a == b == 1


def refine(piece, order):
    stack = [piece]
    while stack:
        a, b, c, d = stack.pop()
        if b+d > order:
            yield a, b, c, d
        else:
            stack.append((a+c, b+d, c, d))
            stack.append((a, b, a+c, b+d))


def area(piece, bottom, top):
    # A line (k,d) means t=k-d*y. The width is 1/(b*d).
    a, b, c, d = piece
    h, slope = top[0]-bottom[0], top[1]-bottom[1]
    left, right = h*b-slope*a, h*d-slope*c
    assert left >= 0 and right >= 0 and left+right > 0
    return F(left*d+right*b, 2*M*(b*d)**2)


def add_labels(groups, realizable):
    # Disjoint bins. Extend the lists of smaller unions in reverse
    # size order, so a newly added bin can only be used once.
    unions = [[0]]+[[] for _ in range(6)]
    for group in groups:
        size = group.bit_count()
        if 0 < size <= 7:
            realizable.update(group | mask for mask in unions[7-size])
            for j in range(6-size, -1, -1):
                unions[j+size].extend([group | mask for mask in unions[j]])


def fit(items):
    offsets = [n-TRAIN for n, _ in items]
    truth = sum(1 << i for i, (_, label) in enumerate(items) if not label)
    assert min(offsets) > 0 and truth.bit_count() == 7
    realizable = set()
    perfect = []
    tested = winning = cells = 0
    for j in range(M):
        seen = set()
        for piece in pieces(TRAIN-1):
            tested += 1
            a, b, c, d = piece
            r, s = a+c, b+d
            bins = [0]*M
            floors = []
            events = []
            for i, u in enumerate(offsets):
                base, rem = divmod(u*r, s)
                assert rem
                k = u*j+base
                floors.append(k)
                bins[k % M] |= 1 << i
                events.append((s-rem, (base+1, u), i))
            events.sort()
            events.append((s, (1, 0), None))
            bottom = (0, 0)
            won = False
            for _, top, index in events:
                cells += 1
                groups = tuple(sorted(bins))
                if groups not in seen:
                    add_labels(groups, realizable)
                    seen.add(groups)
                if all((g & truth) in (0, g) for g in bins):
                    won = True
                    table = tuple(int(not (g & truth)) for g in bins)
                    perfect.append((j, piece, bottom, top, tuple(floors), table))
                if index is not None:
                    bit = 1 << index
                    bins[floors[index] % M] ^= bit
                    floors[index] += 1
                    bins[floors[index] % M] |= bit
                bottom = top
            winning += won
    assert truth in realizable and perfect
    return len(realizable), tested, winning, cells, perfect


def tolerant(items, perfect):
    # At a vertex of one envelope two lines attain that extreme.
    # Keep h as an integer numerator over n2-n1 until forming x,r.
    best = None
    for floors in {cell[4] for cell in perfect}:
        lines = [(n, k) for (n, _), k in zip(items, floors)]
        for i, (n1, k1) in enumerate(lines):
            for n2, k2 in lines[i+1:]:
                den = n2-n1
                for side in (0, 1):
                    num = n2*(k1+side)-n1*(k2+side)
                    # Shared endpoint is (k2-k1)/den.
                    delta = k2-k1
                    if side:
                        active = all((k+1)*den-num >= n*delta for n, k in lines)
                    else:
                        active = all(k*den-num <= n*delta for n, k in lines)
                    if not active:
                        continue
                    low = max(F(k*den-num, n*den) for n, k in lines)
                    high = min(F((k+1)*den-num, n*den) for n, k in lines)
                    if low < high:
                        radius = (high-low)/(2*M)
                        x = (high+low)/(2*M) % 1
                        rotation = F(num, den) % 1
                        key = (radius, -x, -rotation)
                        if best is None or key > best:
                            best = key
    radius, minus_x, minus_rotation = best
    return radius, -minus_x, -minus_rotation


def bin_index(n, x, rotation):
    return int((M*n*x+rotation) // 1) % M


def train(items, x, rotation):
    weights = [0]*M
    for n, label in items:
        weights[bin_index(n, x, rotation)] += 7 if label else -23
    return x, rotation, tuple(int(w >= 0) for w in weights)


def score(model, items, p, c):
    x, rotation, table = model
    right = 0
    error = None
    for n, label in items:
        index = bin_index(n, x, rotation)
        if table[index] == label:
            right += c if label else p
        elif error is None:
            error = n, index, label
    return F(right, 2*p*c), error or (-1, -1, -1)


def distribution(start, p, c, items, perfect):
    data = [(n-TRAIN, label, c if label else p) for n, label in items]
    weights = defaultdict(F)
    for j, piece, bottom, top, _, table in perfect:
        for sub in refine(piece, 2*start-1-TRAIN):
            a, b, v, w = sub
            r, s = a+v, b+w
            lower = bottom[0]*s-bottom[1]*r
            upper = top[0]*s-top[1]*r
            right = 0
            events = []
            for d, label, units in data:
                k, rem = divmod(d*r+lower, s)
                assert rem
                index = (d*j+k) % M
                old = int(table[index] == label)
                right += units*old
                change = lower+s-rem
                if change < upper:
                    new = int(table[(index+1) % M] == label)
                    events.append((change, (k+1, d), units*(new-old)))
            last = bottom
            for _, line, gain in sorted(events):
                weights[right] += area(sub, last, line)
                right += gain
                last = line
            weights[right] += area(sub, last, top)
    return {F(k, 2*p*c): mass for k, mass in weights.items()}


def carry(start, perfect, total, aligned, selected):
    counts, items = classroom(start)
    _, _, p, c = counts
    baseline, _ = score(aligned, items, p, c)
    frozen, error = score(selected, items, p, c)
    law = distribution(start, p, c, items, perfect)
    assert sum(law.values()) == total
    mean = sum(rate*mass for rate, mass in law.items())/total
    better = sum(mass for rate, mass in law.items() if rate > baseline)/total
    tied = law.get(baseline, F(0))/total
    return (*counts, baseline, frozen, len(law), min(law), mean,
            max(law), better, tied, *error)


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        table = csv.writer(stream, lineterminator="\n")
        table.writerow(columns.split())
        table.writerows(rows)


def run():
    counts, items = classroom(TRAIN)
    assert counts == (128, 8, 23, 7)
    labels = comb(len(items), 7)
    possible, tested, winning, cells, perfect = fit(items)
    total = sum(area(piece, lo, hi) for _, piece, lo, hi, _, _ in perfect)
    radius, x, rotation = tolerant(items, perfect)
    aligned = train(items, F(1, M), F(0))
    selected = train(items, x, rotation)
    assert score(selected, items, 23, 7)[0] == 1
    baseline, _ = score(aligned, items, 23, 7)
    row = (*counts, labels, possible, F(possible, labels), tested, winning,
           cells, len(perfect), total, radius, x, rotation, baseline)
    rows = [carry(n, perfect, total, aligned, selected) for n in (256, 512, 1024)]
    save("fit.csv", "N z primes composites labelings realizable fraction pieces "
         "winning_pieces cells perfect_cells area radius x rotation aligned", [row])
    save("transfer.csv", "N z primes composites aligned representative scores minimum "
         "mean maximum better tied first_error bin is_prime", rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
