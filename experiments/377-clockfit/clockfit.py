"""377. Count exact fits in the frame search and keep the unique winning rule."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**15


def classroom(start):
    z = isqrt(10*(start.bit_length()-1))
    end = 2*start
    primes = bytearray([1])*end
    allowed = bytearray([1])*end
    for d in range(2, isqrt(end-1)+1):
        if primes[d]:
            for k in range(d*d, end, d):
                primes[k] = 0
            if d <= z:
                for k in range(d, end, d):
                    allowed[k] = 0
    data = [(n, primes[n]) for n in range(start, end) if allowed[n]]
    p = sum(label for _, label in data)
    c = len(data)-p
    assert min(p, c) > 0
    return z, p, c, data


def floor_index(n, a, b, radius, wait):
    scale = 2*(33*wait+b)*radius
    target = scale**2*(radius**2+n*n)
    root = isqrt(target)
    return (a*n+scale*radius-root-(root*root != target))//3


def unions(bins, multiplicity):
    partial = [0]
    for group in bins:
        if group:
            partial += [mask+group for mask in partial if (mask+group).bit_count() <= 7]
    multiplicity.update(mask for mask in partial if mask.bit_count() == 7)


def summary(radius, wait, number, best, winners, mult):
    size = comb(30, 7)
    return (radius, wait, number, best, winners, size, len(mult), F(len(mult), size),
            sum(value == 1 for value in mult.values()), max(mult.values(), default=0),
            sum(mult.values()))


def selection(data):
    rows, perfect = [], []
    total = Counter()
    for radius in (1, 128, 128**4):
        for wait in (0, 128, 128**2):
            mult = Counter()
            scores = []
            for a in range(33):
                for b in range(33):
                    bins = [0]*11
                    balance = [0]*11
                    for i, (n, prime) in enumerate(data):
                        k = floor_index(n, a, b, radius, wait) % 11
                        bins[k] |= 1 << i
                        balance[k] += 7 if prime else -23
                    unions(bins, mult)
                    score = F(1, 2)+F(sum(map(abs, balance)), 4*23*7)
                    scores.append(score)
                    if score == 1:
                        mask = sum(1 << k for k, value in enumerate(balance) if value < 0)
                        occupied = sum(group != 0 for group in bins)
                        perfect.append((radius, wait, a, b, mask, occupied))
            total.update(mult)
            best = max(scores)
            rows.append(summary(radius, wait, len(scores), best, scores.count(best), mult))
    winner, = perfect
    assert winner[:2] == (128, 128)
    rows.append(summary(-1, -1, 9*33**2, 1, len(perfect), total))
    return rows, winner[2:]


def sign(x):
    return (x > 0)-(x < 0)


def radical_sign(a, b, d):
    if sign(a)*sign(b) >= 0:
        return sign(a) or sign(b)
    return sign(a)*sign(a*a-b*b*d)


def compare(left, right):
    # Compare a + b sqrt(d) against e sqrt(f) after moving the rational part.
    a, b, d = left
    c, e, f = right
    a -= c
    s = radical_sign(a, b, d)
    if s != sign(e):
        return sign(s-sign(e))
    return s*radical_sign(a*a+b*b*d-e*e*f, 2*a*b, d)


def bounds(value):
    lo, hi = 0, UNIT
    while lo+1 < hi:
        mid = (lo+hi)//2
        if compare(value, (F(mid, UNIT), 0, 1)) >= 0:
            lo = mid
        else:
            hi = mid
    return lo, lo+int(compare(value, (F(lo, UNIT), 0, 1)) > 0)


def margins(data, winner):
    a, b, mask, occupied = winner
    radius = 128
    scale = 2*radius*(33*128+b)
    limits = [None]*3
    for n, _ in data:
        d = radius**2+n*n
        j = floor_index(n, a, b, radius, 128)
        for edge in (0, 1):
            direction = 1-2*edge
            u = direction*(F(a*n+scale*radius, 33)-F(j+edge, 11))
            v = -direction*F(scale, 33)
            assert radical_sign(u, v, d) >= 0
            denom = 2*radius*n*n
            values = ((u, v, d), (u/n, v/n, d),
                      ((u*radius+v*d)/denom, (u+v*radius)/denom, d))
            for i, value in enumerate(values):
                if limits[i] is None or compare(value, limits[i][0]) < 0:
                    limits[i] = value, n, j % 11, edge
    return [(i, *winner, n, k, edge, *bounds(value))
            for i, (value, n, k, edge) in enumerate(limits)]


def transfer(start, winner):
    z, p, c, data = classroom(start)
    a, b, table, _ = winner
    rules = ((128, 128), (128, start), (start, 128), (start, start), (0, 0))
    for i, (radius, wait) in enumerate(rules):
        good = [0, 0]
        first = None
        for n, prime in data:
            if radius:
                k = floor_index(n, a, b, radius, wait) % 11
                mask = table
            else:
                k = (11*n*927*199+76*4378)//(4378*199) % 11
                mask = 604
            if prime != (mask >> k) & 1:
                good[prime] += 1
            elif first is None:
                first = n, k, prime
        score = F(c*good[1]+p*good[0], 2*p*c)
        yield (start, z, p, c, i, int(i == 4 and start == 256), good[1], good[0],
               score, *(first or (-1, -1, -1)))


def save(name, header, rows, size):
    assert len(rows) == size
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    z, p, c, data = classroom(128)
    assert (z, p, c) == (8, 23, 7)
    menus, winner = selection(data)
    edges = margins(data, winner)
    later = [row for exponent in range(8, 15) for row in transfer(2**exponent, winner)]
    save("selection.csv", "R w settings best winners labelings fittable fraction once "
         "maximum occurrences", menus, 10)
    save("margins.csv", "error a b mask occupied n bin edge lower upper", edges, 3)
    save("transfer.csv", "N z primes composites rule training right_prime right_composite "
         "score wrong bin prime", later, 35)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
