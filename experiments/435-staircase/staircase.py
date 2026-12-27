"""435. Build exact error thresholds from harmonic interpolation weights."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
FRONT = "d r part xn xd yn yd mask wn wd P at inside"
STAGE = "d r candidates slopes active touches startn startd endn endd lastn lastd"


def candidate(indices, r):
    c = {}
    for i, l in enumerate(indices):
        c[l] = F(1, l)*prod(F(k*k, k*k-l*l) for k in indices if k != l)
        assert (-1)**i*c[l] > 0
    product = prod(l*l for l in indices)
    size = len(c)
    for j in range(size+1):
        target = int(j == 0) if j < size else (-1)**(size-1)*product
        assert sum(c[l]*l**(2*j+1) for l in c) == target
    w = sum(map(abs, c.values()))
    p = product if size == r else 0
    mask = sum(1 << (l-1) for l in indices)
    return mask, (-p/w, 1/w, w, p)


def envelope(lines):
    # Keep the top intercept at each slope. Revisit all masks for ties.
    highest = {}
    for m, b, _, _ in lines.values():
        highest[m] = max(b, highest.get(m, b))
    stack = []
    for m, b in sorted(highest.items()):
        while stack:
            start, left, base = stack[-1]
            x = (base-b)/(m-left)
            if start is None or x > start:
                break
            stack.pop()
        stack.append((x if stack else None, m, b))
    while len(stack) > 1 and stack[1][0] <= 0:
        stack.pop(0)
    stack[0] = F(0), *stack[0][1:]
    return stack


def leaders(lines, x, y):
    equal = []
    for mask, (m, b, _, _) in lines.items():
        assert m*x+b <= y
        if m*x+b == y:
            equal.append(mask)
    assert equal
    return sorted(equal)


def harmonic(d):
    return sum(F(1, i) for i in range(1, d+1))


def edge(d, r, pieces, lines):
    last = pieces[-1][0]
    if r == 1:
        g = d*d//4
        assert last == F(1, d*d-g)
        assert pieces[-1][2] == F(d*g, d*d-g)
        assert len(pieces) == d//2+2
        for i, (x, m, b) in enumerate(pieces[:-1]):
            l = d-i
            assert (m, b) == (-l**3, l)
            assert x == (F(1, 3*l*l+3*l+1) if i else 0)
        for i, k in combinations(range(1, d+1), 2):
            mask = 2**(i-1)+2**(k-1)
            assert lines[mask][2] == F(k, i*(k-i))-F(1, k)
    if r == d-1:
        w = harmonic(d)
        den = factorial(d)**2*w
        assert last == d/den and pieces[-1][2] == 1/w
        assert pieces[-2][1:] == lines[2**r-1][:2]
        for k in range(1, d+1):
            mask = (2**d-1) ^ (1 << (k-1))
            m, b = lines[mask][:2]
            top = sum(F(2*comb(2*d, d-l), l*comb(2*d, d))*(k*k-abs(k*k-l*l))
                      for l in range(1, d+1))
            assert (1/w-b)/m == top/den
            assert top <= d and (top == d) == (k == d)
    if r == d:
        assert len(pieces) == 2 and last == F(1, factorial(d)**2)
        assert pieces[0][2] == 1/harmonic(d) and pieces[-1][2] == 0
    if (d, r) in ((2, 1), (3, 1), (3, 2)):
        known = {
            (2, 1): [(0, -8, 2), (F(1, 7), -1, 1), (F(1, 3), 0, F(2, 3))],
            (3, 1): [(0, -27, 3), (F(1, 19), -8, 2), (F(1, 7), 0, F(6, 7))],
            (3, 2): [(0, F(-54, 7), F(6, 7)), (F(2, 53), F(-8, 3), F(2, 3)),
                     (F(1, 22), 0, F(6, 11))],
        }
        assert pieces == known[d, r]
    if d == 3 and r in (1, 2):
        assert lines[5][2] == lines[6][2] == F(7, 6)
        assert (lines[5][3], lines[6][3]) == ((9, 36) if r == 2 else (0, 0))


def fraction(x):
    return x.numerator, x.denominator


def names(masks):
    return " ".join(map(str, masks))


def curve(d, r, height, rows):
    lines = {0: (F(0), F(0), F(0), 0)}
    for count in (r, r+1):
        for indices in combinations(range(1, d+1), count):
            mask, row = candidate(indices, r)
            assert mask not in lines
            lines[mask] = row
    assert len(lines)-1 == comb(d+1, r+1) <= 462
    pieces = envelope(lines)
    edge(d, r, pieces, lines)
    assert pieces[0][0] == 0 and pieces[0][2] == height
    assert all(line[0] <= 0 for line in lines.values()) and pieces[-1][1] == 0
    active = set()
    endpoints = set()
    for index, (x, m, b) in enumerate(pieces):
        y = m*x+b
        if index:
            old, prev, base = pieces[index-1]
            assert old < x and prev < m and prev*x+base == y
            assert prev*old+base > y
        assert y >= 0
        mid = (pieces[index+1][0]+x)/2 if index+1 < len(pieces) else x+1
        at = leaders(lines, x, y)
        inside = leaders(lines, mid, m*mid+b)
        assert all(lines[i][:2] == (m, b) and i in at for i in inside)
        endpoints.update(at)
        active.update(inside)
        mask = inside[0]
        w, p = lines[mask][2:]
        rows.append((d, r, index+1, *fraction(x), *fraction(y), mask,
                     *fraction(w), p, names(at), names(inside)))
    end = pieces[-1][2]
    assert 0 <= end < height
    result = (d, r, len(lines)-1, len(pieces)-1, len(active-{0}),
              len(endpoints-active-{0}), *fraction(height), *fraction(end),
              *fraction(pieces[-1][0]))
    return result, end


def write(path, header, rows):
    with (ROOT/path).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def forecasts(rows):
    # Read the representative masks and all interior ties from the rows.
    curves = {}
    for d, r, part, xn, xd, yn, yd, mask, wn, wd, p, at, inside in rows:
        curves.setdefault((d, r), []).append((mask, list(map(int, inside.split()))))
    reports = {}

    def record(name, case, valid):
        total, missed = reports.setdefault(name, (0, []))
        if not valid:
            missed.append(case)
        reports[name] = total+1, missed

    for key, parts in curves.items():
        d, r = key
        masks = [m for m, ties in parts[:-1]]
        record("unique", key, all(len(ties) == 1 for m, ties in parts[:-1]))
        if len(masks) > 1:
            moves = []
            for a, b in zip(masks, masks[1:]):
                lost, gained = a & ~b, b & ~a
                moves.append(gained > 0 and gained & (gained-1) == 0 and lost == 2*gained)
            record("one move", key, all(moves))
        if r < d:
            record("drop largest", key, any(m-masks[-1] == 2**(m.bit_length()-1)
                                             for m in parts[-1][1]))
        if d >= 4 and r == 2:
            record("more slopes", key, len(parts) > len(curves[d, 1]))
    for name, (total, missed) in reports.items():
        print(name, "hits", total-len(missed), "misses", len(missed), missed)


def main():
    stages, edges = [], []
    for d in range(1, 11):
        y = F(d)
        for r in range(1, d+1):
            row, y = curve(d, r, y, edges)
            stages.append(row)
        assert y == 0
    assert len(stages) == 55 and len(edges) == sum(row[3]+1 for row in stages)
    forecasts(edges)
    write("stages.csv", STAGE, stages)
    write("frontiers.csv", FRONT, edges)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
