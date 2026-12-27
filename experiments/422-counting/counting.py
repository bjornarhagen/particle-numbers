"""Tabulate local polynomial contacts and bounds using the verified standing rates."""
import csv
import hashlib
from fractions import Fraction as F
from math import ceil, floor, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
ORDERS = (1, 2, 3, 8, 16, 0)
R = 10**20
MISSES = []


def test(label, passed):
    if not passed:
        MISSES.append(label)


def ratios():
    path = HERE/"ratios.csv"
    if not path.is_file():
        path = HERE.parent/"420-exits"/"ratios.csv"
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == (
        "c84911bf5a4829a0b8d6529c6b4301b271fb674d02a9b5022438dddb9bd6fdff")
    table = csv.reader(data.decode("ascii").splitlines())
    assert next(table) == "case slow fast lo20 hi20 n double gaplo48 gaphi48".split()
    rows = [tuple(map(int, row)) for row in table]
    assert [row[:3] for row in rows] == [(0, 5, 3), (1, 3, 4)]
    for i, _, _, l, h, n, _, _, _ in rows:
        a, b = F(l, R), F(h, R)
        assert 1 < a <= b and floor(a) == n
        test((i, "integer part"), n < a <= b < n+1)
        yield i, a, b, n


def contact(d, case):
    def value(x):
        if case == 3:
            return prod(x-j for j in range(1, d+1))
        return x**d+(0, -1, 1)[case]

    if case == 0:
        roots = {0: d}
    elif case in (1, 2):
        roots = {x: 1 for x in (-1, 1) if value(x) == 0}
    else:
        roots = {x: 1 for x in range(1, d+1)}
    assert all(-d-1 < x < d+1 and value(x) == 0 for x in roots)
    left, right = value(-d-1), value(d+1)
    assert left and right
    changed = sum(k % 2 for k in roots.values())
    total = sum(roots.values())
    test((d, case, "parity"), changed % 2 == d % 2 == int(left*right < 0))
    if case == 0:
        test((d, case, "unsplit"), len(roots) == 1 and total == d)
    elif case == 3:
        test((d, case, "split"), changed == total == d)
    else:
        target = 1 if d % 2 else 2*(2-case)
        test((d, case, "shift"), changed == total == target)
    return (d, case, left//abs(left), right//abs(right),
            len(roots), total, changed, sum(roots))


def scales(case, lo, hi, n):
    ties = []
    small = 0
    for p in ORDERS:
        for q in ORDERS:
            if not (p or q):
                continue
            label = (case, p, q)
            d = min(filter(None, (p, q)))
            degrees = [x-1 for x in (p*(n+2), 2*q) if x]
            degree = min(degrees)
            if len(degrees) == 2 and degrees[0] == degrees[1]:
                ties.append((p, q))
            small += degree == 2*d-1
            a, b = [min(filter(None, (p*x, F(q)))) for x in (lo, hi)]
            assert (R*a).denominator == (R*b).denominator == 1
            k = floor(64*a)+1
            test((label, "resolution"), k-1 <= 64*a <= 64*b < k)
            if case:
                test((label, "imaginary K"), k == 64*d+1)
            elif q:
                test((label, "real K"), k == 64*q+1)
            else:
                test((label, "large K"), k > 4*10**14)
            yield (case, p, q, d, degree, 2*degree**3, int(R*a), int(R*b),
                   floor(10**30/b), ceil(10**30/a), k)
    test((case, "minimum degree"), small == 20)
    test((case, "ties"), ties == ([(2, 3)] if case else []))


def save(file, header, rows, length):
    fields = header.split()
    assert len(rows) == length
    with (HERE/file).open("w", newline="", encoding="ascii") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            assert len(row) == len(fields) and all(type(x) is int for x in row)
            writer.writerow(row)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    split = [contact(d, i) for d in range(1, 17) for i in range(4)]
    windows = [row for bounds in ratios() for row in scales(*bounds)]
    save("contacts.csv", "d case left right distinct total changes sum", split, 64)
    save("scales.csv", "case dp dq d D factor wlo20 whi20 invlo30 invhi30 K", windows, 70)
    print("422 compared", len(split), "contacts and", len(windows), "standing bounds")
    print("422 misses", MISSES)


if __name__ == "__main__":
    main()
