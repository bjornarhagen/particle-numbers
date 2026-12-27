"""Bound both standing-wave ratios and the adjacent powers giving comparable exits."""
import csv
import hashlib
from fractions import Fraction as F
from math import ceil, floor
from pathlib import Path


HERE = Path(__file__).resolve().parent
R = 10**20
U = 10**48
MISSES = []


def rates():
    path = HERE/"rates.csv"
    if not path.is_file():
        path = HERE.parent/"414-delays"/"rates.csv"
    payload = path.read_bytes()
    assert hashlib.sha256(payload).hexdigest() == (
        "775af77e80858f03335b72007292ce951f56e705cce6cc52c57e9141fb84f0e9")
    records = csv.reader(payload.decode("ascii").splitlines())
    assert next(records) == "mode dlo38 dhi38 ylo48 yhi48 mulo48 muhi48".split()
    table = [tuple(map(int, row)) for row in records]
    assert [row[0] for row in table] == list(range(1, 6))
    assert all(len(row) == 7 and 0 < row[-2] < row[-1] for row in table)
    return {row[0]: (F(row[-2], U), F(row[-1], U)) for row in table}


def save(name, header, table, length):
    assert len(table) == length
    with (HERE/name).open("w", newline="", encoding="ascii") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header.split())
        for row in table:
            assert all(type(x) is int for x in row) and len(row) == len(header.split())
            writer.writerow(row)


def check(label, result):
    if not result:
        MISSES.append(label)


def ratios(case, slow, fast, data):
    a, b = data[slow], data[fast]
    left = floor(R*b[0]/a[1])
    right = ceil(R*b[1]/a[0])
    lo, hi = F(left, R), F(right, R)
    assert 1 < lo <= hi
    n = floor(lo)
    d = floor(1/(lo-1))+1
    check((case, "order"), n < lo <= hi < n+1)
    check((case, "halvings"), (d-1)*(hi-1) < 1 < d*(lo-1))
    check((case, "separation"), min(lo-n, n+1-hi) > F(1, 10**8))
    gap = [min((n+1)*x, x+y, 2*y)-y for x in a for y in b]
    lower, upper = min(gap)*U, max(gap)*U
    assert lower.denominator == upper.denominator == 1
    check((case, "gap"), 0 < lower <= upper < U*a[0])
    if not case:
        check("real ratio", 710*10**10 < lo <= hi < 712*10**10)
        check("real n", n > 7*10**12)
        check("real D", d == 1)
    else:
        check("imaginary ratio", F("1.00000020") < lo <= hi < F("1.00000021"))
        check("imaginary n", n == 1)
        check("imaginary D", 4800000 < d < 5000000)
    return case, slow, fast, left, right, n, d, int(lower), int(upper)


def balance(row, j):
    case, _, _, left, right, *_ = row
    k = 2**j
    lo, hi = F(k*left, R), F(k*right, R)
    m = floor(lo)
    near = floor(lo+F(1, 2))
    check((case, j, "pair"), m < lo <= hi < m+1)
    check((case, j, "nearer"), near-F(1, 2) < lo <= hi < near+F(1, 2))
    if case == 0:
        check((case, j, "lower exponent"), m > 6*10**12*k)
    else:
        check((case, j, "nearest forecast"), near == k+max(0, j-21))
    return case, j, k, m, m+1, near, k*left-R*near, k*right-R*near


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    data = rates()
    scales = [ratios(0, 5, 3, data), ratios(1, 3, 4, data)]
    powers = [balance(row, j) for row in scales for j in range(25)]
    save("ratios.csv", "case slow fast lo20 hi20 n double gaplo48 gaphi48", scales, 2)
    save("balance.csv", "case j k first second nearer errlo20 errhi20", powers, 50)
    print("420 compared", len(scales), "pairs of rates and", len(powers), "settings")
    print("420 misses", MISSES)


if __name__ == "__main__":
    main()
