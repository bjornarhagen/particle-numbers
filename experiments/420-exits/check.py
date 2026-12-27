"""Audit the integer decisions in 420 using cross-products and adjacent endpoints."""
import argparse
import hashlib
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID = 10**20


def records(data, header, count):
    lines = data.decode("ascii").splitlines()
    assert len(lines) == count+1 and lines[0] == header
    rows = [tuple(map(int, s.split(","))) for s in lines[1:]]
    assert all(len(r) == header.count(",")+1 for r in rows)
    rebuilt = [header]+[",".join(map(str, r)) for r in rows]
    assert data == ("\n".join(rebuilt)+"\n").encode("ascii")
    return rows


def bounds():
    path = BASE/"rates.csv"
    if not path.exists():
        path = BASE.parent/"414-delays"/"rates.csv"
    src = path.read_bytes()
    assert hashlib.sha256(src).hexdigest() == (
        "775af77e80858f03335b72007292ce951f56e705cce6cc52c57e9141fb84f0e9")
    rows = records(src, "mode,dlo38,dhi38,ylo48,yhi48,mulo48,muhi48", 5)
    for i, row in enumerate(rows, 1):
        assert row[0] == i and 0 < row[5] < row[6]
    return [row[5:] for row in rows]


def check_rates(data, rows, misses):
    for case, row in enumerate(rows):
        i, slow, fast, l, h, n, d, low, high = row
        assert i == case and (slow, fast) == ((5, 3), (3, 4))[case]
        a0, a1 = data[slow-1]
        b0, b1 = data[fast-1]
        assert GRID < l <= h
        assert l*a1 <= GRID*b0 < (l+1)*a1
        assert (h-1)*a0 < GRID*b1 <= h*a0
        assert n*GRID <= l < (n+1)*GRID
        assert (d-1)*(l-GRID) <= GRID < d*(l-GRID)
        assert low == (n+1)*a0-b1 and high == (n+1)*a1-b0
        if not n*GRID < l <= h < (n+1)*GRID:
            misses.append((i, "order"))
        if (d-1)*(h-GRID) >= GRID:
            misses.append((i, "doubling"))
        if l-n*GRID <= 10**12 or (n+1)*GRID-h <= 10**12:
            misses.append((i, "integer margin"))
        if not 0 < low <= high < a0:
            misses.append((i, "remainder exponent"))
        if i == 0:
            if l <= 7100*10**29 or h >= 7120*10**29:
                misses.append("real rates")
            if n <= 7000000000000:
                misses.append("real order")
            if d != 1:
                misses.append("real doubling")
        else:
            if l-GRID <= 20*10**12 or h-GRID >= 21*10**12:
                misses.append("imaginary rates")
            if n != 1:
                misses.append("imaginary order")
            if not 48*10**5 < d < 50*10**5:
                misses.append("imaginary doubling")


def check_powers(rows, powers, misses):
    for index, (i, j, k, a, b, m, low, high) in enumerate(powers):
        assert (i, j) == divmod(index, 25) and k == 1 << j
        left, right = (k*x for x in rows[i][3:5])
        assert a*GRID <= left < b*GRID and b-a == 1
        assert m in (a, b) and (low, high) == (left-m*GRID, right-m*GRID)
        assert -GRID <= 2*low < GRID
        if not (left > a*GRID and right < b*GRID):
            misses.append((i, j, "adjacent"))
        # Distance at both ends for the choices and their immediate neighbors.
        for t in (left, right):
            if [abs(t-r*GRID) < GRID for r in (a-1, a, b, b+1)] != [False, True, True, False]:
                misses.append((i, j, "distance", t))
        if not -GRID < 2*low <= 2*high < GRID:
            misses.append((i, j, "nearest"))
        if i == 0 and a <= 6000000000000*k:
            misses.append((i, j, "small M"))
        if i == 1 and m-k != {22: 1, 23: 2, 24: 3}.get(j, 0):
            misses.append((i, j, "nearest M"))


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--details", action="store_true")
    details = args.parse_args().details
    data = bounds()
    rows = records((BASE/"ratios.csv").read_bytes(),
                   "case,slow,fast,lo20,hi20,n,double,gaplo48,gaphi48", 2)
    powers = records((BASE/"balance.csv").read_bytes(),
                     "case,j,k,first,second,nearer,errlo20,errhi20", 50)
    misses = []
    check_rates(data, rows, misses)
    check_powers(rows, powers, misses)
    if details:
        for i, _, _, a, b, n, d, l, h in rows:
            print("case, ratio in 1e-20, order and doubling", i, a, b, n, d)
            print("gap in 1e-48", l, h)
            print("largest absolute nearest error in 1e-20",
                  max(abs(t) for row in powers if row[0] == i for t in row[-2:]))
    print("420 verified both ratios and all 50 pairs of exponents")
    print("420 misses", misses)


if __name__ == "__main__":
    main()
