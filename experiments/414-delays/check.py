"""Check the squared mean, five rates and every timing and overlap interval."""
import argparse
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent
HOLE = 10**38
UNIT = 10**48
LAG = 10**10
PREC = 10**80


def read(name, heading, count):
    data = (ROOT/name).read_bytes()
    lines = data.decode("ascii").splitlines()
    assert lines[0] == heading and len(lines) == count+1
    rows = [tuple(map(int, line.split(","))) for line in lines[1:]]
    assert all(len(vals) == heading.count(",")+1 for vals in rows)
    audit = [heading]+[",".join(map(str, vals)) for vals in rows]
    assert data == ("\n".join(audit)+"\n").encode("ascii")
    return rows


def integer_root(value, upper):
    lo, hi = 0, value+1
    while hi > lo+1:
        test = (lo+hi)//2
        if test**2 <= value:
            lo = test
        else:
            hi = test
    assert lo**2 <= value < hi**2
    return hi if upper and lo**2 != value else lo


def mean_above(n, upper):
    # The lower endpoint of delta needs an upper bound on the larger mean.
    x = n*(PREC//HOLE)
    y = PREC+x//2
    for _ in range(20):
        geom = integer_root(x*y, upper)
        arith = (x+y+2*geom+(3 if upper else 0))//4
        x, y = geom, arith
        if (upper and 32*y < PREC) or (not upper and 32*x > PREC):
            return
    raise ArithmeticError("not a strict squared mean enclosure")


def adjacent(v, x, upper, shift=None):
    p, q = (v-1, v) if upper else (v, v+1)
    lo, hi = Q(p, UNIT), Q(q, UNIT)
    if shift is not None:
        assert lo+shift > 0
        lo, hi = (lo+shift)**2, (hi+shift)**2
    if upper:
        assert lo < x <= hi
    else:
        assert lo <= x < hi


def check_rate(row, endpoints):
    i, a, b, yl, yr, u, v = row
    assert (a, b) == ((0, 0) if i < 3 else endpoints)
    assert 0 < yl < yr and 1 < u < v
    for side, value in enumerate((yl, yr)):
        if i in (1, 2):
            integers = ((2276049542, 2276003154), (6840887334, 6840840672))
            square = Q(integers[i-1][side]**2, 2**70)
            low = 2*square
            top = 1-square-Q(1-side, 2000000)
            assert 0 < low < top
            adjacent(value, (top-low)**2+low*top, side, (top+low)/2)
        elif i in (3, 4):
            z = Q((a, b)[side if i == 4 else 1-side], HOLE)
            adjacent(value, (2+(z if i == 4 else -z))/4, side)
        else:
            z = Q((a, b)[side], HOLE)
            adjacent(value, 4-3*(1-z/2)*(1+z/2), side, 1)
        r = (u, v)[side]
        left, right = r-side, r-side+1
        f = left*(2*left+UNIT)
        g = right*(2*right+UNIT)
        if side:
            assert f < 2*UNIT*value <= g
        else:
            assert f <= 2*UNIT*value < g
    return Q(u, UNIT), Q(v, UNIT)


def rates(misses):
    rows = read("rates.csv", "mode,dlo38,dhi38,ylo48,yhi48,mulo48,muhi48", 5)
    assert [row[0] for row in rows] == list(range(1, 6))
    a, b = rows[-1][1:3]
    assert 0 < a < b < HOLE//10**6 and a+1 == b
    mean_above(a, True)
    mean_above(b, False)
    if not (3*10**31 < a and b < 32*10**30):
        misses.append("delta")
    values = [check_rate(row, (a, b)) for row in rows]
    windows = ((49, 50, 100), (43, 44, 100), (4999999, 5000000, 10**7),
               (5000000, 5000001, 10**7), (6, 8, 10**14))
    for i, (p, q, s) in enumerate(windows):
        lo, hi = values[i]
        if not p < s*lo < s*hi < q:
            misses.append(("rate", i+1))
        for k in range(i):
            if not (values[k][0] > hi or values[k][1] < lo):
                misses.append(("separation", k+1, i+1))
    slow, fast, real = values[2:]
    if fast[1]/slow[0] >= Q(1000001, 1000000):
        misses.append("angular ratio")
    if not (slow[0] > 6*10**12*real[1] and slow[1] < 8*10**12*real[0]):
        misses.append("real ratio")
    return values


def readings(values, misses):
    rows = read("readings.csv", "mode,j,lo10,hi10,first,second,coarse,fine", 45)
    tiny = Q(1, 2**256)
    low = sum(Q(1, k*2**k) for k in range(1, 257))
    high = low+tiny
    cutoff = 10*low/max(u for _, u in values)
    if cutoff <= Q(69, 5):
        misses.append("later multiples")
    base = ((140, 142), (160, 161), (138, 139), (138, 139),
            (9*10**14, 11*10**14))
    for index, (i, j, a, b, m, n, _, _) in enumerate(rows):
        assert (i-1, j-1) == divmod(index, 9)
        r, s = values[i-1]
        assert 0 < a <= b
        assert a <= j*LAG*low/s <= j*LAG*high/s < a+1
        assert b-1 < j*LAG*low/r <= j*LAG*high/r <= b
        if m == n == 0:
            assert ((a+LAG-1)//LAG)*LAG <= b
            misses.append(("sample", i, j))
        else:
            assert m+1 == n and m*LAG < a <= b < n*LAG
        if j == 1:
            l, u = base[i-1]
            if not l*LAG < 100*a <= 100*b < u*LAG:
                misses.append(("first", i))
        if j < 9 and i < 5 and b >= 129*10**9:
            misses.append(("short bound", i, j))
    return rows


def overlaps(rows, misses):
    for pos, radius in ((6, 50000000), (7, 100)):
        left = sorted(r[2]-radius for r in rows)
        right = sorted(r[3]+radius for r in rows)
        for row in rows:
            i, j, a, b = row[:4]
            count = bisect_right(left, b+radius)-bisect_left(right, a-radius)
            assert row[pos] == count
            angular = pos == 6 and 3 <= i <= 4
            if count != 1+int(angular):
                misses.append(("overlap count", i, j, pos))
            if angular and i == 3:
                c, d = rows[27+j-1][2:4]
                if c-radius > b+radius or a-radius > d+radius:
                    misses.append(("angular pair", j))
    margin = min(max(c-b, a-d) for _, j, a, b, *_ in rows if j == 9
                 for _, k, c, d, *_ in rows if k < 9) - LAG//100
    if margin <= 0:
        misses.append("ninth comparison")
    return margin


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    misses = []
    values = rates(misses)
    rows = readings(values, misses)
    margin = overlaps(rows, misses)
    if details:
        for i, (lo, hi) in enumerate(values):
            print("mode, rate in 1e-48, first delay in 1e-10", i+1,
                  int(lo*UNIT), int(hi*UNIT), *rows[9*i][2:4])
        print("ninth comparison clearance in 1e-10", margin)
        print("closest angular clearance at fine tolerance in 1e-10",
              min(rows[i][2]-rows[i+9][3]-200 for i in range(18, 27)))
    print("414 checked", len(values), "rates and", len(rows), "readings")
    print("414 misses", misses)


if __name__ == "__main__":
    main()
