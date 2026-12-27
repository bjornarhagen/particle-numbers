"""451. Check open integer intervals and the signs of two sine factors."""
import argparse
import csv
from math import isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
W = 10**60
LIMIT = 46368
ROOT = isqrt(5*W*W)
# The squared meeting rate denominator below has error <7 in W units
# and is >10W. Irrational displacements are <50000 turns. Taking the
# square root changes the displacement by <50000 ticks, plus one for
# the integer floor. Multiplying by two, adding a reference, endpoint
# tests, folded distances, divisions by 2L>2 and rounding the tie
# position cost less than 10^7 ticks altogether. Use 10^10 throughout.
DELTA = 10**10


def load(file, fields):
    with (BASE/file).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        return [tuple(int(v) for v in row) for row in reader]


def fib_pair(n):
    upper = (n*(ROOT-W+1)+W)//(2*W)
    m = (n*(ROOT-W)+W)//(2*W)
    assert upper == m
    while 0 < m <= n:
        n, m = m, n-m
    return (n, m) == (1, 0)


def displace(square, offset):
    den = (5+offset*offset)*W + 2*offset*ROOT
    assert den > 10*W
    return isqrt(4*square*W**3//den)


def inside(z, radius):
    """Is an integer strictly inside an open interval?"""
    return (z-radius)//W+1 <= (z+radius-1)//W


def decide(z, radius, tie):
    if tie:
        # In coefficients of 1 and √5 the product is
        # (3−√5)(−1+√5) = −8+4√5.
        assert (3*(-1)-5, 3+1) == (-8, 4)
        assert abs(z-radius) <= DELTA and 0 < z+radius < W-DELTA
        return False
    narrow = inside(z, radius-DELTA)
    wide = inside(z, radius+DELTA)
    assert narrow == wide, ("open interval", z, radius)
    return narrow


def near(z):
    return abs(z-W*((z+W//2)//W))


def scale(z):
    low = (z-DELTA)//10**45
    assert (z+DELTA)//10**45 == low
    return low


def audit(speed, targets, report):
    offset = {4: 1, 8: 3}[speed]
    first = displace(1, offset)
    rounded = (1000*first+W//2)//W
    assert rounded == {4: 618, 8: 382}[speed]
    rows, changed = [], [[0]*5 for _ in range(7)]
    best = [None]*4
    issues = []

    def forecast(name, ok):
        if not ok:
            issues.append((speed, name))

    def consider(index, cost, n):
        old = best[index]
        if old is not None:
            assert abs(cost-old[0]) > 2*DELTA, ("open minimum", index, n)
        if old is None or cost < old[0]:
            best[index] = (cost, n)

    def check_case(mode, got, n, is_term):
        record = changed[mode]
        record[0] += got
        if got != is_term:
            slot = 1 if is_term else 2
            record[slot] += 1
            record[slot+2] = record[slot+2] or n
        if mode == 0:
            forecast(("angle", n), got == is_term)
        elif mode == 1:
            forecast(("rational", n), got == (n % 2 == 0 or n == 1))
        elif mode == 2 and n in (500, 6765):
            forecast(("rounded", n), got == (n == 500))
        elif mode == 3 and n in (6765, 6766):
            forecast(("without reference", n), got == (n == 6766))
        elif mode == 4 and n == (10946 if speed == 4 else 6765):
            forecast(("later", n), not got)
        elif mode == 5 and n == 5473:
            forecast(("double", n), got)
        elif mode == 6:
            forecast(("bias", n), got)

    lights = 0
    stops = {m: j for j, m in enumerate(targets, 2) if j >= 10}
    for n in range(1, LIMIT+1):
        square = n*n+1
        L = isqrt(square*W*W)
        v = near(L)
        z = displace(square, offset)
        x = near(z)
        target = n in targets
        for i, point in enumerate([z, L//2, rounded*L//1000, z-first, z+L, 2*z, z+W//4]):
            radius = 2*(v if i != 6 else near(L+W//4))
            tie = speed == 8 and i == 3 and n == 2
            check_case(i, decide(point, radius, tie), n, target)

        # cos(2πz)−cos(4πL) = −2 sin(π(z+2L)) sin(π(z−2L)).
        a, b = z+2*L, z-2*L
        assert near(a) > DELTA and near(b) > DELTA
        lit = (a//W+b//W) % 2
        lights += lit
        forecast(("lamp", n), lit == (target and (n != 1 or speed == 4)))
        # Project the two folded observations onto (2t,t) in max norm.
        # The minimum is where the two opposite errors balance, unless
        # that point lies beyond the upper end of the tie segment.
        t = min((x+v)//3, W//4)
        cost = max(abs(x-2*t), abs(v-t))
        consider(0, cost, n)
        consider(1, cost*W//(2*L), n)
        if speed == 4:
            error = min(near(a), near(b))//3
            consider(2, error, n)
            consider(3, error*W//(2*L), n)
        if n in stops:
            j = stops[n]
            (da, na), (dt, nt) = best[:2]
            if speed == 4:
                for i in (0, 1):
                    forecast(("lamp tie", j, i), abs(best[i][0]-best[i+2][0]) < DELTA
                             and best[i][1] == best[i+2][1])
            prev = targets[j-3]
            forecast(("smallest angle", j),
                     na == (prev if (j+offset//2) % 2 == 0 else n))
            forecast(("smallest time", j), nt == (prev if speed == 4 and j % 2 == 0 else n))
            forecast(("angle total", j), changed[0][0] == j-1)
            forecast(("lamp total", j), lights == j-1-(speed == 8))
            rows.append((speed, j, n, changed[0][0], lights, scale(x), scale(v),
                         scale(da), na, scale(dt), nt))
    controls = [(speed, mode, *record) for mode, record in enumerate(changed)]
    if report:
        print("Last range", rows[-1])
        print("Controls", controls)
    return rows, controls, issues


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    verbose = cli.parse_args().details
    targets = [i for i in range(1, LIMIT+1) if fib_pair(i)]
    assert len(targets) == 23 and targets[-1] == LIMIT
    tables, others, missed = [], [], []
    for k in (4, 8):
        rows, controls, issues = audit(k, targets, verbose)
        tables.extend(rows)
        others.extend(controls)
        missed.extend(issues)
    assert len(tables) == 30 and len(others) == 14
    assert tables == load("tests.csv", "k j M hits light x v A nA T nT")
    assert others == load("controls.csv", "k mode yes missed extra first_miss first_extra")
    print("451 checked", len(tables), "ranges and", len(others), "controls through", LIMIT)
    print("Forecast misses", len(missed), missed[:40])


if __name__ == "__main__":
    main()
