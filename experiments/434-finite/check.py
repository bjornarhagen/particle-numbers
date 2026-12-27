"""Audit the stored finite launch and obstruction scales with rational inequalities."""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path


DIR = Path(__file__).resolve().parent
LOW = F(46645, 100000)
HIGH = F(46646, 100000)
STEP = F(1, 10**16)
UNIT = F(1, 10**30)
LIMIT = F(1, 2**45)
MISSES = []


def data(name, heading):
    with (DIR/name).open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == heading.split()
        result = [tuple(map(int, row)) for row in rows]
    assert all(len(row) == len(heading.split()) for row in result)
    return result


def exponential(x):
    """Enclose exp(-x) by alternating terms at x/4096."""
    t = F(x, 4096)
    assert 0 <= t <= F(1, 16)
    term = total = F(1)
    for i in range(1, 101):
        term *= -t/i
        total += term
    lo, hi = total-term*t/101, total
    for _ in range(12):
        assert 0 < lo <= hi <= 1
        lo = F((lo**2*2**600)//1, 2**600)
        hi = F(-((-hi**2*2**600)//1), 2**600)
    return lo, hi


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, k):
    return min(x[0]*k, x[1]*k), max(x[0]*k, x[1]*k)


def logs(z):
    s = F(0)
    for j in range(127, -1, -1):
        s = F(2, 2*j+1)+s*z*z
    base = s*z
    return base, base+2*z**257/(257*(1-z*z))


LOG2 = plus(logs(F(1, 5)), logs(F(1, 7)))
LOG13 = plus(times(LOG2, 4), times(logs(F(3, 29)), -1))


def check_constants():
    reciprocal = F(8, 9)
    mass2 = F(81, 64)
    for rate in (LOW, HIGH):
        a = rate+F(1, 4)
        shift = 2*a*a-F(1, 16)
        assert shift-rate*(rate+F(1, 2)) == a*a
        assert 0 < 1+mass2-shift < 3*a*a
        assert 2+shift < 4*mass2
        assert 25*(a*a+mass2+1)*64 < 4900
        assert 113 < 160*a
    assert reciprocal+reciprocal**2/48 < 1
    assert 70*2 < 9*16 and 224 == 28*8
    assert 20*HIGH+2*F(173, 10**9) < 10
    assert F(17*8, 100)**2*(28**2+mass2+F(41, 4)**2) < 42**2
    assert F(17, 100)+F(1, 10**18)+128*STEP < F(171, 1000)
    assert F(172, 1000)*(6+3*F(172, 1000)) < F(113, 100)
    assert 9*113 < 1100
    assert 19 > F(172, 10)
    gap = LOW-F(173, 10**9)
    assert gap > F(46644, 100000) and gap-F(2, 25) > F(38644, 100000)
    assert gap*24 > 11
    assert 6*exponential(F(4, 5)/LOW)[0] > 1
    assert 4*LOG2[1] < 6*LOW
    assert F(14, 9)*F(9, 8) == F(7, 4)
    assert 71*exponential(90*LOW)[1]*100 < 1
    assert 10**35*exponential(96*LOW)[1] < 4*2**50
    assert (1-5*F(1, 10))**2*F(2, 10) > F(1, 25)
    assert F(45, 100)/5 == F(9, 100)
    assert (1+reciprocal/4)**2+3 < 5
    for h in (F(1, 2**48), F(1, 2**50)):
        assert h < 1 and h < F(9, 10000)
        assert 5000*h*(70+h/2) < F(9, 100)**2
    assert F(101, 100)**2*(F(1, 100)+F(1, 40000)) < F(11, 1000)
    assert LOW > F(48, 1000)
    assert HIGH*1000 < 1001*LOW and logs(F(1, 10))[1] < 1
    assert 70*(55*11-45*9*F(999, 1000)) < 13*1100
    assert F(14, 9)*(128*STEP+F(41, 10**16))+F(32, 10**17) < LIMIT


def term_costs(t):
    u = times(exponential(F(46644*(t-6), 100000)), 42)
    v = times(exponential(F(38644*(t-6), 100000)), 128*STEP)
    return u, v


def check_ceil(entry, interval):
    assert (entry-1)*UNIT < interval[0] <= interval[1] <= entry*UNIT


def allowance(index):
    return F(1, 2**index) if index else F(0)


def forecast(name, passed):
    if not passed:
        MISSES.append(name)


def check_budgets(verbose):
    table = data("budgets.csv", "T i j u30 v30 b30 z30 pass")
    timeset = [*range(90, 109), 112, 128, 160, 192, 256, 320, 512]
    menu = product(timeset, (0, *range(55, 60)), (0, *range(48, 53)))
    assert len(table) == 936 and [row[:3] for row in table] == list(menu)
    additions = {t: term_costs(t) for t in timeset}
    overhead = F(32, 10**17)
    room = (LIMIT-overhead)*9/14-128*STEP
    assert 0 < room < F(1, 1000)
    for t, i, j, u, v, b, z, flag in table:
        x, y = additions[t]
        check_ceil(u, times(x, 24))
        check_ceil(v, times(y, 24))
        setting = allowance(i)
        field = allowance(j)
        base = 9*setting+2*6*(24*setting+2*field/16)
        cost = [base+12*2*(a+c) for a, c in zip(x, y)]
        check_ceil(b, cost)
        check_ceil(z, [overhead+(entry+128*STEP)*14/9 for entry in cost])
        assert flag == int(z*UNIT < LIMIT)
        assert (flag and cost[1] < room) or (not flag and cost[0] > room)
        if i == 57 and j in (49, 50):
            forecast((t, i, j), flag == (t >= (97 if j == 49 else 94)))
            if verbose and t in (93, 94, 96, 97):
                print("434 T,i,j", t, i, j, "B,Z ceilings in units 10^-30", b, z, "pass", flag)
        if (t, i, j) == (96, 57, 50):
            forecast("bound at 96", b*UNIT < 41*STEP)
        if (t, i) == (96, 56) and j in (51, 52):
            forecast((t, i, j), flag == (j == 52))
        if i == 55 or j == 48:
            forecast((t, i, j), not flag and base > room)
    if verbose:
        print("434 passing budget rows", sum(row[-1] for row in table))


def verify_tick(entry, upper, constant, target):
    near, far = (entry-1, entry) if upper else (entry, entry+1)
    assert plus(times(LOG2, F(near, 10**9)), constant)[1] < target
    assert plus(times(LOG2, F(far, 10**9)), constant)[0] > target


def check_radii(verbose):
    rows = data("radii.csv", "T plo phi qlo qhi glo ghi")
    timeset = sorted([94, 96, 97, 1200000]+[1 << i for i in range(7, 31)])
    assert len(rows) == 28 and [r[0] for r in rows] == timeset
    for t, a, b, c, d, x, y in rows:
        for which in (0, 1):
            limit = (LOW, HIGH)[which]*t
            verify_tick((a, b)[which], which, times(LOG2, -50), limit)
            verify_tick((c, d)[which], which, LOG13, limit)
            verify_tick((x, y)[which], which, (0, 0), F((172+which)*t, 10**9))
        if t == 96:
            forecast("P at T=96", 114*10**9 < a < b < 115*10**9)
        if t <= 1200000:
            forecast(("G", t), y < 300000000)
        if t < 2**22:
            forecast(("G below one", t), y < 10**9)
        else:
            forecast(("G above one", t), x > 10**9)
        if verbose and t in (96, 1200000, 2**22, 2**30):
            print("434 T", t, "P, Q, G bounds in units 10^-9", a, b, c, d, x, y)
    forecast("last", rows[-1][-2] > 260*10**9)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    options = cli.parse_args()
    check_constants()
    check_budgets(options.details)
    check_radii(options.details)
    print("434 verified rational constants, 936 budgets and 28 scales")
    print("434 misses", MISSES)
