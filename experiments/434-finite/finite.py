"""Compute sufficient finite preparation budgets and compare two growth scales."""
import csv
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
WORK = 1 << 640
D = Q(1, 10**16)
LO, HI = Q("0.46645"), Q("0.46646")
GLO, GHI = Q("0.000000172"), Q("0.000000173")
TARGET = Q(1, 2**45)
TIMES = [*range(90, 109), 112, 128, 160, 192, 256, 320, 512]
MISSES = []


def test(label, yes):
    if not yes:
        MISSES.append(label)


def up(q):
    return -((-q)//1)


def exp_minus(x):
    """Positive Taylor terms, eleven squarings and reciprocals."""
    assert 0 <= x <= 256
    term = total = Q(1)
    for j in range(1, 101):
        term *= x/(2048*j)
        total += term
    tail = 2*term*x/(2048*101)
    a = (total*WORK)//1
    b = up((total+tail)*WORK)
    for _ in range(11):
        a = a*a//WORK
        b = -(-b*b//WORK)
    return Q(WORK, b), Q(WORK, a)


def log_bounds(q):
    z = (q-1)/(q+1)
    assert 0 <= z < 1
    s = sum(2*z**(2*j+1)/(2*j+1) for j in range(128))
    return s, s+2*z**257/(257*(1-z*z))


TWO = log_bounds(Q(2))
SMALL = log_bounds(Q(13, 8))
THIRTEEN = tuple(3*x+y for x, y in zip(TWO, SMALL))


def assumptions():
    mu = Q(9, 8)
    b = LO+Q(1, 4)
    beta = 2*b*b-Q(1, 16)
    high = 2*(HI+Q(1, 4))**2-Q(1, 16)
    assert 1+(1+mu**2-beta)/b**2 < 4
    assert (2+high)/mu**2 < 4 and high < 1+mu**2
    assert 1/(48*mu**2)+1/mu < 1
    assert 64*25*((HI+Q(1, 4))**2+1+mu**2) < 70**2
    assert Q(140, 16) < 9 and Q(224, 8) == 28
    assert 20*HI+2*GHI < 10
    assert (8*Q(".17"))**2*(Q(41, 4)**2+28**2+mu**2) < 42**2
    assert Q(".17")+Q(1, 10**18)+128*D < Q(".171")
    assert 6*Q(".172")+3*Q(".172")**2 < Q("1.13")
    assert Q("1.13")/(2*b) < Q(".8") and 9*Q("1.13") < 11
    assert LO-GHI > Q(".46644") and LO-GHI-Q(".08") > Q(".38644")
    assert Q(11)/Q(".46644") < 24
    assert exp_minus(Q(".8")/LO)[0] > Q(1, 6)
    assert 4*TWO[1]/LO < 6
    assert 9+12*24 == 297 and 24*42 == 1008 and 24*128 == 3072
    assert Q(24, 16) == Q("1.5") and Q(7, 4)/mu == Q(14, 9)
    assert Q(".172") < Q(".19")
    assert 71*exp_minus(90*LO)[1] < Q(".01")
    assert exp_minus(96*LO)[1]/2**50 < Q(4, 10**35)
    assert Q(1, 5)*Q(1, 2)**2 >= Q(".2")**2
    assert Q(".45")*Q(".2") == Q(".09")
    assert (1+1/(4*mu))**2+1+2 < 5
    for j in (48, 50):
        err = Q(1, 2**j)
        assert 70+err < 71 and 1+err/Q(".09") < Q("1.01")
        assert 5*(70*err+err**2/2) < Q(".001")*Q(".09")**2
    assert (Q(".01")+Q(".01")**2/4)*Q("1.01")**2 < Q(".011")
    assert Q(".012") < LO/4
    assert HI/LO < Q("1.001") and log_bounds(Q(11, 9))[1] < 1
    assert 70*(Q(".55")-Q(".45")*Q(9, 11)*Q(".999")) < 13
    assert Q(14, 9)*(128*D+Q(41, 10**16))+Q(32, 10**17) < TARGET


def radius(i):
    return Q(1, 2**i) if i else Q(0)


def ticket(bound):
    lo, hi = bound
    a = up(lo*10**30)
    assert lo <= hi and a == up(hi*10**30)
    return a


def cost(i, j):
    return 297*radius(i)+Q(3, 2)*radius(j)


def handoff(b):
    return Q(14, 9)*(128*D+b)+Q(32, 10**17)


def budgets():
    rows = []
    for t in TIMES:
        u = [1008*x for x in exp_minus(Q(".46644")*(t-6))]
        v = [3072*D*x for x in exp_minus(Q(".38644")*(t-6))]
        for i in (0, 55, 56, 57, 58, 59):
            for j in (0, 48, 49, 50, 51, 52):
                b = [cost(i, j)+x+y for x, y in zip(u, v)]
                z = [handoff(x) for x in b]
                saved = [ticket(pair) for pair in (u, v, b, z)]
                passed = Q(saved[-1], 10**30) < TARGET
                assert (z[1] < TARGET and passed) or (z[0] > TARGET and not passed)
                if passed:
                    assert b[1] < Q(".001")
                rows.append((t, i, j, *saved, int(passed)))
    assert len(rows) == 936
    for j, expected in ((50, 94), (49, 97)):
        passing = [row[0] for row in rows if row[1:3] == (57, j) and row[-1]]
        print("434 i=57 j=", j, "first pass", min(passing, default=None))
        test(("first", j), min(passing, default=None) == expected)
    for t, i, j, _, _, b, z, ok in rows:
        if (t, i, j) == (96, 57, 50):
            print("434 B and Z ceilings at T=96 in units 10^-30", b, z)
            test("main", b < 41*10**14 and ok)
        if t == 96 and i == 56 and j in (51, 52):
            test(("trade", j), ok == (j == 52))
        if i == 55 or j == 48:
            test(("largest", t, i, j), not ok and handoff(cost(i, j)) > TARGET)
    return rows


def log_pair(bottom, top):
    a, b = bottom
    c, d = top
    scale = 10**9
    low = (a*scale)//1
    high = up(d*scale)
    assert a <= b < c <= d
    assert low == (b*scale)//1 and high == up(c*scale)
    return low, high


def radii():
    rows = []
    for t in sorted([94, 96, 97, 1200000]+[2**k for k in range(7, 31)]):
        def intervals(rate, add=0, sub=(0, 0)):
            return (add+(rate*t-sub[1])/TWO[1], add+(rate*t-sub[0])/TWO[0])
        p = log_pair(intervals(LO, 50), intervals(HI, 50))
        q = log_pair(intervals(LO, sub=THIRTEEN), intervals(HI, sub=THIRTEEN))
        g = log_pair(intervals(GLO), intervals(GHI))
        rows.append((t, *p, *q, *g))
        if t == 96:
            test("field bits", p[0] > 114*10**9 and p[1] < 115*10**9)
        if t <= 1200000:
            test(("short", t), g[1] < 3*10**8)
        if t < 2**22:
            test(("before", t), g[1] < 10**9)
        if t == 2**22:
            test("doubling", g[0] > 10**9)
    assert len(rows) == 28
    test("long", rows[-1][-2] > 260*10**9)
    return rows


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    assumptions()
    save("budgets.csv", "T i j u30 v30 b30 z30 pass", budgets())
    save("radii.csv", "T plo phi qlo qhi glo ghi", radii())
    print("434 misses", MISSES)
