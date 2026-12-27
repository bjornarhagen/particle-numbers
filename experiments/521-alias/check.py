"""521. Primitive differences and independent phase-center replay."""
import argparse
import csv
from fractions import Fraction as Q
from math import factorial, gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 1 << 330
TINY = Q(1, 10**60)


def arc(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(185))


def damp(t):
    assert 0 < t < 4 and factorial(121) > GRID*2**122
    v = total = GRID
    for j in range(1, 121):
        v = (v*t)//(2*j)
        total += v
    return Q(GRID, total)


PI = Q((4*GRID*(arc(2)+arc(3)))//1, GRID)
T = 5*PI/4
F = damp(T)


def margins():
    assert Q("3.14159") < PI-TINY < PI+TINY < Q("3.14160")
    assert Q(".14") < F-TINY < F+TINY < Q(".141")
    # tau*sqrt(k)<128. Lower time per stretched peak exceeds 3.14/k.
    K = 4000000
    assert 19*2000 < Q("19.8")*2000-4
    assert Q("40.5")+Q(4, 2000) < Q("40.51")
    assert Q("40.51")*Q("3.1416") < 128*(1-Q(1, 4*K))
    assert T+Q(128, 2000)+Q(9, K) < 4
    assert Q("3.14159")/(1+Q(1, 4*K))-Q("7.56")/(19*K) > Q("3.14")
    assert Q("1.001")*(Q("7.56")+Q(128**2, 31*2000))/Q("3.14")+Q(12, 19) < Q("3.3")
    assert Q("19.8")*2000-4 > 1979*20
    assert Q("7.56")*Q("1.001")/(Q("19.79")*Q("3.14"))+(Q(7, K)+Q(64, 2000))/4 < Q(".132")
    assert Q("1.001")*Q("3.78")/2000+Q(2, K) < Q(".002")
    assert Q("3.3")*2*10 < 2000
    cost = Q(".141")*Q("3.96")*(Q("3.142")*8*Q("1.001")/20+Q(8, 2000))
    assert cost < Q(".71")


def down(x, scale):
    z = (scale*(x-TINY))//1
    assert z == (scale*(x+TINY))//1
    return z


def shapes():
    sets = []
    for radius in (1, 2):
        square = [(u, v) for u in range(-radius, 1+radius)
                  for v in range(-radius, 1+radius)]
        diamond = [(u, v) for u, v in square if abs(u)+abs(v) <= radius]
        sets.extend((diamond, square))
    return sets


def test(a, b, index, shape):
    positions = [u*b-(u+v)*a for u, v in shape]
    gap = min(abs(x-y) for i, x in enumerate(positions) for y in positions[:i])
    blocked = [b <= 2, max(a, b-a) <= 2, b <= 4, max(a, b-a) <= 4][index]
    assert (gap == 0) == blocked
    if not blocked:
        assert 10**7*gap*gap >= 110*b*b
    return (a, b, 1+index, len(shape), len(set(positions)), gap, int(not blocked))


def triple(a, b, pattern, other):
    m = b*81920
    q = max(1, m*a//b)
    n0 = m*m//160
    prop = Q(a, b)
    code = pattern[0]*(1-prop)-pattern[1]*prop
    assert code == other[0]-(other[0]+other[1])*prop
    assert abs(code) <= 2
    states = [F*(1-5*PI/(2*n0))]
    states.extend(damp(T+5*PI*(2+y)/(2*n0)) for y in (q+code, m))
    assert PI/(1-states[0]/F) == Q(m*m, 400)
    counts, bounds = [], []
    for u, v in (pattern, other):
        w = m+u+v
        n = w*(m//160)
        j = n//2+2
        assert 10**7 <= n < 5*10**9 and n % 2 == 0
        assert j < j+q+u < j+w
        k = Q(2*n, 5)
        earlier = damp((j-1)*PI/k)
        assert earlier*(1+2/(k*k))+TINY < F
        assert (j-2)*PI/k == T
        amounts = []
        for i, y in zip((j, j+q+u, j+w), states):
            t = i*PI/k
            assert t+PI/(2*k) < 4 and y+TINY < F
            A = damp(t)
            gap = max(A-y, y-A)+2*A/(k*k)
            amounts.append(gap)
        weight = Q(isqrt(n**3*GRID**2), GRID)
        cap = weight*max(amounts)
        assert cap+TINY < Q(".71")
        counts.append(n)
        bounds.append(-down(-cap, 10**9))
    assert counts[0] < counts[1]
    heights = [down(x, 10**30) for x in states]
    return (a, b, *pattern, *other, m, *counts, *heights, *bounds)


def tables():
    sets = shapes()
    tests, controls = [], []
    for b in range(2, 11):
        for a in range(1, b):
            if gcd(a, b) != 1:
                continue
            tests.extend(test(a, b, i, shape) for i, shape in enumerate(sets))
            # For a reduced fraction, the primitive displacement
            # (a,b-a) and its multiples generate exactly the ties.
            for u, v in sets[-1]:
                for j in range(1, 5):
                    next_pair = u+j*a, v+j*(b-a)
                    if next_pair in sets[-1]:
                        controls.append(triple(a, b, (u, v), next_pair))
    controls.append(triple(0, 1, (0, 0), (0, 1)))
    return tests, controls


def verify(path, header, expected, num, details):
    with (ROOT/path).open(newline="") as f:
        data = csv.reader(f)
        assert next(data) == header.split()
        rows = [tuple(map(int, row)) for row in data]
    assert num == len(rows) == len(expected)
    for actual, calc in zip(rows, expected):
        assert actual == calc, (actual, calc)
        if details:
            print(path, *actual)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    margins()
    tests, controls = tables()
    verify("tests.csv", "a b set size distinct gap recover", tests, 124, args.details)
    verify("controls.csv", "a b u v r t m n0 n1 b0 b1 b2 cost0 cost1", controls, 101, args.details)
    print("521 verified", sum(r[-1] for r in tests), "recoveries of", len(tests),
          "cases and", len(controls), "common triples",
          "max cost in billionths", max(max(r[-2:]) for r in controls))
