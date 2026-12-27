"""521. Split signatures and common triples at different counts."""
import csv
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, floor, gcd, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = 10**95
PAD = Q(1, 10**60)
R = Q(5, 2)
SQUARE = list(product(range(-2, 3), repeat=2))


def arc(n):
    return sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(80))


def exp(x):
    assert abs(x) < 2 and 2**121*GRID < factorial(121)
    t = floor(x*GRID)
    p = GRID
    for j in range(120, 0, -1):
        p = GRID+t*p//(j*GRID)
    return Q(p, GRID)


PI = Q(floor(GRID*(16*arc(5)-4*arc(239))), GRID)
T = R*PI/2
F = exp(-T/2)


def margins():
    # 515 estimates after a total change bounded by four.
    K = 4*10**6
    h = Q(1, 2000)
    p = PI+PAD
    lo, hi = Q("19.79"), Q("40.51")
    assert Q("19.8")-4*h > lo and Q("40.5")+4*h < hi
    a, b = 1-Q(1, 4*K), 1+Q(1, 4*K)
    L = hi*p/a
    assert T+L*h+Q("8.286")/K+PAD < 4
    assert (PI-PAD)/b-Q("7.56")/(lo*K) > Q("3.14")
    score = (1+4*h/lo)*(Q("7.56")+L*L*h/(32*a))/Q("3.14")
    assert score+12/lo < Q("3.3")
    assert Q("7.56")*b/(lo*Q("3.14"))+(Q("6.286")/K+L*h/2)/4 < Q(".132")
    assert ((1+Q(".382")/K)*Q("3.78")*h+Q(".132")*Q("6.286")/K
            +Q("6.286")**2/(8*K*K)) < Q(".002")
    assert R*Q("6.6")**2 < 110
    # Bounds for the constructed family.
    assert Q(".14") < F-PAD and F+PAD < Q(".141")
    assert R**3 < Q("3.96")**2 and p < Q("3.142")
    m = 80000
    assert m*(m-4) > 160*10**7
    assert 1+Q(4, m) < Q("1.001")**2
    assert T+400*p*(1+Q(3, m))/(m-4)+PAD < 4
    cap = Q(".141")*Q("3.96")*(p*16*Q("1.001")/40
                              +(p*p*Q("1.001")**4/2+2)/2000)
    assert cap < Q(".71")


def sig(a, b, pair):
    u, v = pair
    return (b-a)*u-a*v


def select(family):
    return [e for e in SQUARE
            if (sum(map(abs, e)) <= 1, max(map(abs, e)) <= 1,
                sum(map(abs, e)) <= 2, True)[family-1]]


def cut(x, digits):
    z = floor((x-PAD)*10**digits)
    assert z == floor((x+PAD)*10**digits)
    return z


def common(a, b, p, r):
    m = 81920*b
    q = m*a//b if a else 1
    s = Q(sig(a, b, p), b)
    assert sig(a, b, p) == sig(a, b, r)
    k0 = Q(m*m, 400)
    reports = [F*(1-PI/k0), F*exp(-PI*(2+q+s)/(2*k0)),
               F*exp(-PI*(2+m)/(2*k0))]
    assert (1-reports[0]/F)*m*m == 400*PI
    assert F > reports[0] > reports[1] > reports[2]
    counts, costs = [], []
    for u, v in (p, r):
        n = m*(m+u+v)//160
        k = n/R
        assert n >= 10**7 and n % 2 == 0
        assert q+u > 0 and m-q+v > 0
        amounts = []
        for height, wait in zip(reports, (0, q+u, m+u+v)):
            damp = F*exp(-PI*(2+wait)/(2*k))
            amounts.append(abs(height-damp)+2*damp/(k*k))
        cost = Q(isqrt(n*GRID*GRID), GRID)*n*max(amounts)
        assert 0 < cost+PAD < Q(".71")
        counts.append(n)
        costs.append(-cut(-cost, 9))
    assert counts[0] != counts[1]
    return (a, b, *p, *r, m, *counts, *(cut(h, 30) for h in reports), *costs)


def tables():
    cases, overlaps = [], []
    for b in range(2, 11):
        for a in range(1, b):
            if gcd(a, b) != 1:
                continue
            for family in range(1, 5):
                signatures = sorted(sig(a, b, p) for p in select(family))
                gap = min(v-u for u, v in zip(signatures, signatures[1:]))
                ok = int(Q(gap, b) > Q("6.6")/2000)
                cases.append((a, b, family, len(signatures), len(set(signatures)), gap, ok))
            for p, r in combinations(SQUARE, 2):
                if sig(a, b, p) == sig(a, b, r):
                    overlaps.append(common(a, b, p, r))
    overlaps.append(common(0, 1, (0, 0), (0, 1)))
    return cases, overlaps


def write(name, header, rows):
    with (ROOT/name).open("w", newline="") as out:
        table = csv.writer(out, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)
    print(name, len(rows), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    margins()
    tests, controls = tables()
    write("tests.csv", "a b set size distinct gap recover", tests)
    write("controls.csv", "a b u v r t m n0 n1 b0 b1 b2 cost0 cost1", controls)
