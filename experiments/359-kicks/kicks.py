"""Bound the dip response to a kick at the shortest arrow."""
import csv
from fractions import Fraction as F
from math import factorial, floor, isqrt
from pathlib import Path


ROOT = Path(__file__).resolve().parent
RATE = 1 << 20


def root(x, bits=160):
    scale = 1 << bits
    i = isqrt(floor(x*scale**2))
    return F(i, scale), F(i+1, scale)


def numerical_bounds():
    # π/4 = atan(1/2)+atan(1/3) by tangent addition.
    p = sum(F(4*(-1)**i, (2*i+1)*j**(2*i+1)) for j in (2, 3) for i in range(6))
    upper = p+sum(F(4, 13*j**13) for j in (2, 3))
    assert F(25, 8) < p < upper < F(22, 7) and 25 < 8*p < 8*upper < 26
    a, b = F(19, 100), F(21, 100)
    assert root(6)[1]-p/2 < 1
    assert root(F(1, 2))[1] < F(7072, 10000)
    assert -1+3*b*b+F(7072, 10000) < -F(4, 25)
    # Test the pinned variation, projection and gap outside the interval.
    assert 2*F(1, 4)+2*F(1, 4)**2 == F(5, 8) < 1
    assert F(2, 5)/(4*root(26)[1]) > F(1, 60)
    assert 1+F(1, 25) < 4 and 1/(root(2)[0]*a) < 4
    d = F(1, 2**14)
    assert F(1, 60)-root(d)[1]-8*d > F(1, 128)
    assert root(2*d)[0]/128 > d and d-F(1, 2**16) > F(1, 2**15)
    assert b*b+d*d/2 < F(6, 100)
    assert root((F(89, 100)-F(6, 100))**2/2)[0] > F(1, 2)
    assert d*d/8 == F(1, 2**31)
    assert F(1, 25)+F(1, 2) < 1 and 4+4+4 < 4**2
    # (4) and (5), with and without a direction error.
    assert 1+F(1, 2**16) < 2 and F(4, 64) == F(1, 16) < a
    for initial, cap, remainder in ((1, 2, 16), (2, 4, 64)):
        assert (2+1+1)*cap**2 == remainder
        assert initial+F(remainder, 64) < cap
    assert F(5, 4)*4**3+64*(4+2) <= 512
    assert sum(F(7, 10)**i/factorial(i) for i in range(5)) > 2
    assert 1+1/(1-F(1, 2)) < 4
    # Explicit checkpoint at γ=1/2.
    rate = F(22, 100)
    assert rate*(rate+F(1, 2)) < F(4, 25)
    assert root(F(1, 4)+4)[1] < 3 and 128*rate > 40*F(7, 10)
    impulse = 2**38
    assert F(2**40-1, 3) > impulse
    assert rate/2-F(2*impulse+1, impulse**2) > F(1, 10)
    size = F(impulse, 2**15)
    assert size == 2**23 and 4-size**2/10 < -2**42
    eps, exp = F(1, 2**1024), 2**256
    assert eps*exp < F(1, 64) and 512*eps*exp**3 < 1
    assert -2**41+1 < -2**40
    assert size/128-4*128-64*eps*exp**2 > 2**15
    assert 4*eps*exp+2**14*eps < d*d/8
    assert a-2**14*eps > 0
    assert a*a-2*a*2**15*eps+16*eps**2*exp**2 < (a-2**14*eps)**2
    # For T≥1 the remaining powers of two decrease or stay fixed.
    assert 4-12 == -8 and -8//2+1 == -3
    tiny = F(1, 2**46)
    assert 4*tiny < F(1, 64) and 512*tiny*4**3 < 1
    assert 64*tiny*4**2 < 1 and 4*tiny*4 < d*d/8
    assert 16*tiny*4**2 < F(1, 4) < 2*a


def margin(s):
    w = F(1, 2**s)
    for bits in (160, 320, 640):
        values = [r*(F(1, 60)-t-8*w) for r in root(2*w, bits) for t in root(w, bits)]
        low, high = min(values), max(values)
        k = floor(2**40*low)
        target = F(3, 2**16)
        if k < 2**40*low <= 2**40*high < k+1 and not low <= target <= high:
            return (s, k, int(low > target)), low, high
    raise ArithmeticError(("projection", s))


def sufficient_time(j):
    gamma = F(2)**j
    i, upper = 0, RATE
    while upper-i > 1:
        m = (upper+i)//2
        x = F(m, RATE)
        if x*(x+gamma) <= F(4, 25):
            i = m
        else:
            upper = m
    rate = F(i, RATE)
    assert 0 < rate*(rate+gamma) <= F(4, 25)
    assert F(upper, RATE)*(F(upper, RATE)+gamma) > F(4, 25)
    previous = (0, 0, 0)
    for t in range(1, 16385):
        k = floor(10*rate*t/7)
        b = (2**k-1)/(gamma+2)
        tests = (gamma*rate*b*b/2 > 2*b+1,
                 gamma*rate*(b/2**15)**2/2 > 12,
                 b/2**22 > 4*t+2)
        if all(tests):
            return j, i, t, k, 6*t+40, *previous
        previous = tuple(map(int, tests))
    return j, i, -1, -1, -1, *previous


def save(name, header, rows):
    with (ROOT/name).open("w", newline="", encoding="ascii") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    numerical_bounds()
    misses = []
    margins = [margin(s) for s in range(4, 51)]
    best, lower, _ = max(margins, key=lambda entry: entry[1])
    assert all(hi < lower for row, _, hi in margins if row != best)
    if best[0] != 14:
        misses.append("maximum")
    for (s, _, passed), _, _ in margins:
        if passed != (13 <= s <= 17):
            misses.append(("half width", s))
    times = [sufficient_time(j) for j in range(-6, 7)]
    for j, _, t, *_ in times:
        if t < 1:
            misses.append(("time", j))
        if j > -6 and not 0 < times[j+5][2] < t:
            misses.append(("increase", j))
        if (j == -1 and not 0 < t < 112) or (j == 6 and not 12000 < t < 15000):
            misses.append(("range", j))
    assert len(margins) == 47 and len(times) == 13
    save("margins.csv", "s projection40 pass", [row for row, _, _ in margins])
    save("times.csv", "j i T k exponent previous7 previous8 previous9", times)
    print("359 best width exponent", best[0], "sufficient times", [row[2] for row in times])
    print("misses", misses)


if __name__ == "__main__":
    main()
