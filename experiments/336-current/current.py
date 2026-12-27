"""Check weighted current margins and binary shot bounds with arbitrary phase."""
import csv
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
RATES = (2, 3, 4, 8, 16, 29, 32, 64, 128)
S = 1 << 100
ROOT_SCALE = 1 << 160


def rounded(lo, hi):
    a, b = ((t*10**6+F(1, 2))//1 for t in (lo, hi))
    assert lo <= hi and a == b
    return a


def pi(n):
    return 4*sum(F((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n) for d in (2, 3))


PI_LOW = pi(72)
PI_HIGH = pi(73)


def constants():
    assert 3 < PI_LOW < PI_HIGH and PI_HIGH**2 < 12
    assert sum(F(3**k, factorial(k)) for k in range(12)) > 20
    r = F(1, 8)
    fast = 2/r-1
    assert fast*r-(1-r) == 1 and fast**2*r+(1-r) == 29
    assert (1-r)**2 > F(3, 4) and 1-29/F(116) > F(1, 2)


def roots(m):
    # The base is a rounded exponential at π/(2M). Track the angle,
    # Taylor truncation and both rounded component errors.
    angle = F(PI_LOW*S//(2*m), S)
    err = PI_HIGH/(2*m)-angle+F(2**61, factorial(61))+F(1, S)
    assert 0 < angle < 2 and 2*err < F(8, S)
    values = []
    for first in (0, 1):
        r = sum((-1)**(j//2)*angle**j/factorial(j) for j in range(first, 61, 2))
        values.append(r*S//1)
    a, b = values
    x, y = S, 0
    circle = []
    for _ in range(4*m):
        circle.append((x, y))
        x, y = (x*a-y*b)//S, (x*b+y*a)//S
    return circle


def multiplier(m):
    circle = roots(m)
    lower, upper = [], []
    for j in range(1, m, 2):
        cos, sin = circle[j]
        e = 32*j
        assert sin > e and cos > e
        lower.append((cos-e)*S**3//(m*m*(sin+e)**3))
        upper.append(-(-(cos+e)*S**3//(m*m*(sin-e)**3)))
    lo, hi = sum(lower), sum(upper)
    # The sum of weight errors costs hi-lo, using exact |sin|≤1.
    # The error in each sampled sine is at most 128m in scaled units.
    radius = (hi-lo)*S+lo*128*m
    for l in range(2*m+1):
        approx = sum(a*circle[2*j*l % (4*m)][1]
                     for a, j in zip(lower, range(1, m, 2), strict=True))
        t = l % m
        target = (-1)**(l//m)*t*(m-t)
        assert abs(target-l*m) <= l*l
        assert (abs(m*approx-target*S*S)+m*radius)*10**12 < m*S*S
    return F(lo, S), F(hi, S)


def necessary(rate):
    n = rate**2

    def admissible(k):
        return 25*(n-1)**k <= 9*n**k

    low, high = 0, 2*n
    assert not admissible(low) and admissible(high)
    while high-low > 1:
        middle = (low+high)//2
        if admissible(middle):
            high = middle
        else:
            low = middle
    assert admissible(high) and not admissible(high-1)
    return high


def margins(misses):
    previous = None
    for rate in RATES:
        m = 4*rate
        lo, hi = multiplier(m)
        assert rate <= 2*lo and 2*hi < 8*rate/PI_HIGH
        low = necessary(rate)
        enough = -(-96*hi**2//1)
        assert enough-1 < 96*lo**2 <= 96*hi**2 <= enough
        assert low <= enough
        if previous is not None and 2*lo/rate <= previous[1]:
            assert 2*hi/rate <= previous[0]
            misses.append((rate, "growth"))
        previous = 2*lo/rate, 2*hi/rate
        if rate >= 16 and not (F("2.16") < previous[0] and previous[1] < F("2.18")):
            assert previous[1] <= F("2.16") or previous[0] >= F("2.18")
            misses.append((rate, "ratio"))
        if not (low == rate**2 if rate <= 4 else low > rate**2):
            misses.append((rate, "necessary count"))
        if enough >= 114*rate**2:
            misses.append((rate, "sufficient count"))
        yield (rate, m, rounded(lo, hi), rounded(2*lo, 2*hi),
               rounded(8*rate/PI_HIGH, 8*rate/PI_LOW), low, enough)


def square_root(x):
    y = isqrt(x*ROOT_SCALE**2//1)
    a = F(y, ROOT_SCALE)
    return a, a if a*a == x else F(y+1, ROOT_SCALE)


def compare(rate, data, misses):
    first, shifted, dark = data[F(1)], data[F(3, 2)], data[F(1, 4*rate)]
    if first[0] <= shifted[1]:
        assert first[1] <= shifted[0]
        misses.append((rate, "affinity shift"))
    if first[2] >= shifted[2]:
        misses.append((rate, "squared-difference shift"))
    for factor in ((1, 20) if rate >= 16 else (1,)):
        if dark[1]*factor >= first[0]:
            assert dark[0]*factor >= first[1]
            misses.append((rate, "nearly dark", factor))


def shots(misses):
    for rate in RATES:
        q = F(rate-1, rate+1)
        assert q+(1-q)**2/(1-q) == 1
        assert (1-q)**2/(1-q)**2 == 1 and (1-q)**2*(1+q)/(1-q)**3 == rate
        data = {}
        for u in map(F, (0, "1/4", "1/2", 1, 2, 4)):
            c, s = 1-2*u*u/(rate*(1+u*u)), 2*u/(rate*(1+u*u))
            assert 1-c*c-s*s == 2*(1-c)*(1-F(1, rate))
            assert abs(s)*rate <= 1 and (abs(s)*rate == 1) == (u == 1)
            for v in (F(0), F(1, 4*rate), F(1, 3), F(1), F(3, 2)):
                x, y = (1-v*v)/(1+v*v), 2*v/(1+v*v)
                p, b = (1+c*x+s*y)/2, (1+c*x-s*y)/2
                assert 0 <= p <= 1 and 0 <= b <= 1
                if not v:
                    assert p == b
                chi = (p-b)**2/(b*(1-b)) if 0 < b < 1 else F(0)
                assert 0 <= chi <= F(4, rate*(rate-1))
                if not u and not v:
                    assert p == b == 1 and not chi
                a, d = p*b, (1-p)*(1-b)
                # Check B²≥1−s² directly, squaring only after sign tests.
                target = 1-s*s-a-d
                assert target <= 0 or 4*a*d >= target*target
                if v == 1 and u == 1:
                    assert target >= 0 and 4*a*d == target*target
                low1, high1 = square_root(a)
                low2, high2 = square_root(d)
                lo, hi = rate**2*(1-high1-high2), rate**2*(1-low1-low2)
                if u == 1:
                    data[v] = lo, hi, chi
                yield rate, u, v, c, s, p, b, rounded(lo, hi), chi*rate**2
        compare(rate, data, misses)


def save(file, header, records):
    with (BASE / file).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constants()
    misses = []
    save("margins.csv", "E M weight6 doubled6 single6 necessary sufficient", margins(misses))
    save("shots.csv", "E u v c s positive negative H2_scaled6 chi_scaled", shots(misses))
    print("336 rate budgets and two-output comparisons. Misses", misses)
