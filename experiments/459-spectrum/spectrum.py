"""459. Bound the five bins by direct phase reduction on the count interval."""
import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
W = 10**72
PAD = Q(1, 10**42)
R = Q(5, 2)
F = [0, 1]
for _ in range(51):
    F.append(sum(F[-2:]))


def pi():
    def series(d):
        low = sum(Q(4*(-1)**j, (2*j+1)*d**(2*j+1)) for j in range(80))
        return low, low+Q(4, 161*d**161)

    x, u = series(5)
    y, v = series(239)
    n = (4*x-v)*W//1
    assert (4*u-y)*W//1 == n
    return Q(n, W)


PI = pi()
ROOT = Q(isqrt(5*W*W), W)
THETA = PI*(3-ROOT)/2
T = THETA*R


def series(x, angle):
    """exp(x) or exp(ix) on |x|<=4. Floor each positive term in 1/W."""
    assert abs(x) <= 4 and 3**4*4**121*W < factorial(121)
    # Each truncation propagates by at most exp(4)<81 in total.
    # Tail <1/W. Argument errors are handled separately.
    value, real, imag = W, W, 0
    for i in range(1, 121):
        value = value*abs(x.numerator)//(i*x.denominator)
        if angle:
            if i % 2:
                imag += value*(-1)**(i//2)
            else:
                real += value*(-1)**(i//2)
        else:
            real += value*(-1 if x < 0 else 1)**i
    return Q(real, W), Q(imag if x >= 0 else -imag, W)


# PI and ROOT err by <1/W, THETA by <4/W, T by <10/W.
# The exponential error including the argument is <10^5/W.
C = -1+17*T/32-3*(1-series(-T/2, False)[0])/4
assert PAD < C < Q(1, 64)-PAD and T+PAD < 3
COS, SIN = series(THETA, True)
assert SIN-PAD > Q(92, 100) and abs(COS)+PAD < Q(4, 10)
assert 2*PI < 7 and 10**11 > F[51]+20


@lru_cache(maxsize=2048)
def trig(n):
    assert 0 < n < 10**11
    turns = (n*THETA+PI)//(2*PI)
    assert 0 <= turns <= n
    # Direct reduction contributes <6*10^11/W radians. On this range
    # all three displayed coefficient centers err by less than PAD.
    return series(n*THETA-2*turns*PI, True)


def units(value, pad=0):
    digit = (value-pad)*10**18//1
    assert digit == (value+pad)*10**18//1, "display straddles a cell"
    return digit


def compare(d):
    # Differences of maxima use at most two uncertain coefficients.
    assert abs(d) > 2*PAD, "unresolved order"
    return d > 0


def possible(n, start, count, heights, tail, q):
    # Include every report in the coefficient intervals, ignoring possible
    # dependencies. Check each allowed peak, including either side in a tie.
    low = [0]*count
    high = [q]*count
    for h in (-2, 2):
        high[(n+h) % count] += tail
    for h, a in zip((0, -1, 1), heights):
        i = (n+h) % count
        low[i] = max(0, a-q-PAD)
        high[i] = a+q+PAD
    largest = max(low)
    assert largest > 0
    peaks = []
    for i in range(count):
        if high[i] < largest:
            continue
        peaks.append(i)
        answer = i
        for step in (-1, 1):
            other = (i+2*step) % count
            if 2*low[other] > high[i]:
                assert answer == i
                answer += step
            else:
                assert 2*high[other] <= largest
        assert start+(answer-start) % count == n
    assert peaks


def test(j, base, shift, index):
    n = base+shift
    assert n >= 32768
    d = [Q(0), Q(1, 2*n), Q(1, n), Q(1, 8)][index]
    k = n/R
    x, y = trig(n)
    center = abs((1-d*d/4)*x+C*y/k)
    minus = d*abs(trig(n-1)[0])/2
    plus = d*abs(trig(n+1)[0])/2
    tail = d*d/8
    q = 12/k**2+1625*d/n+d**3/6+max(d, Q(1, base+8))/100
    possible(n, base-8, 17, (center, minus, plus), tail, q)
    side = max(minus, plus)
    if compare(center-max(side, tail)-2*q):
        leader = 0
    elif compare(side-max(center, tail)-2*q):
        leader = 1
    else:
        leader = -1
    pad = PAD if index else 0
    return (j, shift, n, index, units(center, PAD), units(minus, pad),
            units(plus, pad), units(tail), units(q), leader)


def bound(n):
    x, y = trig(n)
    return abs(x+C*y*R/n)+12*(R/n)**2


def write(name, title, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(title.split())
        writer.writerows(rows)


def main():
    tests, controls, misses = [], [], []
    for j in range(9, 17):
        small, large = F[3*j], F[3*j+3]
        assert small % 2 == large % 2 == 0
        base, end = small//2, large//2
        for l in range(-8, 9):
            for s in range(4):
                row = test(j, base, l, s)
                tests.append(row)
                if row[-1] != int(l == 0 and s >= 2):
                    misses.append(("leader", j, l, s, row[-1]))
        assert end < 5*base
        dark = end*(bound(base)+bound(end))/2
        pad = end*PAD
        low, high = (95, 98) if j % 2 else (86, 89)
        if not low < 100*(dark-pad) <= 100*(dark+pad) < high:
            misses.append(("dark", j))
        short, long = Q(156, small), Q(54, small)
        assert F[3*j+1] < 2*small < F[3*j+2]
        if max(short, long) >= Q(1, 100):
            misses.append(("grid", j))
        controls.append((j, base, end, units(dark, pad), units(short), units(long)))
    assert len(tests) == 544 and len(controls) == 8
    write("tests.csv", "j l n s center minus plus tail q leader", tests)
    write("controls.csv", "j L N dark short long", controls)
    print("459 certified", len(tests), "cases and", len(controls), "pairs")
    print("459 missed forecasts", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
