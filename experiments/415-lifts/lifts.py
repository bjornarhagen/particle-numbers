"""415. Optimize the two-site test and follow every adaptive split."""
import csv
from fractions import Fraction as F
from math import ceil, floor, gcd
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}


def best(n, label):
    gaps = sorted({j-i for j in range(2, n+1) for i in range(1, j)
                   if not label or (i in PRIMES) != (j in PRIMES)})
    missing = next(d for d in range(1, n+1) if d not in gaps)
    assert missing == (n-1-int(n in PRIMES) if label else n)
    assert all(d % missing for d in gaps)
    # Each entry stores (twice the score times b, a, b, closest gap)
    # at t=a/b for the three choices of 4*delta.
    winners = [(0, 0, 1, gaps[0])]*3
    for b in range(2, 2*n-1):
        for a in range(1, b//2+1):
            if gcd(a, b) != 1:
                continue
            nearest = b
            for d in gaps:
                r = d*a % b
                if 2*r > b:
                    r = b-r
                if r < nearest:
                    nearest, first = r, d
                    if not r:
                        break
            for q, (old, x, y, _) in enumerate(winners):
                num = 2*nearest-q*a
                if num*y > old*b or (num*y == old*b and a*y > x*b):
                    winners[q] = num, a, b, first
    for q, (num, a, b, d) in enumerate(winners):
        margin = F(num, 2*b)
        assert margin == F(2-q, 2*missing)
        yield n, label, F(q, 4), missing, margin, F(a, b), d, int(margin > F(4, 512))


def witness(n, k):
    alpha = F(3, 2**(k+2))
    eta = (1-alpha)/4
    q = 8*n
    h = F(1, q*2**(k-2))
    ramp, peak = h/8, F(6*n, 7)
    assert 0 < peak < n
    assert peak*(h-ramp) == alpha/2 and q % 2 == 0

    def pulse(t):
        # Integrate the trapezoidal velocity and return its current value too.
        if t <= ramp:
            return peak*t*t/(2*ramp), peak*t/ramp
        if t < h-ramp:
            return peak*(t-ramp/2), peak
        if t < h:
            return alpha/2-peak*(h-t)**2/(2*ramp), peak*(h-t)/ramp
        return alpha/2, F(0)

    assert pulse(0) == (0, 0) and pulse(h) == (alpha/2, 0)
    assert pulse(ramp) == (peak*ramp/2, peak)
    assert pulse(h-ramp) == (peak*(h-3*ramp/2), peak)
    assert pulse(h/2)[0] == alpha/4
    reported = {}

    def residual(x):
        x %= 1
        if x not in reported:
            i = floor(q*x)
            t = x-F(i, q)
            orientation = 1 if i % 2 == 0 else -1
            area, rate = pulse(t)
            f = orientation*(area-alpha/4)
            assert 0 < n+orientation*rate <= 2*n
            if f == 0:
                assert t == h/2
                error = F(0)
            else:
                assert abs(f) == alpha/4
                error = eta if f > 0 else -eta
            angle = n*x+f
            report = (angle+error) % 1
            assert abs(error) <= eta and (report-angle-error) % 1 == 0
            reported[x] = report
        return (reported[x]-n*x) % 1

    def resolve(left, right, level):
        delta = residual(right)-residual(left)
        width = n*(right-left)+2*eta
        a = ceil(-width-delta)
        b = floor(width-delta)
        assert a <= b <= a+1
        if a == b:
            return delta+a, level, 0
        assert level < k-1
        mid = (left+right)/2
        lo, lm, ls = resolve(left, mid, level+1)
        hi, hm, hs = resolve(mid, right, level+1)
        return lo+hi, max(lm, hm), 1+ls+hs

    for i in range(q):
        residual(F(i, q))
    assert len(reported) == q
    turns = n
    extra = 0
    for i in range(q):
        movement, depth, splits = resolve(F(i, q), F(i+1, q), 0)
        assert depth == splits == k-1
        turns += movement
        extra += splits
    assert turns == n and q+extra == len(reported) == q*k
    fixed = ceil(2*n/alpha)
    dyadic = q*2**depth
    assert (fixed-1)*alpha < 2*n <= fixed*alpha
    assert dyadic*alpha > 2*n >= dyadic*alpha/2
    assert (n in PRIMES) != (n-1 in PRIMES)
    return n, k, alpha, eta, q, depth, fixed, dyadic, extra, len(reported), turns


def save(name, header, rows, count):
    assert len(rows) == count
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    cases = [row for n in range(4, 101) for label in (0, 1) for row in best(n, label)]
    budgets = [witness(n, k) for n in (4, 7, 20, 98) for k in (2, 3, 4, 6, 8, 12, 16, 20)]
    save("cases.csv", "N goal delta missing maximum t d success", cases, 582)
    save("budgets.csv", "N k alpha eta initial depth fixed dyadic extra selective recovered",
         budgets, 32)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
