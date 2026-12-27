"""295. Independent interval tests by series and exact Fourier averaging."""
import argparse
import csv
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

BASE = Path(__file__).resolve().parent
FIXED = tuple(F(b, 100) for b in (50, 90, 95, 100, 105))


def table(name, header):
    with (BASE/name).open(newline="") as f:
        reader = csv.reader(f)
        names = header.split()
        assert next(reader) == names
        rows = list(reader)
        assert all(len(row) == len(names) for row in rows)
        return [tuple(map(F, row)) for row in rows]


def series(s):
    """Bound normalized K, E by fixed-point binomial expansions."""
    assert 0 < s < 1
    scale = 10**36
    k = e = term = scale
    for j in range(1, 250001):
        term = term*s.numerator*(2*j-1)**2 // (s.denominator*(2*j)**2)
        if not term:
            break
        k += term
        e -= term//(2*j-1)
    else:
        raise AssertionError("Series did not reach tail test")
    # Each downward step loses <1 unit, and recurrence multipliers are <1.
    # Term j is at most j units. Bound the tail from j by a geometric sum.
    # Allow one extra unit per term for the E divisions.
    error = (F((j+1)**2) + j/(1-s))/scale
    return F(k, scale), F(k, scale)+error, F(e, scale)-error, F(e, scale)


def bounds(s, d):
    kl, kh, el, eh = series(s)
    if d == 0:
        ul, uh = el-(1-s)*kh, eh-(1-s)*kl
        assert ul > 0
        return 4*kl*ul, 4*kh*uh, 2*el/kh-1, 2*eh/kl-1
    return d*d*(kl*el-1), d*d*(kh*eh-1), 2*(1-eh/kl)/s-1, 2*(1-el/kh)/s-1


def certify(row):
    b = row[0]
    result = []
    for d in range(3):
        s, answer = row[1+2*d:3+2*d]
        left = bounds(s-F(1, 10**17), d)
        right = bounds(s+F(1, 10**17), d)
        assert left[1] < b*b < right[0], (b, d, s)
        # L decreases with s. Both mismatch branches increase.
        low, high = (right[2], left[3]) if d == 0 else (left[2], right[3])
        assert 0 < low <= high < 1
        assert max(abs(answer-low), abs(answer-high)) < F(1, 10**11)
        result.append((low, high))
    l, r, r2 = result
    assert r2[1] < r[0]
    return l[0]-r[1], l[1]-r[0]


def limits(tests, details):
    rows = table("limits.csv", "b s0 L s1 R s2 R_half")
    assert len(rows) == 7 and tuple(r[0] for r in rows[:5]) == FIXED
    lo, hi = rows[-2][0], rows[-1][0]
    assert 0 < lo < hi <= F("1.05") and hi-lo <= F(2, 10**8)
    gaps = []
    for row in rows:
        b = row[0]
        bottom, top = certify(row)
        gaps.append((bottom, top))
        if details:
            print("b %.8f   L %.9f   R %.9f   R(b/2) %.9f" %
                  (b, row[2], row[4], row[6]))
    assert gaps[-2][0] > 0 > gaps[-1][1]
    for b, (bottom, top) in zip(FIXED, gaps):
        tests[f"gap {b}"] = bottom > 0 if b < 1 else top < 0
        # Compare squared half gap to squared quadrature error.
        if b in (F(".90"), F(".95")):
            factor = (4+b*b)/(3*128**2)
            enough = bottom > 0 and (bottom/2)**2 > F(22,7)**2*factor
            insufficient = top <= 0 or (top/2)**2 < F(314,100)**2*factor
            assert enough or insufficient
            tests[f"grid {b}"] = enough if b == F(".90") else insufficient
    print("295 certified crossing", float(lo), "to", float(hi))


def sampled_power(b, count, d):
    """Truncate exp((b/√2)(z−1/z)) at degree 32 before averaging."""
    t = b*b/2
    total = F(0)
    for r in range(d%2, 33, 2):
        keep = sum((-1)**j*comb(r, j) for j in range(r+1)
                   if (r-2*j+d) % count == 0)
        total += t**(r//2)*keep/factorial(r)
    # Even count forces r and d to have the same parity.
    # Restore the single omitted b/√2 for odd d by squaring.
    return total**2 * t**(d%2)


def continuous_power(b, d):
    """Enclose the square of the full integral by alternating bounds."""
    t = b*b/2
    def term(j):
        return (-1)**j * t**(j+d//2)/(factorial(j)*factorial(j+d))
    lower = sum(term(j) for j in range(16))
    upper = lower+term(16)
    assert t < 1 and 0 < lower < upper
    return lower**2*t**(d%2), upper**2*t**(d%2)


def examples(tests, details):
    # Absolute omitted exponential tail ≤ exp(1.5)*1.5^33/33!
    assert 2*max(FIXED)**2 < F(3,2)**2
    assert 5*F(3,2)**33/factorial(33) < F(1, 10**29)
    rows = table("examples.csv", "b samples difference pair rotated product")
    expected = {(b, n, d) for b in FIXED for n in (16, 128) for d in range(3)}
    sine = {}
    for b, n, d, sample, rotated, product in rows:
        expected.remove((b, n, d))
        n, d = int(n), int(d)
        assert (-7+d)-(-7) == 3-7-(-4-d) == d
        sampled = sampled_power(b, n, d)
        low, high = continuous_power(b, d)
        for v in (sample, rotated, product):
            eps = F(1, 10**13)
            assert v > eps and (v-eps)**2 < sampled < (v+eps)**2
            eps = F(1, 10**8)
            assert (v-eps)**2 < low <= high < (v+eps)**2
        assert max(abs(rotated-sample), abs(product-sample)) < F(1, 10**12)
        if b == 1:
            sine[n, d] = sample
    assert not expected
    for n in (16, 128):
        tests[f"sine {n}"] = sine[n, 0] > max(sine[n, 1], sine[n, 2])
        # Pure alias visits the same phase, the triangle visits each root twice.
        assert {(j*n) % n for j in range(n)} == {0}
        triangle = sorted((2*min(j,n-j)) % n for j in range(n))
        assert triangle == sorted(list(range(0,n,2))*2)
        if details:
            print("b=1 samples", n, "sine overlaps", [float(sine[n, d]) for d in range(3)])


def check(details):
    tests = {}
    limits(tests, details)
    examples(tests, details)
    print("295 verified 21 parameter intervals and 30 examples. Failed predictions",
          [name for name, passed in tests.items() if not passed])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
