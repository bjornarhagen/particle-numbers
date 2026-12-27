"""418. Count convolutions and track perturbations of the polynomial filter."""
import csv
from fractions import Fraction as F
from itertools import product
from math import floor
from pathlib import Path


BASE = Path(__file__).resolve().parent
PRIMES = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41,
          43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97}
OLD = {4: 627048, 7: 39837564, 8: 108150510, 10: 595593159}
UNIT = 10**9
TARGET = F(1, 128)


def reference(m):
    n = m*m
    j = 4*n
    length = (n+1)//2
    h = [0]*j
    for a, b, c, d in product(range(-m, m+1), repeat=4):
        h[(a*a+b*b+c*c+d*d) % j] += 1
    for i in range(length):
        h[2*i+1] -= 8*(2*i+2)
    h[2] -= 24
    h[1] += 32
    p = (2*m+1)**4-8*length*(length+1)+8
    t = (j-1).bit_length()
    u = (t-1).bit_length()
    assert 2**(t-1) < j <= 2**t and 2**(u-1) < t <= 2**u
    g = 8*j*min(2+(t+1)//2, 6+16*u)
    assert sum(h) == p and min(h) >= 0 and max(h) <= min(g, p)
    assert min(g, p) >= 2560 and h[0] == 17 and h[1] == 24
    for k in range(1, n+1):
        assert h[k] == 0 if k in PRIMES else h[k] >= 24
    return h, p, g


def degree(w):
    a, b, m = F(1), w, 1
    while b < 2:
        a, b = b, 2*w*b-a
        m += 1
    assert a < 2 <= b < F(5, 2)
    return m, b


def evaluate(m, x, error=0):
    a, b = F(1), x+error
    for _ in range(1, m):
        a, b = b, 2*x*b-a+error
    return b


def additive_sum(m, x):
    a, b, total = F(0), F(1), F(0)
    for _ in range(m):
        total += b
        a, b = b, 2*x*b-a
    return total


def allowance(func):
    b = 0
    while func(F(1, 1 << b)) > TARGET:
        b += 1
    eps = F(1, 1 << b)
    assert func(eps) <= TARGET < func(2*eps)
    return b


def precision(m, w, normalizer):
    d = m*(m+1)//2
    amplification = additive_sum(m, w)/normalizer
    assert F(2*d, 5) < amplification <= d
    b0 = allowance(lambda e: e*amplification)

    def joint(e):
        x = w+(w+1)*e
        return (evaluate(m, x)-normalizer+e*additive_sum(m, x))/normalizer

    b1 = allowance(joint)
    eps = F(1, 1 << b1)
    for e in (eps, 2*eps, F(1, 4096*d)):
        bad = evaluate(m, w+(w+1)*e, e)
        assert bad == normalizer*(1+joint(e))
        if e != 2*eps:
            assert joint(e) <= TARGET and bad < 3
    assert 3*TARGET < F(1, 32)
    assert (F(635, 1000)-F(1, 32))**2-F(1, 64) > F(9, 16)**2
    assert (F(501, 1000)+F(1, 32))**2+F(1, 64) < F(9, 16)**2
    return (floor(normalizer*UNIT), floor(amplification*UNIT), b0, b1,
            floor(joint(eps)*UNIT), floor(joint(2*eps)*UNIT),
            floor(normalizer*(1+joint(eps))*UNIT))


def reports(size, gains, normalizer):
    b = F(1, 3)
    j = 4*size
    peak = (1-b*b)/(1-b**j)
    ea, ep = F(1, 32), F(1, 64)
    threshold = F(9, 16)**2

    def lit(v):
        return v > ea and (v-ea)**2-ep > threshold

    def dark(v):
        return (v+ea)**2+ep < threshold

    worst = max(abs(gains[k]) for k in range(1, size+1) if k not in PRIMES)
    assert worst == gains[1] == 1/normalizer <= F(1, 2)
    primes, nonprimes = [], []
    for n in range(1, size+1):
        best = F(0)
        for k in range(1, size+1):
            amplitude = abs(peak*b**((k-n) % j)-b*(k == n-1))
            if k == n:
                assert amplitude == peak and lit(amplitude)
            else:
                assert amplitude <= b and dark(amplitude)
            best = max(best, amplitude*abs(gains[k]))
        if n in PRIMES:
            assert best == peak and lit(best)
            primes.append(best)
        else:
            assert dark(best)
            nonprimes.append(best)
    assert max(nonprimes) == nonprimes[0] == peak*worst
    return floor(worst*UNIT), floor(min(primes)*UNIT), floor(max(nonprimes)*UNIT)


def save(name, columns, rows):
    assert len(rows) == 8
    with (BASE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def main():
    passes, errors = [], []
    for size, old in OLD.items():
        h, p, g = reference(size)
        n, j = size*size, len(h)
        for mode, scale in enumerate((p, g)):
            w = F(scale+24, scale-24)
            m, normalizer = degree(w)
            gains = []
            for k, coefficient in enumerate(h):
                x = w-(w+1)*F(coefficient, scale)
                gain = evaluate(m, x)/normalizer
                assert abs(gain) <= 1
                if coefficient >= 24:
                    assert abs(gain) <= F(1, 2)
                if k in PRIMES and k <= n:
                    assert gain == 1
                gains.append(gain)
            passes.append((size, mode, n, j, p, scale, F(p, scale), max(h), h.index(max(h)),
                           m, m*j*j, j*n, 2*old, *reports(n, gains, normalizer)))
            errors.append((size, mode, *precision(m, w, normalizer)))
    save("passes.csv", "M mode N J P H peak max_h index degree products bank old "
         "gain9 prime9 nonprime9", passes)
    save("errors.csv", "M mode T9 K9 additive_bits joint_bits at9 double9 state9", errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
