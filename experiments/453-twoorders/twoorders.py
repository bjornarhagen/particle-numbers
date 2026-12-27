"""453. Return powers by circular convolution of signed mode frequencies."""
import csv
from bisect import bisect_left
from fractions import Fraction as Q
from pathlib import Path


HOME = Path(__file__).resolve().parent


def power(m, ticks, degree, delay):
    # Factor out C^(-degree). The half-period shift multiplies a mode
    # of frequency k² by (-1)^(k²). Terms with opposite k both occur.
    modes = [(k*k, (1 if k == 0 else 2)*(-1)**(k*delay)) for k in range(m+1)]
    coefficients = [1]+[0]*(ticks-1)
    for _ in range(degree):
        next_row = [0]*ticks
        for j, r in enumerate(coefficients):
            if r:
                for k, a in modes:
                    next_row[(j+k) % ticks] += a*r
        coefficients = next_row
    assert sum(coefficients) == sum(a for _, a in modes)**degree
    return coefficients


def classify(x, y, cut, sign=True):
    if x == 3:
        return int(abs(y) < cut)
    if x == 4:
        return 1
    return int(x >= 5 and (not sign or x*y > 0) and abs(abs(y)-1-(x-1)**3) < 32)


def bits(radius):
    if not radius:
        return -1
    b = 0
    while radius <= 1:
        radius *= 2
        b += 1
    return b


def closest(readings, primes):
    # Hold one nonprime per distinct length, preferring the first count.
    other = {}
    for n, y in sorted(readings.items()):
        if n not in primes:
            other.setdefault(abs(y), n)
    levels = sorted(other)
    pairs = []
    for p in primes:
        reading = abs(readings[p])
        pos = bisect_left(levels, reading)
        for h in levels[max(0, pos-1):pos+1]:
            pairs.append((abs(h-reading), p, other[h]))
    return min(pairs)


def certify(n, prime, x, y, ex, ey, cut):
    assert x > 0 and y != 0
    assert (y > 0) == bool(n % 2)
    assert ex < Q(1, 2)
    if x < 3:
        assert x == 1 and n == 1 and not prime
    elif x == 3:
        assert (n & (n-1)) == 0
        if prime:
            assert n == 2 and abs(y)+ey <= cut
        else:
            assert abs(y)-ey >= cut
    elif x == 4:
        assert n == 3 and prime
    else:
        assert abs(y) >= (126 if y > 0 else 196)
        u, v = ex/x, ey/abs(y)
        assert u < Q(1, 8) and v < Q(1, 3) and u+v+u*v < 1
        if n % 2:
            gap = (x-1)**3+1-y
            if prime:
                assert gap == 0 and ey <= 32
            else:
                assert gap >= 972 and gap-ey >= 32
        else:
            assert not prime


def measure(m, short, tests, controls, misses):
    top = m*m
    c = 2*m+1
    j = 8*top-2*short
    primes = set(range(2, top+1))
    for p in range(2, m+1):
        primes.difference_update(range(p*p, top+1, p))
    first = power(m, j, 4, 0)
    second = power(m, j, 8, 1)
    t = 384 if short else 512
    cut = 47 if short else 39
    ex, ey = Q(t, 8*c**4), Q(t, 16)
    by_count, wrong = {}, 0
    for n in range(1, top+1):
        assert first[n] % 8 == second[n] % 16 == 0
        x, y = first[n]//8, -second[n]//16
        by_count[n] = y
        truth = int(n in primes)
        answer = classify(x, y, cut)
        unsigned = classify(x, y, cut, False)
        tests.append((m, j, n, x, y, truth, answer, unsigned))
        if answer != truth or classify(x, y, 39) != truth:
            misses.append(("rule", m, j, n))
        if unsigned != truth:
            wrong += 1
            misses.append(("lengths", m, j, n))
        certify(n, truth, x, y, ex, ey, cut)
    assert first[2] == first[4] == 24
    assert by_count[2] == -(23 if short else 7) and by_count[4] == -71
    assert by_count[2]-ey == -cut == by_count[4]+ey
    if short:
        assert by_count[2]-Q(256, 16) == -39
        assert classify(3, -39, 39) == 0
    g, p, q = closest(by_count, primes)
    if g != (22 if short else 6):
        misses.append(("solo", m, j, g))
    b = bits(Q(t, c**8))
    if m == 10 and b != 27:
        misses.append(("bits", j, b))
    row = (m, j, t, b, g, p, q, bits(Q(8*g, c**8)), wrong)
    controls.append(row)
    print("453", *row)


def save(name, fields, rows):
    with (HOME/name).open("w", newline="", encoding="ascii") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    data, summary, failures = [], [], []
    for size in (2, 3, 5, 10, 16, 32):
        for fewer in (0, 1):
            measure(size, fewer, data, summary, failures)
    assert len(data) == 2836 and len(summary) == 12
    save("tests.csv", "M J n x y prime rule no_sign", data)
    save("controls.csv", "M J t b g p q solo_bits no_sign_errors", summary)
    print("453 missed predictions", failures)
