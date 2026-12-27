"""418. Recover both tables from binary matrix powers and a cyclic spectrum."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent
COUNTS = range(2, 101)
PRIMES = set(COUNTS)-{a*b for a in COUNTS for b in COUNTS}
OLD = ((4, 627048, 29, 27), (7, 39837564, 35, 33),
       (8, 108150510, 36, 34), (10, 595593159, 39, 37))


def read(name, columns):
    with (BASE/name).open(newline="") as stream:
        table = list(csv.reader(stream))
    assert table[0] == columns.split() and len(table) == 9
    assert all(len(row) == len(table[0]) for row in table)
    return iter(table[1:])


def square(poly):
    out = [0]*(len(poly)*2-1)
    for a, x in enumerate(poly):
        for b, y in enumerate(poly):
            out[a+b] += x*y
    return out


def log_ceiling(n):
    exponent = 1
    while 2**exponent < n:
        exponent += 1
    assert 2**(exponent-1) < n <= 2**exponent
    return exponent


def prepare(m):
    n = m*m
    j = 4*n
    poly = [0]*(n+1)
    for a in range(-m, m+1):
        poly[a*a] += 1
    h = square(square(poly))
    length = 1+(n-1)//2
    for a in range(length):
        for b in range(length-a):
            h[2*(a+b)+1] -= 16
    h[1] += 32
    h[2] -= 24
    last = h.pop()
    h[0] += last
    assert len(h) == j and last == 16 and h[0] == 17 and h[1] == 24
    t = log_ceiling(j)
    g = 8*j*min(2+(t+1)//2, 6+16*log_ceiling(t))
    p = sum(h)
    assert p == (2*m+1)**4-8*length*(length+1)+8
    assert 0 <= min(h) and max(h) <= min(p, g) and min(p, g) >= 2560
    return h, (p, g)


def multiply(a, b):
    columns = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) for col in columns] for row in a]


def power(a, m):
    assert m >= 0
    indices = range(len(a))
    result = [[int(i == j) for j in indices] for i in indices]
    while m:
        if m % 2:
            result = multiply(result, a)
        m //= 2
        if m:
            a = multiply(a, a)
    return result


def polynomial(x, m, with_sum=False):
    (a, b), (c, d) = power([[2*x, -1], [1, 0]], m)
    value = F(a+d, 2)
    if with_sum:
        assert x > 1
        return value, (a-c-1)/(2*(x-1))
    return value


def verify_floor(stored, value):
    n = int(stored)
    return str(n) == stored and n <= value*10**9 < n+1


def shifted_signal(j):
    # Solve the periodic equation for n=1, then shift the answer by n-1.
    b = F(1, 3)
    source = [-b, F(1)]+[F(0)]*(j-2)
    slope, offset = F(1), F(0)
    for c in source:
        slope *= b
        offset = b*offset+c
    x = offset/(1-slope)
    spectrum = []
    for c in source:
        x = b*x+c
        spectrum.append(x)
    assert all(spectrum[i]-b*spectrum[i-1] == c for i, c in enumerate(source))
    assert sum(y*y for y in spectrum) == 1
    return list(map(abs, spectrum))


def spectrum_checks(case, h, scale, m, normalizer, stored, test):
    j = len(h)
    nmax = j//4
    gains = [polynomial(F(scale+24-2*b, scale-24), m)/normalizer for b in h]
    test(case, "all channels", all(abs(v) <= 1 for v in gains))
    test(case, "interval", all(abs(v) <= F(1, 2) for v, b in zip(gains, h) if b >= 24))
    for k in range(1, nmax+1):
        correct = h[k] == 0 and gains[k] == 1 if k in PRIMES else h[k] >= 24
        test((*case, k), "labels", correct)
    gain = max(abs(gains[k]) for k in range(1, nmax+1) if k not in PRIMES)
    test(case, "worst gain", gain == gains[1] == 1/normalizer <= F(1, 2))
    base = shifted_signal(j)
    center = base[1]
    weakest, strongest = F(1), F(0)

    def lit(x):
        return x > F(1, 32) and (32*x-1)**2 > 18**2+16

    def dark(x):
        return (32*x+1)**2 < 18**2-16

    for n in range(1, nmax+1):
        raw = [base[(k-n+1) % j] for k in range(1, nmax+1)]
        check = all(lit(x) if i == n else x <= F(1, 3) and dark(x)
                    for i, x in enumerate(raw, 1))
        test((*case, n), "raw decision", check)
        best = max(x*abs(gains[i]) for i, x in enumerate(raw, 1))
        if n in PRIMES:
            test((*case, n), "light", lit(best) and best == center)
            weakest = min(weakest, best)
        else:
            test((*case, n), "dark", dark(best))
            strongest = max(strongest, best)
            if n == 1:
                first = best
    test(case, "nonprime maximum", first == strongest == center/normalizer)
    test(case, "gain floor", verify_floor(stored[0], gain))
    test(case, "prime floor", verify_floor(stored[1], weakest))
    test(case, "nonprime floor", verify_floor(stored[2], strongest))
    test(case, "prime peak", int(stored[1]) > 880_000_000, True)
    test(case, "nonprime peak", 350_000_000 < int(stored[2]) < 445_000_000, True)


def perturbation(m, w, normalizer, eps):
    x = w+(w+1)*eps
    a, total = polynomial(x, m, True)
    error = (a-normalizer+eps*total)/normalizer
    update = [[2*x, -1, eps], [1, 0, 0], [0, 0, 1]]
    final = multiply(power(update, m-1), [[x+eps], [1], [1]])[0][0]
    assert final == normalizer*(1+error)
    return error, final


def error_checks(case, m, w, normalizer, row, test):
    a, total = polynomial(w, m, True)
    k = total/a
    d = m*(m+1)//2
    assert a == normalizer
    test(case, "amplification", F(2*d, 5) < k <= d)
    test(case, "normalization floor", verify_floor(row[2], a))
    test(case, "amplification floor", verify_floor(row[3], k))
    b0, b1 = map(int, row[4:6])
    assert b0 > 0 and b1 > 0
    test(case, "indices", row[:2] == list(map(str, case)) and row[4:6] == [str(b0), str(b1)])
    test(case, "additive bits", 2**(b0-1) < 128*k <= 2**b0)
    eps = F(1, 2**b1)
    at, peak = perturbation(m, w, a, eps)
    doubled, _ = perturbation(m, w, a, 2*eps)
    safe, bound = perturbation(m, w, a, F(1, 4096*d))
    test(case, "joint bits", at <= F(1, 128) < doubled)
    test(case, "uniform allowance", safe <= F(1, 128) and bound < 3 and peak < 3)
    test(case, "lamp budget", at+F(2, 128) < F(1, 32) and
         (F(127, 200)-F(1, 32))**2 > F(81, 256)+F(1, 64) and
         (F(501, 1000)+F(1, 32))**2 < F(81, 256)-F(1, 64))
    for label, stored, value in zip(("at", "double", "state"), row[6:], (at, doubled, peak)):
        test(case, label+" floor", verify_floor(stored, value))
    test(case, "added bits", b1-b0 in (2, 3), True)
    return b1


def replay(test, details):
    passes = read("passes.csv", "M mode N J P H peak max_h index degree products bank old "
                  "gain9 prime9 nonprime9")
    errors = read("errors.csv", "M mode T9 K9 additive_bits joint_bits at9 double9 state9")
    for size, old, ref, step in OLD:
        h, scales = prepare(size)
        n, j = size**2, len(h)
        for mode, scale in enumerate(scales):
            case = size, mode
            row = next(passes)
            accuracy = next(errors)
            m = int(row[9])
            assert m >= 1
            peak = F(scales[0], scale)
            index = max(range(j), key=h.__getitem__)
            calculated = (*case, n, j, scales[0], scale, peak, h[index], index, m,
                          m*j*j, n*j, 2*old)
            test(case, "costs", list(map(str, calculated)) == row[:13])
            w = 1+F(48, scale-24)
            normalizer = polynomial(w, m)
            test(case, "degree", polynomial(w, m-1) < 2 <= normalizer < F(5, 2))
            spectrum_checks(case, h, scale, m, normalizer, row[13:], test)
            b1 = error_checks(case, m, w, normalizer, accuracy, test)
            test(case, "reference saving", b1+10 <= ref, True)
            test(case, "step saving", b1+10 <= step, True)
            if mode == 0:
                first_m, first_b = m, b1
                test(case, "old comparison", 2*old > 100000*m, True)
            else:
                test(case, "fewer bits", b1 < first_b, True)
                test(case, "fewer passes", m < first_m, True)
                if size >= 7:
                    test(case, "factor two", 2*m < first_m, True)
                test(case, "bank comparison", m*j*j > 20*n*j, True)
                if size == 10:
                    test(case, "higher peak", peak > 7, True)
            if size == 10:
                test(case, "through 100", m < (30 if mode else 100), True)
            if details:
                print(*row)
                print(*accuracy)


def check(details):
    hits, misses, unresolved = 0, [], []

    def test(case, name, ok, forecast=False):
        nonlocal hits
        if ok:
            hits += 1
        elif forecast:
            misses.append((case, name))
        else:
            unresolved.append((case, name))

    replay(test, details)
    print("418 checked eight filter designs, eight error budgets and 458 distorted inputs.")
    print("Hits", hits)
    print("Misses", len(misses), misses)
    print("Unresolved", len(unresolved), unresolved)
    if unresolved:
        raise SystemExit("Resolve differences before interpreting affected tests")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
