"""364. Independent geometric series and log likelihood rate checks."""
import argparse
import csv
from fractions import Fraction as Q
from math import ceil, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
BITS = 192
S = 2**BITS


class Inconclusive(Exception):
    """Intervals need refinement before a strict test."""


def exact(v):
    x = Q(v)*S
    return x//1, -((-x)//1)


def add(*args):
    return sum(x for x, _ in args), sum(y for _, y in args)


def sub(x, y):
    return x[0]-y[1], x[1]-y[0]


def scale(x, n, den=1):
    assert den > 0
    a, b = (x if n >= 0 else x[::-1])
    return a*n//den, -((-b*n)//den)


def times(x, y):
    corners = [a*b for a in x for b in y]
    return min(corners)//S, -((-max(corners))//S)


def divide(x, y):
    if min(x) < 0 or min(y) <= 0:
        raise Inconclusive("positive quotient")
    return x[0]*S//y[1], -((-x[1]*S)//y[0])


def above(x, y):
    if x[0] > y[1]:
        return True
    if x[1] < y[0]:
        return False
    raise Inconclusive("comparison")


def units(v, decimals, up=False):
    k = (-1 if up else 1)*10**decimals
    # Use floor at both endpoints, including after negation for ceilings.
    a, b = min(k*t for t in v)//S, max(k*t for t in v)//S
    if a != b:
        raise Inconclusive("decimal field")
    return -a if up else a


def power(x, n):
    result = (S, S)
    while n:
        if n % 2:
            result = times(result, x)
        n //= 2
        if n:
            x = times(x, x)
    return result


def minus_log(z):
    """Sum −log(1−z) for a rational 0 ≤ z ≤ 1/2."""
    assert 0 <= z <= Q(1, 2)
    x = exact(z)
    term = x
    total = (0, 0)
    for i in range(1, BITS+2):
        total = add(total, scale(term, 1, i))
        term = times(term, x)
    return total[0], total[1]+2*term[1]


def logarithm(x):
    def endpoint(value):
        v = Q(value, S)
        assert v > 0
        exponent = 0
        while v < 1:
            v *= 2
            exponent -= 1
        while v >= 2:
            v /= 2
            exponent += 1
        return add(scale(LOG2, exponent), minus_log(1-1/v))
    return endpoint(x[0])[0], endpoint(x[1])[1]


def exp_negative(x):
    """Enclose exp(−x) via the positive exponential, x ≥ 0."""
    assert x[0] >= 0
    steps = 0
    while 2*x[1] >= S:
        x = scale(x, 1, 2)
        steps += 1
    total = term = (S, S)
    for k in range(1, BITS+1):
        term = scale(times(term, x), 1, k)
        if term[1] <= 2:
            break
        total = add(total, term)
    total = (total[0], total[1]+2*term[1])
    for _ in range(steps):
        total = times(total, total)
    return divide((S, S), total)


def check_wave(L):
    assert L >= 8 and L**2 >= 32
    for m in (3, 4):
        assert (2*m+4)*(m+1) <= 64
        for x in (1, 2, 13, 64, 256, 1024):
            # Differentiate log(H) = m/2 log(x/(64+x)) - log(1+x/L²).
            d = Q(m, 2*x)-Q(m, 2*(x+64))-Q(1, L*L+x)
            dd = -Q(m, 2*x*x)+Q(m, 2*(x+64)**2)+Q(1, (L*L+x)**2)
            lhs = 4*(x*(d*d+dd)+d)-Q(m*m, x)
            radial = -Q(128*m*(m+1)+m*m*x, (x+64)**2)
            mixed = -Q(256*m, (64+x)*(L*L+x))
            outer = Q(4*(x-L*L), (L*L+x)**2)
            assert lhs == radial+mixed+outer
    # (6x−2)/(1+x)² has only one critical point for x=z²≥0.
    for x in (Q(0), Q(5, 3)):
        assert abs((6*x-2)/(1+x)**2) <= 2
    assert Q(9, 2) > 3+1+Q(16, 64)-Q(9, 16)
    assert 3+Q(9, 16)-1 < Q(9, 2)


def constants():
    # I_j = 1/j − I_(j−1) for the integral of t^j/(1+t).
    value = LOG2
    for j in range(1, 7):
        value = sub(exact(Q(1, j)), value)
    H = sub(scale(value, 7), exact(Q(1, 2)))
    assert above(H, exact(0))
    comparison = sub(scale(LOG2, 7), exact(Q(289, 60)))
    assert comparison[0] <= H[1] and H[0] <= comparison[1]
    assert (18-Q(101, 100))**2 < 4*18*4*Q(101, 100)
    return H


def normalizations(size):
    """Sum a k d^(k−1)/(k+p), sharing bounds on the powers for all p."""
    lower, upper = [0]*3, [0]*3
    lo = hi = S
    for k in range(1, size*(BITS+1)+1):
        for j in range(3):
            divisor = 2*k+6+j
            lower[j] += 2*k*lo//divisor
            upper[j] -= (-2*k*hi)//divisor
        # d=1−1/size. The remaining normalized tail is at most d^k.
        lo -= (lo+size-1)//size
        hi -= hi//size
    return [(x//size, -((-y)//size)+hi) for x, y in zip(lower, upper, strict=True)]


def first_crossing(factor, level):
    left, right = 0, 1
    while above(power(factor, right), level):
        left, right = right, 2*right
    while right > left+1:
        mid = (left+right)//2
        if above(power(factor, mid), level):
            left = mid
        else:
            right = mid
    assert above(power(factor, right-1), level)
    assert above(level, power(factor, right))
    return right


def exposure_rows(H, results):
    previous = None
    cutoffs = [exact(Q(4*99, 100**2)), exact(Q(2, 100))]
    for j in range(1, 7):
        ratio = 2**j
        size = ratio**2
        check_wave(8*ratio)
        z3, zhalf, z4 = normalizations(size)
        assert above(z4, exact(0)) and above(exact(1), z3)
        assert above(z3, zhalf) and above(zhalf, z4)
        square = divide(times(zhalf, zhalf), times(z3, z4))
        affinity = isqrt(square[0]*S), isqrt(square[1]*S)+1
        assert above(affinity, exact(0)) and above(exact(1), affinity)
        loss = scale(sub(exact(1), affinity), size)
        counts = [first_crossing(x, level)
                  for x, level in zip((square, affinity), cutoffs, strict=True)]
        assert 0 < counts[0] < counts[1]
        for i, name in enumerate(("necessary", "sufficient")):
            if previous:
                results["decrease", name, ratio] = counts[i] < 4*previous[i]
            if j == 6:
                base = scale(logarithm(cutoffs[i]), -1)
                scaled = scale(H, (2-i)*counts[i]*4, size)
                results["limit", name, ratio] = (above(scaled, scale(base, 3))
                                                  and above(scale(base, 5), scaled))
        previous = counts
        yield [ratio, *(units(x, 12) for x in (z3, zhalf, z4, affinity, loss)), *counts]


def cumulative(m, end):
    """From zero to w=end via the power series in u=w/(1+w)."""
    v = end/(1+end)
    n, d = v.numerator, v.denominator
    term = exact(v**m)
    total = exact(0)
    for k in range(1, ceil((BITS+10)/(1-v))+1):
        term = scale(term, n, d)
        total = add(total, scale(term, k, m+k))
    tail = scale(term, n, d-n)
    return total[0], total[1]+tail[1]


def grid(x, y):
    # Compute y^(j/256) x^(1−j/256) by successive equal log steps.
    assert above(x, y) and above(y, exact(0))
    drop = sub(logarithm(x), logarithm(y))
    step = exp_negative(scale(drop, 1, 256))
    power_xy = x
    scores = []
    for j in range(257):
        linear = add(x, scale(sub(y, x), j, 256))
        scores.append(sub(linear, power_xy))
        power_xy = times(power_xy, step)
    assert scores[-1][0] <= 0 <= scores[-1][1]
    return scores, times(x, times(drop, drop))


def ratio_rate(inside, ring):
    rates = []
    for m in (3, 4):
        x, y = inside[m-3], ring[m-3]
        left, right = scale(x, 511), y
        if above(left, right) != (m == 3):
            return exact(0)
        delta = sub(logarithm(left), logarithm(right))
        if m == 3:
            root = exp_negative(scale(delta, 511, 512))
        else:
            root = divide(exact(1), exp_negative(scale(delta, -511, 512)))
        rates.append(sub(add(x, y), scale(times(x, root), 512)))
    out = min(x[0] for x in rates), min(x[1] for x in rates)
    assert above(out, exact(0))
    return out


def disk_rows(H, results):
    rates = {}
    for j in (-5, *range(-3, 4)):
        radius = Q(2)**j
        end = radius**2
        inner = [cumulative(m, end/4) for m in (3, 4)]
        annulus = [sub(cumulative(m, end), inner[m-3]) for m in (3, 4)]
        first, correction1 = grid(*inner)
        second, correction2 = grid(*annulus)
        scores = [add(x, y) for x, y in zip(first, second, strict=True)]
        low = max(t[0] for t in scores), max(t[1] for t in scores)
        high = add(low, scale(add(correction1, correction2), 1, 2**19))
        assert above(low, exact(0)) and above(high, low)
        rule = ratio_rate(inner, annulus)
        assert rule[0] >= 0 and above(high, rule)
        rates[radius] = low, high
        results["positive rate", radius] = (rule != exact(0)) == (j < 0)
        if j < 0:
            results["half grid rate", radius] = above(low, scale(rule, 2))
        if j == -5:
            results["small disks", radius] = above(scale(H, 1, 10**9), high)
        values = [inner[0], annulus[0], inner[1], annulus[1], low, high, rule]
        yield [radius, *(units(x, 24, i == 5) for i, x in enumerate(values))]
    candidate = rates[4][0]
    results["half full rate", 4] = above(candidate, scale(H, 101, 200))
    for radius, (_, high) in rates.items():
        if radius != 4:
            results["best disks against", radius] = above(candidate, high)


def compare(file, fields, rows, count):
    with (BASE / file).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == fields.split(), file
        stored = list(reader)
    assert len(stored) == len(rows) == count, file
    for i, row in enumerate(rows):
        assert stored[i] == [str(value) for value in row], (file, i+1)


def main(details):
    global BITS, S, LOG2
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for BITS in (192, 384, 768):
        S = 2**BITS
        LOG2 = minus_log(Q(1, 2))
        results = {}
        try:
            H = constants()
            exposures = list(exposure_rows(H, results))
            apertures = list(disk_rows(H, results))
            break
        except Inconclusive as error:
            print("unresolved at", BITS, "bits", error)
    else:
        raise SystemExit("Unresolved bounds.")
    compare("exposures.csv", "width z3 zhalf z4 affinity scaled_loss necessary sufficient",
            exposures, 6)
    compare("apertures.csv", "rho inner3 annulus3 inner4 annulus4 grid upper ratio",
            apertures, 8)
    if details:
        print("H in trillionths", units(H, 12))
        for row in exposures:
            print("width ratio", row[0], "necessary", row[-2], "sufficient", row[-1])
        for row in apertures:
            print("rho", row[0], "grid, upper and ratio rate in units of 10^-24", *row[-3:])
    print("364 checked 6 exposures and 8 apertures at", BITS, "bits")
    print(len(results)-sum(results.values()), "missed forecasts")
    for key, passed in results.items():
        if not passed:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
