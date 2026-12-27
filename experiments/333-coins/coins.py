"""333. Certified cosine bounds and exact frequency interval comparisons."""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def prefixes(b):
    # Return 4^b times each allowed truncated radius in ascending order.
    values = [1]
    for _ in range(b):
        values = [4*x+bit for x in values for bit in (0, 1)]
    return values


def derivative(n, top, base):
    # X=p/unit. Evaluate 2s - 4X + 2X²/s with s between a/unit and b/unit.
    unit = 10**48
    assert unit % base == 0
    p = top*(unit//base)
    a = isqrt(p*p+(n*unit)**2)
    b = a+1
    lo = ((2*(a-2*p)*b+2*p*p) << 32)//(unit*b)
    hi = ((2*(b-2*p)*a+2*p*p) << 32)//(unit*a)
    assert lo == hi, ("Unresolved derivative floor", n, top, base)
    return lo


def average(n, t, depth, terms):
    base = 4**depth
    total = 0
    for x in prefixes(depth):
        numerator = t*derivative(n, x, base)
        denominator = base << 32
        factor = 1
        for _ in range(terms):
            denominator *= 4
            nearest = (numerator+denominator//2)//denominator
            gap = abs(numerator-nearest*denominator)
            distance = max(0, (gap << 16)//denominator-1)
            factor *= (1 << 30)-distance**2
        total += factor
    return Fraction(total, 1 << (depth+30*terms))


def resonances():
    for s in (1, 2, 4, 8, 16):
        for j in range(4, 25, 4):
            t = 4**j//2
            depth = j//2+3
            terms = j-depth+4
            mean = average(4**s, t, depth, terms)
            error = Fraction(4*22*t, 9*7*4**(2*depth))
            yield s, j, depth, terms, mean, error, min(1, mean+error)


def within(a, r, b, s, unit):
    """Compare ν_a(r/unit) ≤ ν_b(s/unit) + 3/unit."""
    # After the substitution in PLAN, the test is
    # 2sA sqrt(s² + b² unit²) >= B unit + 2s² A.
    r2, s2 = r*r, s*s
    aa = 4*(r2-s2)+6*unit
    bb = 4*r2*(a*a*unit-3)-(4*s2*b*b+9)*unit
    left = 2*s*aa
    right = bb*unit+s*left
    # The signed square x |x| is increasing on the entire real line.
    return left*abs(left)*(s2+(b*unit)**2) >= right*abs(right)


def possible(n, m, unit, starts):
    # Common denominator 300·4^b gives interval width 100 and tolerance 3.
    count = 0
    index = 0
    for x in starts:
        while index < len(starts) and not within(n, x, m, starts[index]+100, unit):
            index += 1
        if index == len(starts):
            break
        if within(m, starts[index], n, x+100, unit):
            count += 1
    return count


def translation(unit, starts):
    index = count = 0
    for x in starts:
        target = x+unit//4
        while index < len(starts) and starts[index]+103 < target:
            index += 1
        if index == len(starts):
            break
        if starts[index] <= target+103:
            count += 1
    return count


def overlaps():
    for m in (4, 16, 64, 256, 1024):
        n = m+1
        h = 0
        while 4**h*(n-m) < 4*n:
            h += 1
        for depth in range(2, 17, 2):
            unit = 300*4**depth
            starts = [300*x for x in prefixes(depth)]
            count = possible(n, m, unit, starts)
            bound = (1-Fraction(1, 2**h))**(depth//h)
            yield (n, m, depth, h, count, Fraction(count, 2**depth), bound,
                   translation(unit, starts))


def save(name, columns, rows):
    with (HERE/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("resonance.csv", "s j b K average error upper", resonances())
    save("overlap.csv", "n m b h ambiguous fraction bound shifted", overlaps())
