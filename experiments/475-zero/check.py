"""Check smoothness by Fourier differentiation and exact Chebyshev samples."""

import argparse
import csv
from fractions import Fraction as Q
from math import gcd
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SCALE = 10**12


def harmonics(n):
    # Frequencies use theta on the zero-turn ring and 3*theta on the other.
    if n == 0:
        weights = (Q(-23, 27), Q(-25, 54), Q(1, 3), Q(-1, 54))
        amp, freq = Q(249, 1000), Q(2, 5)
    else:
        weights = (Q(199, 200), Q(0), Q(1, 200))
        amp, freq = Q(-151, 1000), Q(6, 5)
    d = {sgn*l: amp*w/2 for l, w in enumerate(weights, 1) for sgn in (-1, 1) if w}
    assert sum(d.values()) == (-Q(249, 1000) if n == 0 else -Q(151, 1000))
    if n == 0:
        assert sum(x*(1 if l % 3 == 0 else Q(-1, 2)) for l, x in d.items()) == Q(249, 1000)
        assert sum(x*(-1 if l % 2 else 1) for l, x in d.items()) == Q(249, 27000)
    return d, freq


def series(d, freq):
    # Write the derivative of order j as exp(i psi)*i^j*A_j.
    # Product rule gives A_(j+1) = d*A_j + A_j' / i.
    coeff = {0: Q(1)}
    for _ in range(4):
        new = {i: i*freq*x for i, x in coeff.items()}
        for i, x in coeff.items():
            for l, w in d.items():
                new[i+l] = new.get(i+l, 0)+x*w
        coeff = {i: x for i, x in new.items() if x}
        # The squared modulus has equal, real coefficients at opposite frequencies.
        angles = {}
        for i, x in coeff.items():
            for l, w in coeff.items():
                h = abs(i-l)
                angles[h] = angles.get(h, 0)+x*w
        last = max(h for h, v in angles.items() if v)
        yield [angles.get(h, Q(0)) for h in range(last+1)]


def grid(cos):
    # Evaluate T_j(a/4096) with the denominator 4096^j kept implicit.
    degree = len(cos)-1
    den = 1
    for v in cos:
        den = den*v.denominator//gcd(den, v.denominator)
    coeff = [int(den*x) << (12*(degree-j)) for j, x in enumerate(cos)]
    best = coarse = -1
    index = None
    for i in range(8193):
        a = i-4096
        prev, curr = 1, a
        total = coeff[0]+coeff[1]*a
        for weight in coeff[2:]:
            prev, curr = curr, 2*a*curr-(prev << 24)
            total += weight*curr
        assert total >= 0
        if i % 32 == 0 and total > coarse:
            index, coarse = i//32, total
        best = max(best, total)
    denominator = den << (12*degree)
    second = sum(abs(val)*j**4 for j, val in enumerate(cos))
    return index, Q(coarse, denominator), Q(best, denominator)+second/(2*8192**2)


def check_variation():
    d, w = harmonics(0)
    for j in range(4):
        # Separate changes from the two independent edge variables.
        changes = Q(1, 5000)*(4*w**j+3*(3*w)**j)/3
        assert changes < Q(1, 2000)
        base = sum(abs(v)*(w*abs(i))**j for i, v in d.items()) if j else Q(2491, 10000)
        assert base+changes < Q(3, 10)
    factor = Q(3, 10)
    for j, counts in enumerate([(1,), (1, 1), (1, 3, 1), (1, 7, 6, 1)], 1):
        change = sum(b*i*factor**(i-1) for i, b in enumerate(counts, 1))/2000
        assert change < Q(4, 1000)
        assert change+(Q(2491, 10000) if j == 1 else Q(245, 1000)) < Q(1, 4)
    # Without the ninth harmonic, evaluate the fourth squared length at 3theta=pi/2.
    simple = {1: Q(-151, 2000), -1: Q(-151, 2000)}
    poly = list(series(simple, Q(6, 5)))[-1]
    assert sum(c*((1, 0, -1, 0)[j % 4]) for j, c in enumerate(poly)) > Q(1, 16)


def angle(q):
    hi = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(49))
    return hi-Q(1, 99*q**99), hi


def control(N, pi, misses):
    z, e = Q(249, 1000), Q(1, 5000)
    right = Q(2, 5)+Q(151, 1000)
    amplitude = [p*p*Q(25, 64) for p in pi]
    factors = [-e*(2*z+e), e*(2*z-e), right**2-(z/27+e)**2]
    fields = []
    for i, factor in enumerate(factors):
        direction = -1 if i == 0 else 1
        size = [direction*x*factor-Q(160, N) for x in amplitude]
        if min(size) <= (Q(116, 100) if i == 2 else Q(22, 100000)):
            misses.append(("diameter", N, i))
        a, b = [(v*SCALE)//1 for v in size]
        assert a == b
        fields.append(direction*a)
    return (N, *fields)


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    tests = table("tests.csv", "n j degree grid peak limit", 8)
    controls = table("controls.csv", "N negative positive opposite", 3)
    check_variation()
    misses = []
    thresholds = [(2491, 2450, 2450, 2450), (1520, 2499, 2499, 2499)]
    for n in (0, 1):
        for j, coeff in enumerate(series(*harmonics(n)), 1):
            i, peak, high = grid(coeff)
            threshold = thresholds[n][j-1]**2*10**4
            row = (n, j, len(coeff)-1, i, -((-peak*SCALE)//1), threshold)
            assert next(tests) == row
            if high*SCALE >= threshold:
                misses.append(("derivative", n, j))
            lower = ((0, 17, 17, 20), (0, 0, 0, 24))[n][j-1]
            if peak*10000 <= lower**2:
                misses.append(("sample", n, j))
            if details:
                print("475 squared derivative", *row, "upper", -((-high*SCALE)//1))
    pi = tuple(4*(x+y) for x, y in zip(angle(2), angle(3)))
    for N in (10**6, 2*10**6, 10**8):
        row = control(N, pi, misses)
        assert next(controls) == row
        if details:
            print("475 pair", *row)
    print("475 verified eight complete derivative bounds and three sets of controls.")
    print("475 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
