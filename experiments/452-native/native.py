"""One damped twist. Integrate the scalar equation and bound its full residual."""

import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from operator import mul
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 1 << 152
DEGREE = 42
COUNTS = [*range(1, 101), 144, 233, 377, 466, 610, 754, 987]


def atan_bounds(q):
    terms = [F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(41)]
    return sum(terms[:-1]), sum(terms)


def attenuation(t):
    """Alternating bounds for exp(−t/2)."""
    assert 0 < t < 4
    term = total = F(1)
    for j in range(1, 50):
        term *= -t/(2*j)
        total += term
    return total, total-term


def clock():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    pi0, pi1 = 16*a-4*d, 16*b-4*c
    scale = 1 << 144
    root = isqrt(5*scale**2)
    r0, r1 = F(root, scale), F(root+1, scale)
    assert F("3.14159") < pi0 < pi1 < F("3.14160")
    assert F("2.236") < r0 < r1 < F("2.237")
    low = 5*pi0*(3-r1)/4
    high = 5*pi1*(3-r0)/4
    dt = F(1, 1 << 112)
    tick = dt*floor(low/dt)
    assert F("2.999") < tick < low < high < tick+dt < 3
    lower, upper = attenuation(tick)
    assert upper-lower+dt < F(1, 1 << 96)
    assert F(".222") < attenuation(F("3.001"))[0]
    assert attenuation(F("2.999"))[1] < F(".224")
    assert attenuation(F(1))[1] < F(2, 3)
    return tick, dt, (lower-dt, upper)


def step(position, slope, factors):
    """p(r)=sum c_j r^j/UNIT. Primes refer to r on [0,1].

    Denominator A·UNIT converts the integer residual back to
    p″+Hp′/2+H²((k²−1)p+p³). All high powers are included.
    """
    A, B, C, D = factors
    p = [position, slope]
    squared = []
    residual = 0
    for j in range(DEGREE-1):
        row = p[:j+1]
        squared.append(sum(map(mul, row, reversed(row))))
        cube = sum(map(mul, squared, reversed(row)))
        rest = B*(j+1)*p[j+1] + C*p[j] + D*cube
        den = (j+1)*(j+2)*A
        nxt = (-rest + den//2)//den
        p.append(nxt)
        residual += abs(nxt*den + rest)
    # Complete the square and cube beyond the last fitted power.
    for j in range(DEGREE-1, 3*DEGREE+1):
        row = p[:j+1]
        start = max(0, j-DEGREE)
        if j <= 2*DEGREE:
            squared.append(sum(map(mul, p[start:], reversed(row))))
        cube = sum(map(mul, squared[start:], reversed(row)))
        left = B*(j+1)*p[j+1] if j < DEGREE else 0
        value = C*p[j] if j <= DEGREE else 0
        residual += abs(left + value + D*cube)
    return sum(p), sum(j*c for j, c in enumerate(p)), residual


def integrate(n, rest, t, dt, threshold):
    k = F(2*n, 5)
    w = max(F(1), k)
    steps = max(64, ceil(6*w))
    H = t/steps
    h, d = H.as_integer_ratio()
    A = 50*d*d*UNIT**2
    factors = (A, 25*h*d*UNIT**2, 2*h*h*(4*n*n-25)*UNIT**2, 50*h*h)
    pos = UNIT
    slope = 0 if rest else -(5*h*UNIT//(4*d))
    initial = abs(F(slope, UNIT) + (0 if rest else 5*H/4))
    error = 0
    for _ in range(steps):
        pos, slope, residue = step(pos, slope, factors)
        error += residue
    radius = (initial + F(error, A*UNIT)) * (1 << 27)/(H*w)
    assert radius < F(1, 1 << 48), (n, rest, steps, float(radius))
    # |a|<7/4, so multiplying the total amplitude error by four
    # bounds the brightness error, including the small time shift.
    width = 4*(radius+(k+2)*dt)
    center = F(pos**2, UNIT**2)
    low, high = center-width-threshold[1], center+width-threshold[0]
    result = floor(low*(1 << 30))
    assert result == floor(high*(1 << 30)), (n, rest, t, "rounding")
    assert low > 0 or high < 0, (n, rest, t, "sign")
    return result, int(low > 0), min(abs(low), abs(high))


def save(name, header, rows):
    with (BASE/name).open("w", newline="", encoding="ascii") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    tick, dt, threshold = clock()
    labels = [1, 2]
    while labels[-1] < max(COUNTS):
        labels.append(labels[-1]+labels[-2])
    tests, controls = [], []
    misses, rest, three = [], [], []
    widths = []
    calls = {}
    for n in COUNTS:
        truth = int(n in labels)
        main_gap, light, margin = integrate(n, False, tick, dt, threshold)
        old_gap, still, _ = integrate(n, True, tick, dt, threshold)
        alt_gap, late, _ = integrate(n, False, F(3), 0, threshold)
        tests.append((n, truth, main_gap, light))
        controls.append((n, old_gap, still, alt_gap, late))
        if light != truth:
            misses.append(n)
        if still != truth:
            rest.append(n)
        if late != truth:
            three.append(n)
        if n >= 100 and margin <= F(1, 8*n*n):
            widths.append(n)
        calls[n] = late
        if n % 25 == 0 or n > 100:
            print("452 scalar checked through", n, flush=True)
    assert len(tests) == len(controls) == 107
    predictions = {
        "tail": not any(n >= 100 for n in misses),
        "tail margins": not widths,
        "rest tail": not any(row[2] for row in controls if row[0] >= 400),
        "95 of 99": sum(n < 100 for n in misses) <= 4,
        "99 of 99": not any(n < 100 for n in misses),
        "rest misses": sum(n < 100 and n in labels for n in rest) >= 3,
        "three": [calls[n] for n in (233, 377, 610, 466)] == [1, 0, 0, 1],
    }
    print("452 wrong calls in order of main, rest, rounded", misses, rest, three)
    print("452 margin misses", widths)
    print("452 forecast misses", [p for p in predictions if not predictions[p]])
    save("tests.csv", "n fib gap30 bright", tests)
    save("controls.csv", "n rest30 rest three30 three", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
