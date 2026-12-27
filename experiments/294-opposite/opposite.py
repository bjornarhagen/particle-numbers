"""294. Bound the average test and unwrap noisy opposite-pair readings."""
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 10**10
SCALE = 10**28


def integrals(i):
    # The K term multiplier is below one. Term j loses at most
    # j units. E loses one more per term, hence 256**2 units suffice.
    assert 0 <= 8*i <= 7*GRID
    term = k = e = SCALE
    for j in range(1, 256):
        term = term * (2*j-1)**2 * i // (4*j*j*GRID)
        k += term
        e -= term // (2*j-1)
    tol = F(256**2, SCALE) + 8*F(7, 8)**256
    return F(k, SCALE), F(e, SCALE), tol


def boundary(tau):
    lo, hi = 0, 7*GRID//8

    def above(i):
        k, e, err = integrals(i)
        gap = 2*e - (1+tau)*k
        assert abs(gap) > (3+tau)*err
        return gap > 0

    assert above(lo) and not above(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if above(mid):
            lo = mid
        else:
            hi = mid

    def budget(i, sign):
        # K and U both increase. Bound U=E-(1-s)K by interval subtraction.
        k, e, err = integrals(i)
        u = (e + sign*err) - (1-F(i, GRID))*(k - sign*err)
        return isqrt(int(10**16 * (k + sign*err)*u))

    return tau, F(lo, GRID), F(hi, GRID), F(budget(lo, -1), 10**8), F(budget(hi, 1)+1, 10**8)


def sine(b):
    term = total = F(1)
    for j in range(1, 17):
        term *= -2*b*b/(j*j)
        total += term
    assert abs(total) > abs(term * 2*b*b/17**2)
    return 1 if total > 0 else -1


def parity(angles):
    # Units of pi. The closing sample must be the conjugate of the first.
    start = current = angles[0]
    for x in angles[1:] + [-start]:
        change = (x-current+1) % 2 - 1
        assert abs(change) < 1
        current += change
    turns = (start+current)/2
    assert turns.denominator == 1
    return turns % 2


def controls(m, clustered, error):
    # Put the entire sweep in the closing gap, longest in both designs.
    sites = [F(j, 2*m if clustered else m) for j in range(m)]
    gap = 1-sites[-1]
    a = F(1, 2)-error
    b2 = a*a/gap
    common = F(1, 2)
    assert (1-a)-common == common-a == error
    correct = 0
    for n in (4, 5):
        for sign in (-1, 1):
            true = n + sign*a*F(999, 1000)
            for initial in (-error, error):
                for multiplier in (1, -1):
                    readings = [(true+initial*multiplier**j) % 2 for j in range(m)]
                    correct += parity(readings) == n % 2
    return m, "cluster" if clustered else "equal", error, gap, b2, correct


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    thresholds = [boundary(t) for t in (0, F(1, 8), F(1, 4), F(1, 2))]
    rows = [controls(m, clustered, err)
            for m in (1, 2, 3, 4, 8, 16, 64) for clustered in range(1+(m > 1))
            for err in (0, F(1, 16), F(1, 4))]
    save("thresholds.csv", "noise s_low s_high B_low B_high", thresholds)
    save("controls.csv", "pairs spacing error_over_pi gap_over_pi B_squared correct_of_16", rows)
    print("294 sine signs", [sine(F(i, 100)) for i in (84, 85, 86)],
          "angle misses", sum(16-r[-1] for r in rows))
