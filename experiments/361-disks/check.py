"""361. Reconstruct disk readings from binomial tails and angular moments."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import comb
from pathlib import Path


BASE = Path(__file__).resolve().parent


def geometry():
    # Equation (4) at K rho² = n/8 gives -4+2/n for the lower
    # comparison and an extra n/(12(n-1)) on top of 6 for the upper.
    assert 1/(1-Q(1, 4)) == Q(4, 3)
    assert 11*64 < 18*(64-21)
    # Radii in units of 1/1024. Check both possible directions.
    assert 3*257**2*100 <= 19*1024**2
    change = max(Q(257, 254), Q(258, 255))-1
    assert change == Q(3, 254)
    for n in (2, 32):
        assert -4*n+2 <= -2*n
        slope = Q(7, 2*n)
        assert 4 < 6+Q(n, 12*(n-1)) <= 2*n*slope
        assert slope*(Q(n, 8)-Q(n, 32)) == Q(21, 64)
        assert 19*8 <= 100*n
        assert slope*Q(19, 100)+change*n+Q(2, 9) < Q(2, 3)


def fraction(degree, pixels):
    """Use integer weights for u and 1-u in the binomial tail."""
    a = pixels*pixels
    b = (1024*32)**2
    trials = 2*degree+1
    mass = sum(comb(trials, j)*a**j*b**(trials-j) for j in range(degree+1, trials+1))
    return Q(mass, (a+b)**trials)


def distorted(degree, step):
    # Take both extrema of the movement and independent reading errors.
    def readings(radius):
        return [fraction(degree, radius+delta)*gain
                for delta, gain in product({-step, step}, (9, 11))]

    ratios = [o/i/2**(2*degree+2) for i, o in product(readings(128), readings(256))]
    return min(ratios), max(ratios)


def shifted_power(degree, size):
    """Use units of the shift 1/32, omitting a common length factor.

    With t = (32s)^2, the integrand is (t + 1 + 2 sqrt(t) cos θ)^l.
    The angular mean of (2 cos θ)^(2k) is binom(2k,k).
    """
    total = Q(0)
    for k in range(degree//2+1):
        weight = comb(degree, 2*k)*comb(2*k, k)
        rest = degree-2*k
        for j in range(rest+1):
            exponent = k+j+1
            total += weight*comb(rest, j)*Q(size**(2*exponent), exponent)
    # The reduced intensity factor is smallest at radius (size+1)/32.
    attenuation = Q(1024**2, 1024**2+(size+1)**2)**(2*(degree+1))
    assert total > 0 and 0 < attenuation < 1
    return total, total*attenuation


def check_limits(results, degree, name, limits, expect_low=False):
    left, right = limits
    assert 0 < left <= right
    if 2*right < 1:
        outcome = "low"
    elif left > 2:
        outcome = "high"
    elif 2*left > 1 and right < 2:
        outcome = "correct"
    else:
        outcome = "open"
    results[name, degree, outcome] = outcome == ("low" if expect_low else "correct")


def reconstruct(degree, results):
    inside, outside = (fraction(degree, x) for x in (128, 256))
    assert 0 < inside < outside < 1
    divisor = 1 << (2*degree+2)
    scaled = outside/inside/divisor
    centered = distorted(degree, 0)
    assert centered[0]*11 == 9*scaled and centered[1]*9 == 11*scaled
    check_limits(results, degree, "centered", centered)

    required = 20000*inside.denominator
    count, remainder = divmod(required, inside.numerator)
    count += int(remainder != 0)
    assert (count-1)*inside.numerator < required <= count*inside.numerator
    assert 100/inside+100/outside <= Q(count, 100)
    cap = 1000**4
    bound = Q(1) if cap*outside >= 1 else outside*cap
    results["photon budget", degree] = (count > cap) == (degree > 0)
    results["one photon", degree] = (100*bound >= 1) == (degree < 3)

    moved = distorted(degree, 1)
    assert moved[0] < centered[0] and moved[1] > centered[1]
    check_limits(results, degree, "movement", moved)
    ratios = [y/(divisor*x) for x, y in product(shifted_power(degree, 4),
                                                shifted_power(degree, 8))]
    offset = min(ratios), max(ratios)
    check_limits(results, degree, "displaced", offset, degree >= 5)
    return [degree, inside, outside, scaled, count, bound], [degree, *moved, *offset]


def compare(name, fields, expected):
    with (BASE / name).open(newline="", encoding="ascii") as handle:
        records = csv.reader(handle, strict=True)
        assert next(records) == fields.split(), name
        rows = list(records)
    assert len(rows) == len(expected) == 16, name
    for degree, row in enumerate(rows):
        assert row == list(map(str, expected[degree])), (name, degree)


def main(details):
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    geometry()
    results = {}
    signals, offsets = [], []
    for degree in range(16):
        signal, bounds = reconstruct(degree, results)
        signals.append(signal)
        offsets.append(bounds)
    compare("signals.csv", "l inner outer ratio photons hit_upper", signals)
    compare("offsets.csv", "l moved_lo moved_hi shifted_lo shifted_hi", offsets)
    if details:
        for signal, bounds in zip(signals, offsets, strict=True):
            print("l", signal[0], "photons", signal[4], "shifted bounds in millionths",
                  *(round(10**6*v) for v in bounds[-2:]))
    print("361 checked 16 signal and 16 offset rows")
    print(len(results)-sum(results.values()), "missed forecasts")
    for item, passed in results.items():
        if not passed:
            print("miss", *item)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
