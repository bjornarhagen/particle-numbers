"""361. Exact disk intensities, photon budgets and center offsets."""
import csv
from fractions import Fraction as F
from math import ceil, comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
A, R = F(1, 8), F(1, 4)
MOVE, SHIFT = F(1, 1024), A/4
GAIN = F(11, 9)
BUDGET = 10**12


def margins():
    assert 0 < MOVE < A and R == 2*A
    assert 3*R**2 <= F(1, 4)
    assert 3*(R+MOVE)**2 <= F(19, 100)
    change = max((R+MOVE)/(2*(A-MOVE)), 2*(A+MOVE)/(R-MOVE))
    assert change == 1+F(3, 254)
    for n in range(2, 33, 2):
        # In units of K, the extreme value of K rho² is n/8.
        end = F(n, 8)
        lower, upper = F(-2, n), F(7, 2*n)
        assert 2*n*lower+4*lower**2*end <= -2
        assert -lower*end == F(1, 4)
        peak = 1/(1+lower*end)
        assert peak == F(4, 3)
        assert 6+end*peak/(2*(n-1)) <= 7 == 2*n*upper
        assert upper > abs(lower)
        error = upper*end*(1-(A/R)**2)
        assert error == F(21, 64)
        assert GAIN/(1-error) < 2
        assert F(19, 100) <= end
        assert upper*F(19, 100)+n*(change-1)+(GAIN-1) < F(2, 3)


def light(degree, radius):
    """Expand (1-t)^degree and integrate each monomial exactly."""
    def integral(limit):
        return sum((-1)**j*comb(degree, j)*limit**(degree+j+1)/(degree+j+1)
                   for j in range(degree+1))

    u = radius**2/(32**2+radius**2)
    return integral(u)/integral(F(1))


def shifted(degree, radius):
    """Bound a displaced disk after removing the common image factor."""
    power = sum(comb(degree, j)**2 * SHIFT**(2*(degree-j)) * radius**(2*j+2)/(j+1)
                for j in range(degree+1))
    return power/(1+((radius+SHIFT)/32)**2)**(2*degree+2), power


def classify(low, high):
    assert 0 < low <= high
    if F(1, 2) < low and high < 2:
        return "correct"
    if high < F(1, 2):
        return "low"
    if low > 2:
        return "high"
    return "open"


def profile(degree, misses):
    norm = 4**(degree+1)
    inside, outside = light(degree, A), light(degree, R)
    assert 0 < inside < outside < 1
    ratio = outside/(inside*norm)
    centered = classify(ratio/GAIN, ratio*GAIN)
    if centered != "correct":
        misses.append(("centered", degree, centered))

    photons = ceil(20000/inside)
    assert (photons-1)*inside < 20000 <= photons*inside
    assert 100/(photons*inside)+100/(photons*outside) <= F(1, 100)
    hit = min(1, BUDGET*outside)
    if (photons <= BUDGET) != (degree == 0):
        misses.append(("photon budget", degree))
    if (hit < F(1, 100)) != (degree >= 3):
        misses.append(("one photon", degree))
    signal = [degree, inside, outside, ratio, photons, hit]

    low = light(degree, R-MOVE)/(light(degree, A+MOVE)*norm*GAIN)
    high = light(degree, R+MOVE)*GAIN/(light(degree, A-MOVE)*norm)
    assert low < ratio/GAIN < ratio*GAIN < high
    moved = classify(low, high)
    if moved != "correct":
        misses.append(("movement", degree, moved))

    inner_min, inner_max = shifted(degree, A)
    outer_min, outer_max = shifted(degree, R)
    assert 0 < inner_min <= inner_max and 0 < outer_min <= outer_max
    left = outer_min/(norm*inner_max)
    right = outer_max/(norm*inner_min)
    displaced = classify(left, right)
    if displaced != ("correct" if degree <= 4 else "low"):
        misses.append(("displaced", degree, displaced))
    return signal, [degree, low, high, left, right]


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    margins()
    misses = []
    signals, offsets = zip(*(profile(d, misses) for d in range(16)), strict=True)
    for name, fields, rows in (
        ("signals.csv", "l inner outer ratio photons hit_upper", signals),
        ("offsets.csv", "l moved_lo moved_hi shifted_lo shifted_hi", offsets),
    ):
        assert len(rows) == 16
        with (HERE / name).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
    print("361 wrote 16 signal and 16 offset rows")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
