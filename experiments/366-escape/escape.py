"""Bound the logarithmic delay coefficient and an early exit from the dip."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
BILLION = 10**9


def constants():
    assert (2-F(19, 100)**2+F(1, 10**6))/4 < F(491, 1000)
    sep = F(4, 5)
    assert 1+1/sep < 3 and 1+1+1 < 2**2
    assert 2*(1+2/sep) == 7
    # q(Y)+2b against (3+4/γ)², coefficient by coefficient.
    assert all(x <= y for x, y in zip((3+2, 2, 6), (9, 24, 16), strict=True))
    assert 2*(1+1/sep)+7+3 <= 16
    assert 2+1+1 == 4 and 2*2+2+3 == 9
    assert 4*2**2 == 16
    assert 2+F(1, 256) < 3 and 3+2 == 5 and F(5, 4)*3**3 < 34
    assert -F(1, 2)+F(1, 4) == -F(1, 4)
    assert F(1, 16) < F(19, 100)
    assert F(1, 128)-F(1, 256) == F(1, 256)
    assert F(3, 2**31) < F(19, 25600)
    assert 3 < 16 and F(1, 2)+2 < 4


def reciprocal(gamma, x, bits):
    scale = 1 << bits
    y = (gamma*gamma+4*x)*scale**2
    k = isqrt(floor(y))
    roots = F(k, scale), F(k+int(k*k != y), scale)
    return tuple((gamma+s)/(2*x) for s in roots)


def rates(j):
    gamma = F(2)**j
    for bits in (128, 256, 512):
        a, b, c = [reciprocal(gamma, x, bits) for x in (1, F(491, 1000), F(4, 25))]
        fields = []
        for interval, rounding in ((a, floor), (b, floor), (c, ceil)):
            lo, hi = (rounding(x*BILLION) for x in interval)
            if lo != hi:
                break
            fields.append(lo)
        if len(fields) < 3 or not (b[0] > 2*a[1] or b[1] <= 2*a[0]):
            continue
        assert fields[0] < fields[1] < fields[2]
        if j == -1:
            assert 2*BILLION < fields[1] and fields[2] < 46*BILLION//10
        return (j, *fields, int(b[0] > 2*a[1]))
    raise ArithmeticError(("rate enclosure", j))


def departure(j):
    gamma = F(2)**j
    kappa = F(1, 2**15)/(gamma+2)
    h = 2/kappa
    c = 16+4/gamma
    rate = F(4, 25)/(gamma+1)
    p = 16*c**3*h**2/rate
    assert 2*c <= 2**16 and rate*(rate+gamma) < F(4, 25)
    for m in range(257):
        delta = F(1, 2**m)
        tests = (2*c*h*delta < F(1, 16), p*delta < c*h,
                 (p+1)*delta < F(1, 256), 3*delta < F(1, 2**31),
                 (5*(p+1)+34)*delta < gamma*rate/4)
        if m and all(tests):
            return j, m, 2*m+16, *previous
        previous = tuple(map(int, tests))
    return j, -1, -1, *previous


def save(name, header, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    coefficients = [rates(j) for j in range(-6, 7)]
    exits = [departure(j) for j in range(-6, 7)]
    assert len(coefficients) == len(exits) == 13
    misses = []
    for a, b in zip(coefficients, coefficients[1:]):
        assert all(a[i] < b[i] for i in (1, 2, 3))
    for j, _, _, _, doubled in coefficients:
        if doubled != (j >= 3):
            misses.append(("doubling", j))
    values = {j: m for j, m, *_ in exits}
    for j, m in values.items():
        if not 1 <= m < 80:
            misses.append(("exponent", j))
        if j and not 0 < values[j-(1 if j > 0 else -1)] < m:
            misses.append(("monotonicity", j))
    if not 0 < values[0] < min(m for j, m in values.items() if j):
        misses.append("minimum")
    if not 0 < values[-1] <= 66:
        misses.append("half damping")
    save("rates.csv", "j old9 lower9 upper9 doubled", coefficients)
    save("exits.csv", "j m exponent prev1 prev2 prev3 prev4 prev5", exits)
    print("366 half damping", coefficients[5], "exit exponents", list(values.values()))
    print("misses", misses)


if __name__ == "__main__":
    main()
