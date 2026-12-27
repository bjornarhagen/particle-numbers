"""Audit delay coefficients by quadratic signs and exit sizes by five thresholds."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


ROOT = Path(__file__).resolve().parent
UNIT = 10**9


def rows(name, fields):
    with (ROOT/name).open(newline="", encoding="ascii") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        result = [tuple(map(int, row)) for row in reader]
    assert len(result) == 13
    return result


def margins():
    assert 2_000_000-19**2*100+1 < 4*491_000
    assert F(4, 5) == 2*F(2, 5)
    assert F(9, 4) < 3 and 3 <= 2**2 and F(9, 4)*2+7+3 <= 16
    assert 2+4*F(5, 4) <= 7
    # Subtract 3+2(1+x+3x²) from (3+4x)² at x=0,1,2.
    gaps = [(3+4*x)**2-3-2*(1+x+3*x*x) for x in range(3)]
    c = (gaps[2]-2*gaps[1]+gaps[0])//2
    assert min(gaps[0], gaps[1]-gaps[0]-c, c) > 0
    assert 3+1 == 4 and 2*3+3 == 9 and 2**2*4 <= 16
    assert 16*19 > 100 and 2*256+1 < 3*256
    assert 2*(2+3) == 2*5 and (4+1)*27 < 4*34
    assert F(1, 2)-F(1, 4) == F(1, 4)
    assert 256//128-1 == 1 and 9*256*100 < 19*3*2**31
    assert (2**15)*F(5, 2) < 2**17


def coefficients(row, j):
    saved, old, low, high, flag = row
    assert saved == j and 0 < old < low < high
    g = F(2)**j

    def sign(r, x):
        return x*r*r-g*r-1

    for k, x in ((old, 1), (low, F(491, 1000))):
        assert sign(F(k, UNIT), x) <= 0 < sign(F(k+1, UNIT), x)
    assert sign(F(high-1, UNIT), F(4, 25)) < 0 <= sign(F(high, UNIT), F(4, 25))
    # At twice R(1), the improved quadratic has value
    # 1−(2−4x)(1+γR(1)). It is negative exactly when R(1) exceeds cut.
    cut = (1/(2-4*F(491, 1000))-1)/g
    assert cut > 0 and flag == (sign(cut, 1) < 0)
    if j == -1:
        assert 2*UNIT < low < high < F(23, 5)*UNIT
    return flag


def check_exit(row, j):
    saved, m, budget, *flags = row
    assert saved == j
    g = F(2)**j
    c = 4*(4*g+1)/g
    h = (g+2)*65536
    inv = F(25, 4)*(1+g)
    r = 16*inv*c**2*h
    p = c*h*r
    thresholds = (32*c*h, r, 256*(p+1), 3*2**31, 4*(5*p+39)*inv/g)
    assert 2*c <= 65536 and 1+g*inv < F(4, 25)*inv**2
    if m == -1:
        assert budget == -1
        before = 256
    else:
        assert 1 <= m <= 256 and budget == 2*m+16
        assert 2**m > max(thresholds)
        assert 2*c*2**(2*m) <= 2**budget
        before = m-1
    assert flags == [int(2**before > x) for x in thresholds]
    assert not all(flags)
    return m


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    margins()
    rates = rows("rates.csv", "j old9 lower9 upper9 doubled")
    exits = rows("exits.csv", "j m exponent prev1 prev2 prev3 prev4 prev5")
    misses = []
    for idx, j in enumerate(range(-6, 7)):
        if coefficients(rates[idx], j) != (3 <= j <= 6):
            misses.append(("doubling", j))
        m = check_exit(exits[idx], j)
        if m not in range(1, 80):
            misses.append(("exponent", j))
        if details:
            print("j", j, "bounds in billionths", *rates[idx][2:4], "m", m)
    for index in range(1, 4):
        column = [r[index] for r in rates]
        assert column == sorted(set(column))
    sizes = [r[1] for r in exits]
    for j, (a, b) in enumerate(zip(sizes, sizes[1:]), -6):
        if min(a, b) < 1 or not (a > b if j < 0 else a < b):
            misses.append(("monotonicity", j if j < 0 else j+1))
    if min(sizes) != sizes[6] or sizes.count(min(sizes)) != 1 or sizes[6] <= 0:
        misses.append("minimum")
    if sizes[5] not in range(1, 67):
        misses.append("half damping")
    print("366 checked 13 rate rows, 13 exit rows and analytic margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
