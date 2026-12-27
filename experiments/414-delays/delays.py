"""Bound the five rates and compare quantized delays using exact grids."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
D, S, R, G = 10**38, 10**80, 10**48, 10**10
OUTER = ((2276003154, 2276049542), (6840840672, 6840887334))
MISSES = []


def save(file, header, rows):
    with (HERE/file).open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def square(x, side):
    # Positive square root, with floor (side 0) or ceiling (side 1).
    lower = isqrt(floor(x*S*S))
    return F(lower+int(side and lower**2 < x*S*S), S)


def bracket_sign(index):
    z = F(index, D)
    low = [square(x, 0) for x in (z, 1+z/2)]
    high = [square(x, 1) for x in (z, 1+z/2)]
    for _ in range(20):
        a, b = low
        u, v = high
        low = [square(a*b, 0), F(floor((a+b)*S/2), S)]
        high = [square(u*v, 1), F(ceil((u+v)*S/2), S)]
        if 32*low[0]**2 > 1:
            return 1
        if 32*high[1]**2 < 1:
            return -1
    raise ArithmeticError("mean comparison unresolved")


def standing():
    i, j = 0, D//10**6
    assert bracket_sign(i) == -1 and bracket_sign(j) == 1
    while j > i+1:
        k = (i+j)//2
        if bracket_sign(k) > 0:
            j = k
        else:
            i = k
    return i, j


def rounded_root(x, offset, side):
    ends = [(floor, ceil)[side]((square(x, k)-offset)*R) for k in (0, 1)]
    if ends[0] != ends[1]:
        raise ArithmeticError("square root rounding unresolved")
    return ends[0]


def eigenvalue(mode, delta, side):
    if mode <= 2:
        k = F(OUTER[mode-1][1-side], 2**35)
        a, b = 2*k*k, 1-k*k-F(1-side, 2*10**6)
        return rounded_root(a*a-a*b+b*b, (a+b)/2, side)
    x = F(delta[1-side if mode == 3 else side], D)
    if mode in (3, 4):
        value = F(1, 2)+(x if mode == 4 else -x)/4
        return (floor, ceil)[side](R*value)
    return rounded_root(1+3*x*x/4, 1, side)


def rate_table():
    pair = standing()
    if not 30*D < 10**8*pair[0] < 10**8*pair[1] < 32*D:
        MISSES.append("standing gap")
    out = []
    ranges = ((F(".49"), F(".50")), (F(".43"), F(".44")),
              (F(".4999999"), F(".5")), (F(".5"), F(".5000001")),
              (F(6, 10**14), F(8, 10**14)))
    for mode, (low, high) in enumerate(ranges, 1):
        y = [eigenvalue(mode, pair, k) for k in (0, 1)]
        rates = [rounded_root(F(1, 16)+F(t, R), F(1, 4), i) for i, t in enumerate(y)]
        assert 0 < y[0] < y[1] and 0 < rates[0] < rates[1]
        if not low*R < rates[0] < rates[1] < high*R:
            MISSES.append(("rate", mode))
        out.append((mode, *(pair if mode > 2 else (0, 0)), *y, *rates))
    for i, row in enumerate(out):
        for other in out[:i]:
            if max(row[5], other[5]) <= min(row[6], other[6]):
                MISSES.append(("rate overlap", row[0], other[0]))
    b, c, r = out[2:]
    if not c[6]*10**6 < 1000001*b[5]:
        MISSES.append("imaginary ratio")
    if not (6*10**12 < F(b[5], r[6]) <= F(b[6], r[5]) < 8*10**12):
        MISSES.append("real ratio")
    return out


def logarithm():
    lo = sum(F(2, (2*j+1)*3**(2*j+1)) for j in range(96))
    return lo, lo+F(4, 193*3**193)


def timing(rates):
    loglo, loghi = logarithm()
    if 10*loglo*R <= F("13.8")*max(row[6] for row in rates):
        MISSES.append("j>=10")
    ranges = ((F("1.40"), F("1.42")), (F("1.60"), F("1.61")),
              (F("1.38"), F("1.39")), (F("1.38"), F("1.39")),
              (9*10**12, 11*10**12))
    spans = []
    for row, (low, high) in zip(rates, ranges):
        mode = row[0]
        for j in range(1, 10):
            lo = floor(j*G*R*loglo/row[6])
            hi = ceil(j*G*R*loghi/row[5])
            assert 0 < lo <= hi
            if j == 1 and not low*G < lo <= hi < high*G:
                MISSES.append(("base wait", mode))
            if j <= 8 and mode != 5 and 10*hi >= 129*G:
                MISSES.append(("short delay", mode, j))
            early = lo//G
            late = early+1
            if not early*G < lo <= hi < late*G:
                early = late = 0
                MISSES.append(("integer", mode, j))
            spans.append((mode, j, lo, hi, early, late))

    rows = []
    for item in spans:
        mode, j, a, b, _, _ = item
        counts = [0, 0]
        for other in spans:
            number, k, u, v, _, _ = other
            gap = max(u-b, a-v)
            for i, margin in enumerate((G//200, G//10**8)):
                hit = gap <= 2*margin
                counts[i] += hit
                expected = item == other or (i == 0 and j == k and {mode, number} == {3, 4})
                if hit != expected:
                    MISSES.append(("reading overlap", mode, j, number, k, i))
            if j == 9 and k <= 8 and gap <= G//100:
                MISSES.append(("ninth", mode, number, k))
        rows.append((*item, *counts))
    return rows


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    rates = rate_table()
    readings = timing(rates)
    assert len(rates) == 5 and len(readings) == 45
    save("rates.csv", "mode dlo38 dhi38 ylo48 yhi48 mulo48 muhi48", rates)
    save("readings.csv", "mode j lo10 hi10 first second coarse fine", readings)
    print("414 rate and reading rows", len(rates), len(readings))
    print("414 misses", MISSES)


if __name__ == "__main__":
    main()
