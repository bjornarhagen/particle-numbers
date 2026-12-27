"""Check width bounds by bisection and all earlier times by integer tests."""
import argparse
import csv
from fractions import Fraction as F
from pathlib import Path


BASE = Path(__file__).resolve().parent


def read(name, header, count):
    with (BASE/name).open(newline="", encoding="ascii") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        result = [tuple(map(int, row)) for row in rows]
    assert len(result) == count
    return result


def constants():
    # π=16 atan(1/5)−4 atan(1/239). Use consecutive alternating sums.
    a = F(1, 5)-F(1, 3*5**3)
    b = F(1, 239)
    assert F(25, 8) < 16*a-4*b
    assert 16*(a+F(1, 5**6))-4*(b-b**3/3) < F(22, 7)
    assert 8*F(22, 7) < 26 and 6 < (1+F(25, 16))**2
    lo, hi = F(19, 100), F(21, 100)
    assert 2*F(7072, 10000)**2 > 1
    assert 3*hi**2+F(7072, 10000) < 1-F(2, 5)**2
    assert F(1, 2)+F(1, 8) == F(5, 8) < 1
    assert F(4, 25)*60**2 > 16*26
    assert F(26, 25) < 2**2 and 2*lo**2*4**2 > 1
    span = 2**14
    assert (F(1, 60)-F(8, span)-F(1, 128)) > F(1, 128)
    assert 2*span > 128**2 and 2**2-1 > 2
    assert hi**2+F(1, 2*span**2) < F(3, 50)
    assert 2*(F(89, 100)-F(3, 50))**2 > 1 and 8*span**2 == 2**31
    # The complement and the error estimates at their worst permitted sizes.
    assert F(1, 25)+F(1, 2) < 1 and 4+8 < 16
    assert 1+F(1, 65536) < 2
    for norm, error in ((1, 16), (2, 64)):
        radius = 2*norm
        assert F(radius, 64) <= F(1, 16) < lo
        assert (3+1)*radius*radius == error < 64*(radius-norm)
    assert 4**3+4**3//4 + (2+4)*64 < 512
    # The positive exponential series and the geometric upper bound for e.
    value = F(1)
    for j in range(4, 0, -1):
        value = 1+value*F(7, 10*j)
    assert value > 2 and 1+F(2, 2-1) < 4
    assert F(11, 50)**2+F(11, 100) < F(4, 25)
    assert 1+16 < 4*3**2 and 11*128 > 50*40*F(7, 10)
    b0 = 2**38
    assert 3*b0+1 < 2**40 and b0**2 > 100*(2*b0+1)
    amp = b0 >> 15
    assert amp == 2**23 and amp**2 > 10*(4+2**42)
    scale = 2**1024
    growth = 4**128
    assert 64*growth < scale and 512*growth**3 < scale
    assert 2**42 > 2*(1+2**40)
    assert (amp-128*(512+2**15))*scale > 128*64*growth**2
    assert (4*growth+2**14)*2**31 < scale
    assert lo*scale > 2**14 and 16*growth**2 < 2*lo*2**14*scale
    # Cancel 2^(6T) in the general sufficient condition.
    assert max(64, 512, 4*2**31) < 2**40
    assert F(16, 2**40) < F(1, 4) < 2*lo
    assert F(4-12, 2)+1 == -3


def root(x, precision):
    a, b = F(0), F(2)
    for _ in range(precision+1):
        mid = (a+b)/2
        if mid**2 <= x:
            a = mid
        else:
            b = mid
    assert a*a <= x < b*b and b-a == F(1, 2**precision)
    return a, b


def projection(row, expected):
    s, saved, flag = row
    assert s == expected and flag in (0, 1)
    w = F(1, 2**s)
    for bits in (136, 272, 544):
        a, b = sorted((F(1, 60)-8*w)*v for v in root(2*w, bits))
        c, d = root(2, bits)
        lower, upper = a-w*d, b-w*c
        if not saved < lower*2**40 <= upper*2**40 < saved+1:
            continue
        if flag and lower*2**16 > 3 or not flag and upper*2**16 < 3:
            return lower, upper
    raise ArithmeticError(("projection disagreement or insufficient precision", s))


def time_row(row, expected):
    j, i, t, k, exponent, *previous = row
    assert j == expected and len(previous) == 3
    n, d = 2**max(j, 0), 2**max(-j, 0)
    grid = 2**20
    assert i > 0 and 25*i*(i*d+n*grid) <= 4*d*grid**2
    assert 25*(i+1)*((i+1)*d+n*grid) > 4*d*grid**2
    if t == -1:
        assert k == exponent == -1
        stop = 16384
    else:
        assert 1 <= t <= 16384 and exponent == 6*t+40
        stop = t-1
    # At each time B₁=u/v, γ=n/d and l=i/grid.
    v = n+2*d
    for step in range(stop+1+(t != -1)):
        power = (10*i*step)//(7*grid)
        u = (2**power-1)*d
        common = n*i*u*u
        flags = [int(common > 2*d*grid*v*(2*u+v)),
                 int(common > 24*d*grid*v*v*2**30),
                 int(u > (4*step+2)*v*2**22)]
        if step == stop:
            assert flags == previous
        if step == t:
            assert power == k and all(flags)
        else:
            assert not all(flags), ("earlier sufficient time", j, step)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    constants()
    widths = read("margins.csv", "s projection40 pass", 47)
    times = read("times.csv", "j i T k exponent previous7 previous8 previous9", 13)
    bounds = {s: projection(row, s) for s, row in enumerate(widths, 4)}
    winners = [s for s, (a, _) in bounds.items()
               if all(a > b for k, (_, b) in bounds.items() if k != s)]
    assert len(winners) == 1
    misses = [("half width", s) for s, _, flag in widths if flag != (s in range(13, 18))]
    if winners[0] != 14:
        misses.append("maximum")
    for j, row in enumerate(times, -6):
        time_row(row, j)
        if row[2] == -1:
            misses.append(("time", j))
    for left, right in zip(times, times[1:]):
        if left[2] < 0 or right[2] <= left[2]:
            misses.append(("increase", right[0]))
    if times[5][2] not in range(1, 112):
        misses.append(("range", -1))
    if times[-1][2] not in range(12001, 15000):
        misses.append(("range", 6))
    if details:
        print("passing width exponents", [s for s, _, flag in widths if flag])
        print("maximum at", winners[0], "sufficient times", [row[2] for row in times])
    print("359 checked 47 half widths, 13 damping values and analytic margins.")
    print("misses", misses)


if __name__ == "__main__":
    main()
