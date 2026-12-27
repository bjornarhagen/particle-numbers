"""Audit every threshold and profile. Use --details to display the margins."""
import argparse
from fractions import Fraction as F
from hashlib import sha256
from math import factorial, gcd
from pathlib import Path


BASE = Path(__file__).resolve().parent
D = 1_000_000_000


def table(path, columns, length):
    data = path.read_bytes()
    lines = data.decode("ascii").splitlines()
    assert lines[0] == columns and len(lines) == length+1
    rows = []
    for line in lines[1:]:
        v = tuple(map(int, line.split(",")))
        assert len(v) == columns.count(",")+1
        rows.append(v)
    canonical = [columns]+[",".join(map(str, v)) for v in rows]
    assert data == ("\n".join(canonical)+"\n").encode("ascii")
    return rows


def read_slopes():
    path = BASE/"errors.csv"
    if not path.is_file():
        path = BASE.parent/"405-slip"/"errors.csv"
    assert sha256(path.read_bytes()).hexdigest() == (
        "55c1fa3cd064f49ec5b78780a59db5aff359dba724e73efe53fe721f23d6e467")
    steps = table(path, "n,y96,k96,b,a,d,c,h,leaves,unresolved,start,stop,edge,dt,dx,lo48,hi48",
                  160)
    assert all(row[0] == j for j, row in enumerate(steps, 1))
    assert [row[0] for row in steps if row[11] > row[10]] == [19]
    _, y, k, _, _, d, c, _, _, _, l, r, edge, dt, dx, _, _ = steps[18]
    assert min(y, k, d, c) >= 0 and 0 <= l < r <= 8192 and edge == 1
    q = F(1, 2**96)
    half = F(r-l, 2**17)
    a, b = -dt*q/(40*2**252), dx*q/(40*2**252)
    radius_a = q*(k+F(y, 4)+half*64*d/5)
    radius_b = q*(k+half*c/5)
    assert 0 < a-radius_a and a+radius_a < b-radius_b
    left, right = steps[0][-2:]
    assert right-left in (0, 1)
    start = F(left, 2**48)-F(1, 10**10)
    stop = F(right, 2**48)+F(1, 10**10)
    assert F(9, 4)+F(l, 2**16) < start < stop < F(9, 4)+F(r, 2**16)
    return ((a-radius_a, b-radius_b, start), (a+radius_a, b+radius_b, stop)), (a, b)


def series(t, upper):
    x = t/4
    assert 0 < x < 22
    s = F(1)
    for j in reversed(range(1, 21)):
        s = 1+s*x/j
    if upper:
        s += 22*x**21/(factorial(21)*(22-x))
    return s


def adjacent(v, z, upper, squared=False):
    if squared:
        assert v >= 0 and z >= 0
        if upper:
            assert z <= F(v, D)**2 and (v == 0 or F(v-1, D)**2 < z)
        else:
            assert F(v, D)**2 <= z < F(v+1, D)**2
    elif upper:
        assert v-1 < D*z <= v
    else:
        assert v <= D*z < v+1


def check_thresholds(intervals, misses, details):
    levels = table(BASE/"threshold.csv",
                   "i,a_lo,a_hi,b_lo,b_hi,s_lo,s_hi,m_lo,m_hi,plus_lo,plus_hi,minus_lo,minus_hi",
                   9)
    for i, row in enumerate(levels, -4):
        assert row[0] == i
        for side, (a, b, t) in enumerate(intervals):
            r = F(i, 4)
            x = intervals[side if i >= 0 else 1-side][0]
            y = intervals[1-side if i >= 0 else side][1]
            scalars = (a, b, r*x*x/(y*y))
            cost2 = series(t, side)**2/(1/a**2+(r/b)**2)
            squares = (cost2, cost2*(1+r)**2, cost2*(1-r)**2)
            for j, val in enumerate(scalars+squares):
                adjacent(row[2*j+1+side], val, side, j >= 3)
        assert all(u <= v for u, v in zip(row[1::2], row[2::2]))
        mirror = levels[4-i]
        assert row[1:5] == mirror[1:5] and row[7:9] == mirror[7:9]
        assert row[5] == -mirror[6] and row[6] == -mirror[5]
        assert row[9:] == mirror[11:]+mirror[9:11]
        tests = {
            "A": 9*D < 100*row[1] and 100*row[2] < 11*D,
            "B": 65*D < 100*row[3] and 100*row[4] < 75*D,
            "s": 100*max(map(abs, row[5:7])) < 3*D,
            "M": 16*D < 100*row[7] and 100*row[8] < 19*D,
            "width": 10**4*(row[8]-row[7]) < D,
        }
        if i:
            tests["separation"] = row[8] < levels[3+abs(i)][7]
        if i == 4:
            tests["single"] = 33*D < 100*row[9] and 100*row[10] < 38*D and row[11:] == (0, 0)
        misses.extend((i, name) for name, passed in tests.items() if not passed)
        if details:
            print("i, A B s M plus minus in 10^-9", *row)


def verify_direction(i, a, b, eta, peak, slopes):
    z = F(i, 4)
    s = z*a*a/(b*b)
    assert -1 < s < 1
    real, imag = -a, s*b
    norm2 = real*real+imag*imag
    assert norm2 == a*a*(1+z*s)
    factors = []
    for sign in (1, -1):
        weight = (4+sign*i)*(1+sign*s)/(8+2*i*s)
        assert 0 <= weight <= 1
        component = weight/(1+sign*s)
        target2 = (1+sign*z)**2/(1/a**2+(z/b)**2)
        assert 4*norm2*component**2 == target2
        assert norm2*(2*peak*component)**2 == target2*(1+eta)**2
        factors.append(component)
    u, v = factors
    assert (1+s)*u+(1-s)*v == 1
    for slope in set(slopes):
        # Compute each column by adding the two traveling waves separately.
        p, q = (slope-1)*u, (slope-1)*v
        t1, t2 = real+p*real+q*real, p*imag+q*imag
        x1, x2 = p*real-q*real, b+p*imag-q*imag
        assert t1+s*x1 == slope*real and t2+s*x2 == slope*imag
        assert t1*x2-t2*x1 == -a*b*slope


def walk(n, eta, height):
    side = ((n+1, height), (3*n+2, height), (3*n+3, F(1)))
    knots = [(-x, u) for x, u in reversed(side)]
    knots += [(j, eta if (n-j) % 2 == 0 else -eta) for j in range(-n, n+1)]
    knots += list(side)
    start = -(3*n+3)
    assert knots[0] == (start, 1) and knots[-1] == (-start, 1)
    g = F(start)
    area = F()
    roots = {}
    for (x, p), (y, q) in zip(knots, knots[1:]):
        if g == 0:
            roots[x] = p
        length = y-x
        after = g+length*(p+q)/2
        if -n <= x < n:
            assert length == 1 and g == after == 0 and q == -p
            # The quadratic has a simple zero at each end and no interior root.
            mid = g+p/2+(q-p)/8
            assert mid == (-1)**(n-x)*eta/4 and p*mid > 0
        else:
            assert p > 0 and q > 0 and g < after and g*after >= 0
        u, v = p-1, q-1
        area += length*(u*u+u*v+v*v)/3
        g = after
    assert g == -start
    assert list(roots) == list(range(-n, n+1))
    slopes = [s-1 for x, s in knots]
    assert min(slopes) == -eta-1 and max(slopes) == height-1
    return roots, max(map(abs, slopes)), area


def pair(x, y):
    assert y > 0 and gcd(x, y) == 1
    return F(x, y)


def check_profiles(a, b, misses, details):
    rows = table(BASE/"profiles.csv", "n,k,support,roots,negative,positive,h_num,h_den,"
                 "peak_num,peak_den,energy_num,energy_den", 40)
    for index, row in enumerate(rows):
        n, k, end, count, negative, positive, *fractions = row
        assert n == 1 << (index//5) and k == 3*(index % 5)
        assert end == 3*(n+1)
        eta = F(1, 1 << k)
        height, peak, energy = [pair(p, q) for p, q in zip(fractions[::2], fractions[1::2])]
        assert 1 < height and 2*height < 3
        assert eta+1+4*(n+1)*height == 2*end
        roots, maximum, integral = walk(n, eta, height)
        assert maximum == peak == eta+1 and integral == energy
        assert count == len(roots) == 2*n+1
        signs = [-1 if -a*b*p < 0 else 1 for p in roots.values()]
        assert signs == [-1, 1]*n+[-1] and 0 not in roots.values()
        assert negative == signs.count(-1) and positive == signs.count(1)
        for i in range(-4, 5):
            verify_direction(i, a, b, eta, peak, roots.values())
        if not 2*n < energy < 6*n:
            misses.append((n, k, "energy"))
        if details and k == 12:
            print("n, roots, peak, energy", n, count, peak, energy)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--details", action="store_true")
    details = arg.parse_args().details
    misses = []
    intervals, center = read_slopes()
    check_thresholds(intervals, misses, details)
    check_profiles(*center, misses, details)
    print("408 independently checked 9 thresholds and 40 profiles.")
    print("408 misses", misses)


if __name__ == "__main__":
    main()
