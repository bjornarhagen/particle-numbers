"""Power-series replay and direct differentiation of the first launch jets."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPIN = (Q(1), Q(), Q(), Q(1))


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def norm2(y, n):
    return sum(dot(y[i], y[n-i]) for i in range(n+1))


def replay(initial, order, quadratic=False):
    # Each complex field contains pairs of real Taylor coefficients.
    u = [[z[:2], z[2:]] for z in initial]
    m = len(u)
    for n in range(order-1):
        for j, f in enumerate(u):
            adjacent = [0] if j else list(range(1, m))
            density = [norm2(f, i) for i in range(n+1)]
            terms = []
            for axis in range(2):
                linear = sum(4*(u[k][n][axis]-f[n][axis]) for k in adjacent)
                if quadratic:
                    force = -f[n][axis]
                else:
                    force = f[n][axis]-(1 if j else 16)*sum(
                        density[l]*f[n-l][axis] for l in range(n+1))
                terms.append((linear+force)/((n+1)*(n+2)))
            f.append(tuple(terms))
    return [tuple(factorial(n)*norm2(v, n) for n in range(order+1)) for v in u]


def derivatives(z):
    x, y, a, b = z
    f = -3-16*(x*x+y*y)
    d = x*a+y*b
    second = 8*x-6
    third = 8*a+24*y
    # r''=4(v-1), r'''=4(p-i) at launch.
    fourth = 48*((x-1)**2+y*y)+16*(b-1)+4*f*x+16-16*(x-1)-second
    fifth = 160*((x-1)*a+y*(b-1))+20*f*y-80*y+4*f*a-128*d*x-16*a-third
    jx = 160*a-640*x*y-128*x*a-128*(a*x+d)
    jy = 160*(b-1)+20*f-640*y*y-80-128*y*a-128*b*x-24
    ja = 160*(x-1)+4*f-128*x*x-24
    jb = 160*y-128*x*y
    matrix = [(8, 0, 0, 0), (0, 24, 8, 0),
              (2*(96*(x-1)+4*f-128*x*x-24), 2*(96*y-128*y*x), 0, 32),
              (2*jx, 2*jy, 2*ja, 2*jb)]
    return (second, third, 2*fourth, 2*fifth), matrix


def minor(matrix, rows, cols):
    total = 0
    for p in permutations(cols):
        parity = sum(int(x > y) for i, x in enumerate(p) for y in p[i+1:])
        value = (-1)**parity
        for i, j in zip(rows, p):
            value *= matrix[i][j]
        total += value
    return total


def rank(matrix):
    for k in (4, 3, 2, 1):
        choices = list(combinations(range(4), k))
        if any(minor(matrix, r, c) for r in choices for c in choices):
            return k
    return 0


def same_norm(z, details):
    # Stationary single receiver. Reflection leaves all measured
    # coefficients invariant. Simultaneous rotation leaves energy
    # invariant. Compare charge transfer at launch directly.
    x, y, a, b = z
    axis = (Q(1), Q(), Q(), Q())
    assert replay([z, axis], 10)[1] == replay([(x, -y, a, -b), axis], 10)[1]
    for d in (1, 4, 32, 256):
        c, s = Q(d*d-1, d*d+1), Q(2*d, d*d+1)
        target = (c, s, Q(), Q())
        _, left, right = replay([z, axis, target], 3)
        assert left[2:] == (8*(x-1), 8*a)
        assert right[2:] == (8*(x*c+y*s-1), 8*(a*c+b*s))
        g = 1-16*(x*x+y*y)
        ax, ay = g*x+4*(1+c-2*x), g*y+4*(s-2*y)
        assert x*ay-y*ax+4*(y+c*y-s*x) == 0
        assert ax*a+ay*b-g*(a*x+b*y)+4*((2*x-1-c)*a+(2*y-s)*b) == 0


def grid(details):
    data = {}
    for point in product(range(-1, 2), repeat=4):
        z = tuple(Q(n, 2) for n in point)
        same_norm(z, details)
        values = replay([z, SPIN], 10)[1][2:]
        direct, matrix = derivatives(z)
        assert direct == values[:4]
        det = minor(matrix, range(4), range(4))
        row = [int(a*10**6) for a in (*direct, det)]
        assert all(v == a*10**6 for v, a in zip(row, (*direct, det)))
        data[point] = (values, (*row, rank(matrix)))
    if details:
        print("Jacobian ranks", {r: sum(row[-1] == r for jet, row in data.values())
                                 for r in range(5)})
    for key, (jet, row) in data.items():
        counts = [sum(j[:m] == jet[:m] for j, r in data.values()) for m in (2, 4, 9)]
        yield (*key, *row, *counts)


def rounding(d, norm):
    # Worst case uses opposite input errors. The exact norm
    # is norm*sqrt(1+d^2)/8 in the table's units.
    square = (1+d*d)*norm**2
    floor = isqrt(square)//8
    midpoint = (8*floor+4)**2
    if square < midpoint or (square == midpoint and floor % 2 == 0):
        return floor
    return floor+1


def noise():
    for d in (1, 4, 32, 256):
        for n in (8, 32, 128, 512, 2048, 8192):
            yield (d, n, rounding(d, 10**6), rounding(d, 4*n*n), rounding(d, 8*n**3))


def detuned(details):
    for strength in (Q(1, 8), Q(1, 4), Q(1, 2)):
        pair = [(Q(1), -2*x, 6*x, Q(1)) for x in (strength, -strength)]
        first, second = [replay([v, SPIN], 10, True)[1] for v in pair]
        assert first == second
        a, b = [replay([v, SPIN], 10)[1] for v in pair]
        if details:
            print("quartic", strength, "first different order",
                  next((j for j in range(11) if a[j] != b[j]), None))


def verify(name, header, rows):
    with (HERE/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        for expected, actual in zip(rows, table, strict=True):
            assert tuple(map(int, actual)) == expected, (actual, expected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    detuned(details)
    verify("tests.csv", "x y a b U2 U3 U4 U5 det rank n3 n5 n10", grid(details))
    verify("controls.csv", "d n jets noise2 noise3", noise())
    print("606 verified 81 launch jets and 24 precision budgets")
