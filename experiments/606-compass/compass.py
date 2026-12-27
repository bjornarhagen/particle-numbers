"""Exact launch derivatives for reciprocal phase-sensitive reference fields."""

import csv
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GRID = tuple(product((-1, 0, 1), repeat=4))
DEN = (1, 4, 32, 256)
RATE = (8, 32, 128, 512, 2048, 8192)
TURN = (F(1), F(0), F(0), F(1))
FIXED = (F(1), F(0), F(0), F(0))


def multiply(a, b, k):
    return sum(comb(k, i)*a[i]*b[k-i] for i in range(k+1))


def jets(fields, order=10, linear=False, audit=False):
    # Entries are ordinary time derivatives, not power-series coefficients.
    rows = [([x, a], [y, b]) for x, y, a, b in fields]
    squared = [[] for _ in rows]
    for n in range(order+1):
        for u, (x, y) in zip(squared, rows):
            u.append(multiply(x, x, n)+multiply(y, y, n))
        if n >= order-1:
            continue
        for j, pair in enumerate(rows):
            neighbors = [0] if j else list(range(1, len(rows)))
            for index, z in enumerate(pair):
                force = -z[n] if linear else z[n]-(1 if j else 16)*multiply(squared[j], z, n)
                force += 4*sum(rows[k][index][n]-z[n] for k in neighbors)
                z.append(force)
    if audit:
        invariants(rows, squared, linear, order)
    return squared


def invariants(rows, sq, linear, order):
    for n in range(1, order):
        energy = charge = F()
        for j, (x, y) in enumerate(rows):
            charge += multiply(x, y[1:], n)-multiply(y, x[1:], n)
            energy += (multiply(x[1:], x[1:], n)+multiply(y[1:], y[1:], n))/2
            if linear:
                energy += sq[j][n]/2
            else:
                energy += (F(1, 4) if j else 4)*multiply(sq[j], sq[j], n)-sq[j][n]/2
            if j:
                for a, b in zip(rows[0], rows[j]):
                    diff = [u-v for u, v in zip(a, b)]
                    energy += 2*multiply(diff, diff, n)
        assert charge == energy == 0


def jacobian(launch):
    # Derivatives 2..5 have polynomial degree <= 3. The
    # centered fourth-order derivative stencil is exact.
    columns = []
    for index in range(4):
        samples = []
        for jump in (-2, -1, 1, 2):
            z = list(launch)
            z[index] += jump
            samples.append(jets([z, TURN], 5)[1][2:])
        columns.append([(a-8*b+8*c-d)/12 for a, b, c, d in zip(*samples)])
    return [list(row) for row in zip(*columns)]


def eliminate(matrix):
    rank = 0
    det = F(1)
    for j in range(4):
        lead = next((k for k in range(rank, 4) if matrix[k][j]), None)
        if lead is None:
            continue
        if lead != rank:
            det *= -1
            matrix[rank], matrix[lead] = matrix[lead], matrix[rank]
        pivot = matrix[rank][j]
        det *= pivot
        for k in range(rank+1, 4):
            t = matrix[k][j]/pivot
            matrix[k] = [a-t*b for a, b in zip(matrix[k], matrix[rank])]
        rank += 1
    return (det if rank == 4 else F()), rank


def exact(x):
    y = x*10**6
    assert y.denominator == 1
    return int(y)


def readings():
    records = {}
    for point in GRID:
        z = tuple(F(x, 2) for x in point)
        x, y, a, b = z
        u = jets([z, TURN], audit=True)[1]
        assert u[2] == 2+8*(x-1) and u[3] == 8*(a+3*y)
        det, rank = eliminate(jacobian(z))
        records[point] = tuple(u[2:]), det, rank
        reflection = (x, -y, a, -b)
        assert jets([z, FIXED])[1] == jets([reflection, FIXED])[1]
        for d in DEN:
            c, s = direction(d)
            refs = [FIXED, (c, s, F(), F())]
            _, first, second = jets([z, *refs], 3, audit=(x == y == 0))
            assert inverse(first[2]+8, second[2]+8, d) == (x, y)
            assert inverse(first[3], second[3], d) == (a, b)
    sizes = [Counter(v[:k] for v, _, _ in records.values()) for k in (2, 4, 9)]
    print("ranks", Counter(r for _, _, r in records.values()), "class sizes",
          [Counter(x.values()) for x in sizes])
    return [(*point, *map(exact, v[:4]), exact(det), rank,
             sizes[0][v[:2]], sizes[1][v[:4]], sizes[2][v])
            for point, (v, det, rank) in records.items()]


def direction(d):
    return F(d*d-1, d*d+1), F(2*d, d*d+1)


def inverse(a, b, d):
    c, s = direction(d)
    return a/8, (b-c*a)/(8*s)


def round_error(norm2):
    squared = norm2*10**24
    n = isqrt(int(squared))
    half = (2*n+1)**2
    return n+int(4*squared > half or (4*squared == half and n % 2 == 1))


def worst(error, d):
    return round_error(max(x*x+y*y for x, y in
                           (inverse(i*error, j*error, d)
                            for i, j in product((-1, 1), repeat=2))))


def stress():
    rows = []
    for d, n in product(DEN, RATE):
        jets_error = worst(F(1, 10**6), d)
        noises = []
        for order in (2, 3):
            coeff = [(-1)**(order-j)*comb(order, j)*n**order for j in range(order+1)]
            excursion = max(sum(i*j for i, j in zip(errors, coeff))
                            for errors in product((-1, 1), repeat=order+1))
            noises.append(worst(F(excursion, 10**12), d))
        rows.append((d, n, jets_error, *noises))
    return rows


def tuned():
    for delta in (F(1, 8), F(1, 4), F(1, 2)):
        data = [(F(1), -2*d, 6*d, F(1)) for d in (delta, -delta)]
        a, b = [jets([v, TURN], linear=True, audit=True)[1] for v in data]
        assert a == b
        # 1+16 delta^2 sin^4 t = 1+2 delta^2 (3-4cos(2t)+cos(4t)).
        for j in range(2, 11, 2):
            assert a[j] == 2*delta**2*(-1)**(j//2)*(4**j-4*2**j)
        a, b = [jets([v, TURN], audit=True)[1] for v in data]
        print("quartic detuning", delta, "different derivatives",
              [(k, str(x-y)) for k, (x, y) in enumerate(zip(a, b)) if x != y])


def save(name, labels, rows):
    with (ROOT/name).open("w", newline="") as stream:
        w = csv.writer(stream, lineterminator="\n")
        w.writerow(labels.split())
        w.writerows(rows)
    print(name, len(rows))


if __name__ == "__main__":
    tuned()
    save("tests.csv", "x y a b U2 U3 U4 U5 det rank n3 n5 n10", readings())
    save("controls.csv", "d n jets noise2 noise3", stress())
