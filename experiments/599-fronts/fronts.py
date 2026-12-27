"""Exact integration on two pieces of a triangle in characteristic coordinates."""

import csv
from fractions import Fraction as Q
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def add(*polys):
    total = {}
    for poly in polys:
        for key, value in poly.items():
            total[key] = total.get(key, 0)+value
    return total


def scale(p, k):
    return {ij: k*v for ij, v in p.items()}


def mul(p, q):
    out = {}
    for (i, j), x in p.items():
        for (a, b), y in q.items():
            out[i+a, j+b] = out.get((i+a, j+b), 0)+x*y
    return out


def integrate(poly, end, triangle):
    value = Q(0)
    for (i, j), c in poly.items():
        if triangle:  # a ranges from 0 to b. b ranges from 0 to end.
            value += c*end**(i+j+2)/((i+1)*(i+j+2))
        else:  # a ranges from 0 to end. b ranges from end to 1.
            value += c*end**(i+1)*(1-end**(j+1))/((i+1)*(j+1))
    return value


def measurements(h, lam):
    end = h*h
    width = {(1, 0): -1, (0, 1): 1}
    weight = {(0, 0): 1, (1, 0): 1, (0, 1): 2}
    left = {(1, 0): 1}
    flat = add({(0, 0): 1}, scale(mul(width, width), lam))
    f = {(i, 0): c/(h*end**i) for i, c in zip((2, 3, 4), (30, -60, 30))}
    primitive = {(i+1, 0): c/(i+1) for (i, _), c in f.items()}
    slope = {(i-1, 0): i*c for (i, _), c in f.items()}
    cost = sum(c*end**(i+1)/(i+1) for (i, _), c in mul(slope, slope).items())

    def swap(p):
        return {(j, i): x for (i, j), x in p.items()}

    raw = cross = zero = Q(0)
    for triangle in (True, False):
        boundary = add(f, swap(f)) if triangle else f
        upper = swap(primitive) if triangle else {(0, 0): h}
        mass = add(upper, scale(primitive, -1))
        field = add(scale(boundary, Q(1, 2)), scale(mul(width, mass), lam))
        mixed = add(field, flat)
        sq = mul(field, field)
        difference = add(mul(mixed, mixed), scale(sq, -1), scale(mul(flat, flat), -1))
        raw += integrate(mul(weight, sq), end, triangle)
        cross += integrate(mul(weight, difference), end, triangle)/2
        zero += integrate(mul(left, sq), end, triangle)
    return raw, cross, zero, cost


def save(file, headers, rows):
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(headers.split())
        writer.writerows(rows)
    print(file, len(rows), rows[0], rows[-1])


if __name__ == "__main__":
    tests, controls = [], []
    for n in range(9):
        h = Q(1, 2**n)
        for mode, lam in enumerate((Q(0), Q(7, 64))):
            raw, cross, zero, cost = measurements(h, lam)
            tests.append((n, mode, raw, (raw-Q(5, 7))/h**2, cross, cross/h))
            controls.append((n, mode, zero, zero/h**2, cost))
    save("tests.csv", "n mode J error cross mixed", tests)
    save("controls.csv", "n mode zero scaled slope", controls)
