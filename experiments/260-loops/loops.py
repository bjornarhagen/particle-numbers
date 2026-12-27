"""Finite fixed-direction designs for simultaneous winding recovery."""
import csv
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import factorial, isqrt, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
MOD = 1000003
assert all(MOD % k for k in range(2, isqrt(MOD)+1))


def basis(ell):
    # Harmonic extension of one z-degree-zero or -one term.
    for parity in (0, 1):
        for x in range(ell-parity+1):
            level = {(x, ell-parity-x): factorial(ell)}
            out = {}
            for z in range(parity, ell+1, 2):
                later = {}
                for (a, b), v in level.items():
                    out[a, b, z] = v
                    for i, degree in enumerate((a, b)):
                        if degree >= 2:
                            key = a-2*(1-i), b-2*i
                            later[key] = later.get(key, 0)-v*degree*(degree-1)
                for key, value in later.items():
                    later[key], rem = divmod(value, (z+2)*(z+1))
                    assert rem == 0
                level = later
            yield out


def restrict(poly, u, v):
    # The coefficient at index i multiplies cos^(ell-i) sin^i,
    # with the normalization of the two tangent vectors deferred.
    ell = sum(next(iter(poly)))
    values = [0]*(ell+1)
    for powers, scalar in poly.items():
        active = [scalar]
        for k, a, b in zip(powers, u, v):
            for _ in range(k):
                active = [a*i+b*j for i, j in zip(active+[0], [0]+active)]
        values = [i+j for i, j in zip(values, active)]
    return values


def pairings(k):
    assert k >= 0 and k % 2 == 0
    return prod(range(1, k, 2))


def transform(fields, w, ell):
    x, y, z = w
    u = (-y, x, 0) if x or y else (1, 0, 0)
    v = y*u[2]-z*u[1], z*u[0]-x*u[2], x*u[1]-y*u[0]
    q = sum(t*t for t in u)
    r = x*x+y*y+z*z
    rows = [restrict(poly, u, v) for poly in fields]
    weights = {}
    for i, j in combinations(range(ell+1), 2):
        s = i+j
        if s % 2:
            a = 2*ell-s-1
            weights[i, j] = ell*(j-i)*pairings(a)*pairings(s-1)*r**(a//2)
    result = []
    for first, second in combinations(rows, 2):
        value = sum(k*(first[i]*second[j]-first[j]*second[i])
                    for (i, j), k in weights.items())
        term, rem = divmod(value, q**ell)
        assert rem == 0
        result.append(term)
    return result


def reduce_rows(matrix, modulus=MOD):
    data = [[v % modulus for v in row] for row in matrix]
    columns = len(data[0])
    pivots = []
    for j in range(columns):
        r = len(pivots)
        pivot = next((i for i in range(r, len(data)) if data[i][j]), None)
        if pivot is None:
            continue
        data[r], data[pivot] = data[pivot], data[r]
        f = pow(data[r][j], -1, modulus)
        data[r] = [x*f % modulus for x in data[r]]
        for i, row in enumerate(data):
            if i != r and row[j]:
                data[i] = [(x-row[j]*y) % modulus for x, y in zip(row, data[r])]
        pivots.append(j)
    kernel = []
    for free in range(columns):
        if free not in pivots:
            row = [0]*columns
            row[free] = 1
            for i, column in enumerate(pivots):
                row[column] = -data[i][free] % modulus
            kernel.append(row)
    return len(pivots), kernel


def pfaffian(indices, entries):
    if not indices:
        return {(): 1}
    coeffs = {}
    for j, index in enumerate(indices[1:], 1):
        linear = entries[indices[0], index]
        sub = pfaffian(indices[1:j]+indices[j+1:], entries)
        for key, value in sub.items():
            for k, a in enumerate(linear):
                monomial = tuple(sorted(key+(k,)))
                coeffs[monomial] = (coeffs.get(monomial, 0)-(-1)**j*a*value) % MOD
    return coeffs


def certificate(kernel):
    count = len(kernel)
    assert count in (3, 4)
    entries = dict(zip(combinations(range(7), 2), zip(*kernel), strict=True))
    polys = [pfaffian(indices, entries) for indices in combinations(range(7), 6)]
    for d in range(3):
        monomials = list(combinations_with_replacement(range(count), d+3))
        matrix = []
        for p in polys:
            for multiplier in combinations_with_replacement(range(count), d):
                terms = {tuple(sorted(k+multiplier)): v for k, v in p.items()}
                matrix.append([terms.get(m, 0) for m in monomials])
        yield reduce_rows(matrix)[0]


def inner(a, b):
    total = F(0)
    for i, x in a.items():
        for j, y in b.items():
            powers = [u+v for u, v in zip(i, j)]
            if all(p % 2 == 0 for p in powers):
                total += F(x*y*prod(pairings(p) for p in powers), pairings(2+sum(powers)))
    return total


def stress(record):
    fields = [{(3, 0, 0): -1, (1, 2, 0): -1, (1, 0, 2): 4},
              {(2, 1, 0): -1, (0, 3, 0): -1, (0, 1, 2): 4},
              {(3, 0, 0): 1, (1, 2, 0): -3},
              {(2, 1, 0): 3, (0, 3, 0): -1}]
    norms = [inner(v, v) for v in fields]
    first, third = norms[0]+norms[1], norms[2]+norms[3]
    record("squared_norms", norms, norms == [F(8, 21)]*2+[F(8, 35)]*2)
    # Represent d by (5,-2) in Q[sqrt(6)].
    x, y = 5, -2
    check = [x*x+6*y*y-10*x+1, 2*x*y-10*y]
    record("stretch", [x, y, *check], check == [0, 0] and x > 0 and x*x > 6*y*y)
    # The first four basis coefficients are the z=0 terms divided by 6.
    a, b, c, d = [[poly.get((i, 3-i, 0), 0) for i in range(4)] for poly in fields]
    diff = [[21*(a[i]*b[j]-b[i]*a[j])-7*(c[i]*d[j]-d[i]*c[j])
             for j in range(4)] for i in range(4)]
    rank = reduce_rows(diff)[0]
    record("difference_rank", [rank], rank == 4)
    for t in range(7):
        axis = (1, t, 0) if t < 6 else (0, 0, 1)
        row = transform(fields, axis, 3)
        record("control_axis_"+str(t), row, row[0] == row[-1] == 0 if t < 6 else True)
    signals = [row[0]/(24*first), row[-1]/(120*third)]
    record("vertical_means", signals, signals == [F(21, 16)]*2)
    trace = [a, b, c, d]
    expected = [[0, -1, 0, -1], [-1, 0, -1, 0], [0, -3, 0, 1], [-1, 0, 3, 0]]
    # At z=0 these are -(x+iy)(x²+y²) and (x+iy)^3 before stretching.
    record("vertical_windings", [1, 3], trace == expected and x*x > 6*y*y)


def write(name, header, records):
    with (HERE/(name+".csv")).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def run():
    controls, ranks = [], []

    def record(name, values, success):
        controls.append((name, " ".join(map(str, values)), int(success)))

    for ell, m in [(1, 3), (2, 10), (3, 18)]:
        fields = list(basis(ell))
        matrix = []
        for t in range(1, m+1):
            row = transform(fields, (1, t, t**(2*ell)), ell)
            matrix.append(row)
            record(f"axis_{ell}_{t}", row, len(row) == ell*(2*ell+1))
        for count in ([m-1, m] if ell == 3 else [m]):
            rank, kernel = reduce_rows(matrix[:count])
            ok = rank == count
            if ell == 3 and ok:
                spans = list(certificate(kernel))
                ok = spans == [7, 14, 21] if count == 18 else spans[2] < 56
            else:
                spans = [""]*3
            ranks.append((ell, count, rank, len(kernel), *spans, int(ok)))
    stress(record)
    write("ranks", "degree count rank nullity cubic quartic quintic passed", ranks)
    write("controls", "name values passed", controls)
    print("260 ranks", ranks, "controls", len(controls),
          "misses", [row[0] for row in controls if not row[-1]], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
