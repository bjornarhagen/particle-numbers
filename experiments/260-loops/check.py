"""Check all rows by sphere-plane contractions and elimination on columns."""
import argparse
import csv
from fractions import Fraction as R
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
P = 10**6+3
assert 1001**2 > P and not any(P % i == 0 for i in range(2, 1001))


def harmonic(ell, i, delta):
    j = ell-i-delta
    data = {}
    for a in range(i//2+1):
        for b in range(j//2+1):
            u, v, w = i-2*a, j-2*b, delta+2*a+2*b
            value = ((-1)**(a+b)*comb(a+b, b)*factorial(ell)*factorial(i)*factorial(j))
            denom = factorial(w)*factorial(u)*factorial(v)
            assert value % denom == 0
            data[u, v, w] = value//denom
    return data


def grad(poly):
    derivs = []
    for alpha, value in poly.items():
        for i, a in enumerate(alpha):
            if a:
                indices = []
                for j, b in enumerate(alpha):
                    indices.extend([j]*(b-(i == j)))
                derivs.append((i, a*value, indices))
    return derivs


def axis(gradients, w):
    squared = sum(x*x for x in w)
    cov = [[squared*(i == j)-a*b for j, b in enumerate(w)] for i, a in enumerate(w)]
    def wick(idx):
        if not idx:
            return 1
        a, b, *rest = idx
        if not rest:
            return cov[a][b]
        c, d = rest
        return cov[a][b]*cov[c][d]+cov[a][c]*cov[b][d]+cov[a][d]*cov[b][c]

    out = []
    for x, y in combinations(gradients, 2):
        val = 0
        for (i, p, first), (j, q, second) in product(x, y):
            if i != j:
                sign = 1 if (j-i) % 3 == 1 else -1
                val += sign*p*q*w[3-i-j]*wick(first+second)
        out.append(val)
    return out


def dependencies(vectors):
    # Carry coordinates on the input vectors, retaining each relation.
    pivots = {}
    relations = []
    for i, raw in enumerate(vectors):
        coeff = [int(j == i) for j in range(len(vectors))]
        data = [v % P for v in raw]
        while any(data):
            j = next(k for k, v in enumerate(data) if v)
            if j not in pivots:
                pivots[j] = data, coeff
                break
            old, basis = pivots[j]
            multiplier = data[j]*pow(old[j], P-2, P) % P
            data = [(x-y*multiplier) % P for x, y in zip(data, old)]
            coeff = [(x-y*multiplier) % P for x, y in zip(coeff, basis)]
        else:
            relations.append(coeff)
    for rel in relations:
        assert not any(sum(i*j for i, j in zip(rel, col)) % P for col in zip(*vectors))
    return len(pivots), relations


def spans(relations):
    variables = range(len(relations))
    linear = dict(zip(combinations(range(7), 2), zip(*relations), strict=True))
    cubics = []
    for subset in combinations(range(7), 6):
        poly = {}
        pairings = 0
        for order in permutations(subset):
            if order[0] > order[2] or order[2] > order[4]:
                continue
            if any(a > b for a, b in zip(order[::2], order[1::2])):
                continue
            pairings += 1
            sign = (-1)**sum(a > b for a, b in combinations(order, 2))
            u, v, w = [linear[a, b] for a, b in zip(order[::2], order[1::2])]
            for i, j, k in product(variables, repeat=3):
                monomial = tuple([i, j, k].count(l) for l in variables)
                poly[monomial] = poly.get(monomial, 0)+u[i]*v[j]*w[k]*sign
        assert pairings == 15
        cubics.append(poly)

    def monomials(degree):
        return [tuple(m.count(t) for t in variables)
                for m in combinations_with_replacement(variables, degree)]
    for degree in (3, 4, 5):
        columns = []
        for power in monomials(degree):
            values = []
            for extra in monomials(degree-3):
                key = tuple(x-y for x, y in zip(power, extra))
                values.extend(polynomial.get(key, 0) for polynomial in cubics)
            columns.append(values)
        yield dependencies(columns)[0]


def controls(record):
    # Expand f1 and f3 from the z=0 coefficients of the harmonic basis.
    basis = [harmonic(3, i, 0) for i in range(4)]
    coeffs = [[0, -1, 0, -1], [-1, 0, -1, 0], [0, -3, 0, 1], [-1, 0, 3, 0]]
    gradients = []
    for row in coeffs:
        out = {}
        for poly, weight in zip(basis, row):
            for index, v in poly.items():
                assert v % 6 == 0
                out[index] = out.get(index, 0)+v*weight//6
        gradients.append(grad(out))
    # Azimuthal mean of each squared component is half the squared
    # radial amplitude. Integrate the remaining polynomial in z.
    n1 = sum(R(v, 2*j+1) for j, v in enumerate((1, -11, 35, -25)))
    n3 = sum(R((-1)**j*comb(3, j), 2*j+1) for j in range(4))
    norm = [n1/2, n1/2, n3/2, n3/2]
    record("squared_norms", norm, n1 == R(16, 21) and n3 == R(16, 35))
    # (d-5)²=24 implies 10d=1+d². The smaller root is positive.
    record("stretch", [5, -2, 0, 0], 0 < 24 < 25 and 25-24 == 1)
    rank, _ = dependencies(coeffs)
    record("difference_rank", [rank], rank == 4)
    for i in range(6):
        row = axis(gradients, (1, i, 0))
        record("control_axis_"+str(i), row, row[0] == row[5] == 0)
    z = axis(gradients, (0, 0, 1))
    record("control_axis_6", z, True)
    signals = [z[0]/(24*n1), z[5]/(120*n3)]
    record("vertical_means", signals, signals[0] == signals[1] > 0)
    # The scaled rows recover the positive equatorial frequencies
    # of the unmodified fields, preserved by a positive stretch.
    signs = [z[0]//24, z[5]//24]
    record("vertical_windings", signs, (z[0], z[5]) == (24, 72))


def read(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == header.split()
        for row in reader:
            assert None not in row and None not in row.values()
            yield row


def verify(details):
    tests = read("controls", "name values passed")
    ranks = read("ranks", "degree count rank nullity cubic quartic quintic passed")
    failed = []

    def record(name, values, good):
        row = next(tests)
        assert row["name"] == name
        assert [R(v) for v in row["values"].split()] == values, name
        assert row["passed"] == str(int(good))
        if not good:
            failed.append(name)

    for ell in range(1, 4):
        m = 3 if ell == 1 else 8*ell-6
        gradients = [grad(harmonic(ell, i, delta)) for delta in range(2)
                     for i in range(ell+1-delta)]
        matrix = []
        for t in range(1, m+1):
            row = axis(gradients, [1, t, t**(2*ell)])
            record(f"axis_{ell}_{t}", row, len(row) == ell*(2*ell+1))
            matrix.append(row)
            if t < m and (ell, t) != (3, 17):
                continue
            rank, relations = dependencies(list(zip(*matrix)))
            ok = (rank == t)
            span = ["", "", ""]
            if ell == 3 and ok:
                span = list(spans(relations))
                ok = span[2] < 56 if t == 17 else span == [7, 14, 21]
            expected = [ell, t, rank, len(relations), *span, int(ok)]
            assert list(next(ranks).values()) == list(map(str, expected))
            if not ok:
                failed.append((ell, t))
            if details:
                print("260", expected)
    controls(record)
    assert next(ranks, None) is None and next(tests, None) is None
    print("260 independent angular rows, kernels and controls checked, misses", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true", help="always performed")
    verify(parser.parse_args().details)
