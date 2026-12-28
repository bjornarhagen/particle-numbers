"""Interpolate stationary cofactors and certify all signs by positive coefficients."""

import csv
from itertools import permutations, product
from math import comb, factorial
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BOUNDARY = {3: (-1, 22, -15), 4: (-11, 109, -149, 75)}
LOW = {1: 0, 2: 0, 3: 46957, 4: 119164}
SCALE = 10**6


def representatives(k):
    # Encode by pairs of destinations. Require all states reachable
    # from 0 and able to reach 0, then keep the least relabeling.
    variants = tuple(permutations(range(k)))
    for rows in product(tuple(product(range(k), repeat=2)), repeat=k):
        out = back = {0}
        for _ in range(k-1):
            out = out | {w for i in out for w in rows[i]}
            back = back | {i for i, pair in enumerate(rows) if any(j in back for j in pair)}
        if len(out) < k or len(back) < k:
            continue
        images = set()
        for order in variants:
            image = tuple((order.index(rows[i][0]), order.index(rows[i][1])) for i in order)
            if image < rows:
                break
            images.add(image)
        else:
            code = 0
            for even, odd in rows:
                code = (code*k+even)*k+odd
            yield rows, code, len(images)


def determinant(mat):
    # Fraction-free elimination with row pivoting.
    n = len(mat)
    previous = sign = 1
    for i in range(n-1):
        if not mat[i][i]:
            pivot = next((j for j in range(i+1, n) if mat[j][i]), None)
            if pivot is None:
                return 0
            mat[i], mat[pivot] = mat[pivot], mat[i]
            sign = -sign
        a = mat[i][i]
        for j in range(i+1, n):
            for t in range(i+1, n):
                num = a*mat[j][t]-mat[j][i]*mat[i][t]
                mat[j][t], rem = divmod(num, previous)
                assert not rem
        previous = a
    return sign*mat[-1][-1]


def evaluate(rows, r):
    # Columns are sources. Outside the probability range r is just
    # a polynomial interpolation node.
    n = 2*len(rows)
    mat = [[5*int(i == j) for j in range(n)] for i in range(n)]
    for i, destinations in enumerate(rows):
        for parity, target in enumerate(destinations):
            for old in (0, 1):
                coeff = 3 if old == parity else 2
                mat[2*target+old][2*i+old] -= (1-r)*coeff
                mat[2*target+1-old][2*i+old] -= r*coeff
    values = []
    for i in range(n):
        minor = [row[:i]+row[i+1:] for j, row in enumerate(mat) if j != i]
        value, remainder = divmod(determinant(minor), r)
        assert not remainder
        values.append(value)
    return values


def times_linear(p, a, b):
    return [a*p[0], *(a*v+b*u for u, v in zip(p, p[1:])), b*p[-1]]


def interpolate(points):
    # Lagrange basis at 1,...,n with common denominator (n-1)!.
    n = len(points)
    result = [0]*n
    for j, value in enumerate(points, start=1):
        basis = [value*(-1)**(n-j)*comb(n-1, j-1)]
        for i in range(1, n+1):
            if i != j:
                basis = times_linear(basis, -i, 1)
        for i, x in enumerate(basis):
            result[i] += x
    den = factorial(n-1)
    assert all(x % den == 0 for x in result)
    return [x//den for x in result]+[0]*(7-n)


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def quotient_or_none(p, factor):
    work = trim(p.copy())
    if len(work) < len(factor):
        return None
    result = [0]*(len(work)-len(factor)+1)
    for i in reversed(range(len(result))):
        coefficient, rem = divmod(work[i+len(factor)-1], factor[-1])
        if rem:
            return None
        result[i] = coefficient
        for j, value in enumerate(factor):
            work[i+j] -= coefficient*value
    return result if not any(work) else None


def positive(p, lo, hi, scale, depth=0):
    # Expand [scale*(1+t)]^m p((lo+hi*t)/(scale*(1+t))).
    result = [p[-1]]
    for n, coefficient in enumerate(reversed(p[:-1]), start=1):
        result = times_linear(result, lo, hi)
        c = coefficient*scale**n
        for j in range(n+1):
            result[j] += c*comb(n, j)
    if min(result) > 0:
        return depth
    assert depth < 20 and min(result[0], result[-1]) > 0, (p, lo, hi, scale)
    return max(positive(p, 2*lo, lo+hi, 2*scale, depth+1),
               positive(p, lo+hi, 2*hi, 2*scale, depth+1))


def certify(k, code, weights):
    total = [sum(col) for col in zip(*weights, strict=True)]
    deepest = positive(trim(total), 0, SCALE//2, SCALE)
    mask = 0
    for i in range(k):
        excess = [2*b-a for a, b in zip(weights[2*i], weights[2*i+1], strict=True)]
        part = quotient_or_none(excess, BOUNDARY[k]) if k > 2 else None
        if part is not None:
            mask |= 1 << i
        try:
            deepest = max(deepest, positive(part or trim(excess), LOW[k], SCALE//2, SCALE))
        except AssertionError:
            print("failed", k, code, i, "polynomial", excess, flush=True)
            raise
    return mask, deepest


def write(file, names, rows):
    with (ROOT/file).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(rows)


def main():
    tests, controls = [], []
    for k in range(1, 5):
        ties = []
        count = depth = 0
        for rows, code, copies in representatives(k):
            values = [evaluate(rows, r) for r in range(1, 2*k)]
            weights = [interpolate(v) for v in zip(*values, strict=True)]
            mask, deepest = certify(k, code, weights)
            count += 1
            depth = max(depth, deepest)
            if mask:
                ties.append((code, mask))
            for i in range(k):
                tests.append((k, code, i, *weights[2*i], *weights[2*i+1]))
            controls.append((k, code, copies, mask))
        print(k, "representatives", count, "ties", ties, "max subdivisions", depth, flush=True)
    assert len(tests) == 3737 and len(controls) == 951
    write("tests.csv", "k code i A0 A1 A2 A3 A4 A5 A6 B0 B1 B2 B3 B4 B5 B6", tests)
    write("controls.csv", "k code copies tieMask", controls)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Verification requires assertions")
    main()
