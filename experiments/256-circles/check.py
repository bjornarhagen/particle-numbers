"""256. Audit via spectral polynomials on real harmonics and exact elimination."""
import argparse
import csv
from fractions import Fraction as Rat
from itertools import combinations
from math import comb, factorial, lcm, prod
from pathlib import Path


def read(stem):
    with Path(__file__).with_name(stem+".csv").open(newline="") as src:
        return list(csv.DictReader(src))


def check_coefficients(l, orders):
    weights = []
    polar = [Rat(l)]
    for h in range(1, l):
        polar[0] *= Rat(2*h-1, 2*h)
    for k in range(l-1):
        h = l-1-k
        polar.append(polar[-1]*Rat(h*(2*k+1), (k+1)*(2*h-1)))
    for m in range(1, l+1):
        t = l-m
        if t%2:
            weights.append(Rat(0))
            continue
        # Closed coefficients and direct average of powers of z.
        a = [Rat((-1)**j * factorial(t)*factorial(m),
                 factorial(t-2*j)*4**j*factorial(j)*factorial(m+j))
             for j in range(t//2+1)]
        norm = sum(b*c*(-1)**u*comb(m+i+j, u)/((t-i-j+u)*2+1)
                   for i, b in enumerate(a) for j, c in enumerate(a)
                   for u in range(m+i+j+1))
        weights.append(a[-1]**2/norm)
    assert len(orders) == l
    d = []
    for k, r in enumerate(orders):
        assert int(r["k"]) == k and int(r["m"]) == k+1
        assert Rat(r["w"]) == weights[k] and Rat(r["c"]) == polar[k] > 0
        d.append(Rat(r["d"]))
    for m, expected in enumerate(weights, 1):
        assert sum(v*m**(2*k) for k, v in enumerate(d)) == expected
    assert d[-1] > 0 and (l != 2 or d == [Rat(-5, 8), Rat(5, 8)])
    return d


def assemble(l):
    basis = []
    for z in (0, 1):
        for x in range(l-z+1):
            y = l-z-x
            col = {}
            for a in range(x//2+1):
                for b in range(y//2+1):
                    k = a+b
                    i, j = x-2*a, y-2*b
                    col[i, j, z+2*k] = ((-1)**k*comb(k, a)
                        *(factorial(l)//factorial(z+2*k))
                        *(factorial(x)//factorial(i))*(factorial(y)//factorial(j)))
            basis.append(col)
    return basis


def metric(l, basis):
    den = prod(range(1, 2*l+2, 2))
    m = [prod(range(1, i, 2)) if i%2 == 0 else 0 for i in range(2*l+1)]
    def inner(f, g):
        return sum(a*b*m[x+u]*m[y+v]*m[z+w]
                   for (x, y, z), a in f.items() for (u, v, w), b in g.items())
    return den, [[inner(f, g) for g in basis] for f in basis]


def generator(l, w, basis):
    # D_w preserves degree and harmonicity. Only z powers 0 and 1 are needed.
    n = 2*l+1
    out = [[0]*n for _ in range(n)]
    for col, f in enumerate(basis):
        for exps, c in f.items():
            if exps[2] > 2:
                continue
            for j, v in enumerate(exps):
                for delta in (1, -1):
                    idx = list(exps)
                    idx[j] -= 1
                    idx[(j-delta)%3] += 1
                    if v and idx[2] < 2:
                        row = idx[0]+(l+1)*idx[2]
                        out[row][col] += c*v*delta*w[(j+delta)%3]
    assert all(x % factorial(l) == 0 for row in out for x in row)
    return [[x//factorial(l) for x in row] for row in out]


def multiply(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x, y in zip(r, c)) for c in bt] for r in a]


def angular(l, w, basis, co, gram):
    scale, matrix = gram
    D = generator(l, w, basis)
    R = sum(x*x for x in w)
    common = lcm(*(v.denominator for v in co))
    scaled = [int(x*common)*(-1)**j*R**(l-1-j) for j, x in enumerate(co)]
    n = len(D)
    powers = multiply(matrix, D)
    D2 = multiply(D, D)
    sum_matrix = [[0]*n for _ in range(n)]
    for k, c in enumerate(scaled):
        if k:
            powers = multiply(powers, D2)
        for i in range(n):
            for j in range(n):
                assert powers[i][j] == -powers[j][i]
                sum_matrix[i][j] += c*powers[i][j]
    factor = Rat(2**l*factorial(l), common*scale)
    vals = [sum_matrix[i][j]*factor for i, j in combinations(range(n), 2)]
    assert all(x.denominator == 1 for x in vals)
    return list(map(int, vals))


def eliminate(data, target=None):
    rows = [(x+[target[i]]) if target is not None else x.copy() for i, x in enumerate(data)]
    h, d = 0, 1
    for col in range(len(data[0])):
        pivot = next((j for j in range(h, len(rows)) if rows[j][col]), None)
        if pivot is None:
            continue
        rows[h], rows[pivot] = rows[pivot], rows[h]
        p = rows[h][col]
        for i in range(h+1, len(rows)):
            m = rows[i][col]
            for j in range(col+1, len(rows[i])):
                a, b = divmod(p*rows[i][j]-rows[h][j]*m, d)
                assert b == 0
                rows[i][j] = a
            rows[i][col] = 0
        d = p
        h += 1
    if target is None:
        return h
    assert len(rows) == len(data[0]) == h
    solve = [0]*h
    for i in reversed(range(h)):
        rhs = rows[i][-1]-sum(rows[i][j]*solve[j] for j in range(i+1, h))
        solve[i], rem = divmod(rhs, rows[i][i])
        assert not rem
    return solve


def odd(l, degree, directions):
    p = 2*l-1
    # k positive signs, (2l-k) negative signs.
    spectrum = [0]*(2*l+1)
    for k in range(2*l+1):
        f = comb(2*l, k)*(2*k-2*l)**degree
        for a in range(k+1):
            for b in range(2*l-k+1):
                spectrum[a+b] += f*comb(k, a)*comb(2*l-k, b)*(-1)**b
    assert all(x%(2**(2*l)) == 0 for x in spectrum)
    assert all((x > 0 if i%2 and i <= degree else x == 0)
               for i, x in enumerate(spectrum))

    def entry(u, v):
        cc = (u[1]*v[1]+u[2]*v[2]+1)
        rr = (1+u[1]**2+u[2]**2)*(1+v[1]**2+v[2]**2)
        n = sum((spectrum[p-2*k] >> (2*l))*cc**(p-2*k)*rr**k for k in range(l))
        return n

    return [[entry(r, s) for s in directions] for r in directions]


def winding(l, sign):
    exponent = 2*l-1
    q = -sign*Rat(1+exponent**2, 2*exponent**2)
    v = [Rat(0)]*(l+1)
    v[-1] += 1
    v[0] += q
    v[1] += q
    count = 0
    while len(v) > 1:
        if v[-1] == 0:
            v.pop()
            continue
        if abs(v[0]) == abs(v[-1]):
            return "tie"
        if abs(v[0]) > abs(v[-1]):
            mult = v[-1]/v[0]
            v = [a-b*mult for a, b in zip(v, reversed(v))][:-1]
        else:
            mult = v[0]/v[-1]
            v = [a-b*mult for a, b in zip(v, reversed(v))][1:]
            count += 1
        assert abs(mult) < 1
    assert v[0] and count == (l-1 if sign == 1 else l)
    return str(2*count-l)


def ints(text):
    return [int(v) for v in text.split()]


def verify(details):
    rows = read("tests")
    orders = read("orders")
    assert len(orders) == 21 and len(rows) == sum(l*(2*l+1) for l in range(1, 7))
    for l in range(1, 7):
        p, D, n = 2*l-1, l*(2*l+1), 2*l+1
        subset = [r for r in rows if int(r["ell"]) == l]
        assert len(subset) == D
        directions = [(1, int(r["i"]), int(r["j"])) for r in subset]
        assert directions == [(1, i, j) for i in range(p+1) for j in range(p+1-i)]
        co = check_coefficients(l, [r for r in orders if int(r["ell"]) == l])
        basis = assemble(l)
        gram = metric(l, basis)
        full = []
        plus, minus = winding(l, 1), winding(l, -1)
        for rec, w in zip(subset, directions):
            row = angular(l, w, basis, co, gram)
            assert row == ints(rec["transform"])
            full.append(row)
            even = [comb(l, i) * (-1)**((l-i)//2) if i <= l and (l-i)%2 == 0 else 0 for i in range(n)]
            odd_part = [comb(l, i) * (-1)**((l-i)//2) if i <= l and (l-i)%2 else 0 for i in range(n)]
            polar = sum((even[i]*odd_part[j]-even[j]*odd_part[i])*v
                        for (i, j), v in zip(combinations(range(n), 2), row))
            assert polar == int(rec["equator"])
            assert (polar > 0 if w[2] else polar == 0)
            assert rec["wplus"] == plus and rec["wminus"] == minus

        eq = [r for r, w in zip(full, directions) if w[2] == 0]
        assert eliminate(eq) == len(eq) == p+1
        wedge = eliminate(full, [int(r["wedge_output"]) for r in subset])
        P = [j if j%2 else -j for j in range(1, n+1)]
        Q = [j*j for j in range(1, n+1)]
        assert wedge == [P[i]*Q[j]-P[j]*Q[i] for i, j in combinations(range(n), 2)]
        for degree, field in zip((p-2, p, p+2), ("power_minus", "power", "power_plus")):
            if degree <= 0:
                assert all(not r[field] for r in subset)
                continue
            matrix = odd(l, degree, directions)
            assert matrix == [ints(r[field]) for r in subset]
            assert eliminate(matrix) == (p*(p-1)//2 if degree < p else D)
        if details:
            print("256 ell", l, "dimension", D, "windings", plus, minus, flush=True)
    print("256 verified", len(rows), "complete rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
