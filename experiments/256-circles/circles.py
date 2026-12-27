"""256. Homogeneous circle maps by exact projected tensor averages."""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIELDS = "ell i j wedge_output wplus wminus equator power_minus power power_plus transform"


def save(name, header, items):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        for row in items:
            assert len(row) == len(header.split())
            w.writerow(row)


def weights(l):
    # Average (1-z²)^m times a squared polynomial in z. Its even moments
    # follow successively by integrating z^(2k+1) (1-z²)^(m+1) by parts.
    target = []
    for m in range(1, l+1):
        q = l-m
        if q % 2:
            target.append(F(0))
            continue
        moments = [prod(F(2*j, 2*j+1) for j in range(1, m+1))]
        for k in range(q):
            moments.append(moments[-1]*F(2*k+1, 2*k+2*m+3))
        a = [F(1)]
        for j in range(q//2):
            a.append(-a[-1]*F((q-2*j)*(q-2*j-1), 4*(j+1)*(m+j+1)))
        coeff = [F(0)]*(q//2+1)
        for j, c in enumerate(a):
            for k in range(j+1):
                coeff[q//2-j+k] += c*(-1)**k*comb(j, k)
        norm = sum(x*y*moments[i+j] for i, x in enumerate(coeff)
                   for j, y in enumerate(coeff))
        target.append(a[-1]**2/norm)
    return target


def interpolate(target):
    coeff = [F(0)]*len(target)
    for m, value in enumerate(target, 1):
        lagrange = [value]
        for j in range(1, len(target)+1):
            if j == m:
                continue
            lagrange = [(x-y*j*j)/(m*m-j*j) for x, y in
                        zip([F(0)]+lagrange, lagrange+[F(0)])]
        for k, term in enumerate(lagrange):
            coeff[k] += term
    return coeff


def harmonics(l):
    # Carry unscaled planar iterates to keep each map integral.
    basis = []
    for offset in (0, 1):
        for first in range(l-offset+1):
            planar = {(first, l-offset-first): 1}
            out = {}
            for z in range(offset, l+1, 2):
                later = {}
                for (a, b), val in planar.items():
                    out[a, b, z] = val*(factorial(l)//factorial(z))
                    for i, j, m in ((a-2, b, a), (a, b-2, b)):
                        if m >= 2:
                            later[i, j] = later.get((i, j), 0)-m*(m-1)*val
                planar = later
            basis.append(out)
    return basis


def gradient(f):
    result = []
    for a, c in f.items():
        for i, n in enumerate(a):
            if n:
                entry = list(a)
                entry[i] -= 1
                result.append((i, tuple(entry), c*n))
    return result


def area_polynomials(basis):
    derivatives = list(map(gradient, basis))
    for left, right in combinations(derivatives, 2):
        entries = {}
        for i, a, v in left:
            for j, b, w in right:
                if i != j:
                    key = 3-i-j, tuple(x+y for x, y in zip(a, b))
                    entries[key] = entries.get(key, 0)+v*w*(1 if (j-i)%3 == 1 else -1)
        yield [(k, ab, v) for (k, ab), v in entries.items() if v]


def circle(w, areas):
    length = sum(x*x for x in w)

    @cache
    def pairings(exponents):
        if not any(exponents):
            return 1
        m = list(exponents)
        i = next(i for i, n in enumerate(m) if n)
        m[i] -= 1
        value = 0
        for j, k in enumerate(m):
            if k:
                m[j] -= 1
                value += k*((i == j)*length-w[i]*w[j])*pairings(tuple(m))
                m[j] += 1
        return value

    return [sum(w[i]*v*pairings(e) for i, e, v in area) for area in areas]


def high_powers(l, d, normals):
    # Count ordered d-tuples of sign slots by the number with odd occupancy.
    coeff = [1]+[0]*(2*l)
    for _ in range(d):
        new = [0]*(2*l+1)
        for k, count in enumerate(coeff):
            if k:
                new[k-1] += k*count
            if k < 2*l:
                new[k+1] += (2*l-k)*count
        coeff = new
    p = 2*l-1
    assert all((c > 0) == bool(k%2 and k <= d)
               for k, c in enumerate(coeff))
    assert sum(coeff) == (2*l)**d
    def scaled(x, y):
        n = sum(a*b for a, b in zip(x, y))
        r = sum(a*a for a in x)*sum(b*b for b in y)
        return sum(coeff[k]*n**k*r**((p-k)//2) for k in range(1, p+1, 2))
    return [[scaled(x, y) for y in normals] for x in normals]


def solve(matrix, rhs=None):
    # Integer row operations with exact gcd reductions.
    a = [r.copy() if rhs is None else r+[rhs[i]] for i, r in enumerate(matrix)]
    height = 0
    for j in range(len(matrix[0])):
        pivot = next((i for i in range(height, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        a[height], a[pivot] = a[pivot], a[height]
        p = a[height][j]
        for i in range(height+1, len(a)):
            q = a[i][j]
            if q:
                row = [p*x-q*y for x, y in zip(a[i], a[height])]
                g = gcd(*row)
                a[i] = [v//g for v in row] if g else row
        height += 1
    if rhs is None:
        return height
    assert height == len(matrix) == len(matrix[0])
    x = [0]*height
    for i in reversed(range(height)):
        r = a[i]
        b = r[-1]-sum(t*c for t, c in zip(r, x))
        x[i] = F(b, r[i])
    return x


def interior(poly):
    p = list(poly)
    while p and not p[-1]:
        p.pop()
    assert p
    degree = len(p)-1
    if not degree:
        return 0
    if abs(p[0]) == abs(p[-1]):
        return None
    if abs(p[0]) > abs(p[-1]):
        n = interior(p[::-1])
        return None if n is None else degree-n
    new = [p[-1]*v-p[0]*w for v, w in zip(p, reversed(p))]
    assert new[0] == 0
    n = interior(new[1:])
    return None if n is None else 1+n


def winding(l, sign):
    p = 2*l-1
    poly = [-sign*(p*p+1)]*2+[0]*(l-1)
    poly[l] += 2*p*p
    n = interior(poly)
    if n is None:
        return "tie"
    w = 2*n-l
    assert w == l-1-sign
    return w


def row_string(values):
    return " ".join(map(str, values))


def main():
    orders, tests, ties = [], [], []
    for l in range(1, 7):
        p, size = 2*l-1, l*(2*l+1)
        target = weights(l)
        angular = interpolate(target)
        sectoral = [F(l*comb(2*j, j)*comb(2*h, h), 4**(l-1))
                    for j, h in zip(range(l), reversed(range(l)))]
        assert min(sectoral) > 0 and sum(sectoral) == l and angular[-1] > 0
        if l == 2:
            assert angular == [F(-5, 8), F(5, 8)]
        for k, (w, d, c) in enumerate(zip(target, angular, sectoral)):
            orders.append((l, k, k+1, w, d, c))
        vectors = [(1, i, j) for i in range(p+1) for j in range(p+1-i)]
        assert len(vectors) == size
        basis = harmonics(l)
        areas = list(area_polynomials(basis))
        matrix = [circle(v, areas) for v in vectors]
        eq = [r for r, w in zip(matrix, vectors) if not w[2]]
        assert len(eq) == solve(eq) == p+1
        pairs = list(combinations(range(2*l+1), 2))
        sample = [(-1)**i*(i+1)*(j+1)**2 - (-1)**j*(j+1)*(i+1)**2 for i, j in pairs]
        output = [sum(x*y for x, y in zip(row, sample)) for row in matrix]
        assert solve(matrix, output) == sample

        powers = []
        for d in (p-2, p, p+2):
            if d > 0:
                array = high_powers(l, d, vectors)
                assert solve(array) == (size if d >= p else p*(p-1)//2)
                powers.append(list(map(row_string, array)))
            else:
                powers.append([""]*size)
        plus, minus = winding(l, 1), winding(l, -1)
        if "tie" in (plus, minus):
            ties.append((l, plus, minus))
        phase = (1, 0, -1, 0)
        sector = []
        for i, j in pairs:
            # Im(conj(i^(l-i)) i^(l-j)) = sin((i-j) pi/2).
            sector.append(comb(l, i)*comb(l, j)*phase[(i-j-1)%4])
        for w, row, value, low, exact, high in zip(vectors, matrix, output, *powers):
            _, i, j = w
            norm = 1+i*i+j*j
            expected = sum(c*j**(2*k+1)*norm**(l-1-k)
                           for k, c in enumerate(sectoral))
            signal = sum(x*y for x, y in zip(row, sector))
            assert signal == expected*l*2**(l-1)*factorial(l-1)*factorial(l)**2
            assert (signal == 0) == (j == 0)
            tests.append((l, i, j, value, plus, minus, signal,
                          low, exact, high, row_string(row)))
    save("orders", "ell k m w d c", orders)
    save("tests", FIELDS, tests)
    print("256 checked", len(tests), "rows. Unresolved recursions:", ties)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
