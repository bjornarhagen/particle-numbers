"""Check the period derivatives by elimination and compare the uniform frequencies."""
import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def polynomials(b, u, x):
    # Each pair lists the base phase first and the scalar transfer angle second.
    den = 1+b
    s = 2*b+(3+b)*u
    w = 2*(u-1)*x**2+(1+2*x)*den*u
    f = 2*s*x**2*(x+b)+3*den**2*u**2+3*s*u*x*(x+den)
    delta = 3*s*u*((9+3*b)*u-2*b*b)
    p = (x+b)*(u*(x+1)-2*x*x)
    return (den*(1-u), 1, 1-x, p), (delta, w, f, p)


def gradients(b, u, x):
    # The four linear polynomials of (2), collected here by powers of u.
    pb = (1-u)*(x+b)
    pu = (-4*b*(b+1)*x+u*(5*b*b+3*b-2+(3+b-2*b*b)*x)+u*u*(b*b-1))
    jb = 2*u*b*(b+2*x)+u*u*(b*b+4*b+1+(b+5)*x)
    ju = (-8*b**3-4*b*b*(b+4)*x
          -u*(8*b**3+24*b*b+4*b+(6*b*b+14*b)*x)
          +u*u*(6-b**3-4*b*b-b+(3-2*b-b*b)*x))
    return pb, pu, jb, ju


def central(before2, before1, after1, after2):
    numerator = before2-8*before1+8*after1-after2
    assert numerator % 12 == 0
    return numerator//12


def derivative(b, u, x, axis):
    shifted = []
    for offset in (-2, -1, 1, 2):
        inputs = [b, u, x]
        inputs[axis] += offset
        shifted.append(polynomials(*inputs))
    return [tuple(central(*terms) for terms in zip(*rows, strict=True))
            for rows in zip(*shifted, strict=True)]


def in_span(matrix, count):
    # Last two columns must be in the span of the first count columns.
    for i in range(count):
        pivot = next(j for j in range(i, len(matrix)) if matrix[j][i])
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        a = matrix[i][i]
        for j in range(i+1, len(matrix)):
            b = matrix[j][i]
            if not b:
                continue
            row = [a*x-b*y for x, y in zip(matrix[j], matrix[i], strict=True)]
            g = gcd(*row)
            matrix[j] = [x//g for x in row] if g > 1 else row
    assert all(not any(row) for row in matrix[count:])


def test_derivatives():
    for b, u in product(range(1, 30), repeat=2):
        h = u*(1-b)-2*b*b
        k = u+8
        matrices = [], []
        for x in range(11):
            values = polynomials(b, u, x)
            db, du, dx = (derivative(b, u, x, i) for i in range(3))
            pb, pu, jb, ju = gradients(b, u, x)
            for i, d in enumerate((1, 3)):
                factor, n, g, p = values[i]
                _, _, gx, px = dx[i]
                columns = []
                for j in range(d+3):
                    first = j*x**(j-1) if j else 0
                    columns.append(2*first*g*p-x**j*(2*gx*p+g*px))
                multipliers = (h, k*h) if i else (h, u*k*h)
                expected = (6*jb, 6*ju) if i else (pb, pu)
                for m, (df, dn, dg, dp), y in zip(
                        multipliers, (db[i], du[i]), expected, strict=True):
                    e = m*((df*p-factor*dp)*n*g+2*factor*p*(g*dn-n*dg))
                    columns.append(e-2*y*g*g*p)
                matrices[i].append(columns)
        in_span(matrices[0], 4)
        in_span(matrices[1], 6)


def quadratic(b, u, x):
    # Coefficients of x^i use b degree at most 3-i and u degree at most two.
    v0 = -(4+5*u)*b*b+(u*u-13*u)*b-2*u-u*u
    v1 = (2+6*u+u*u)*b*b+(2*u*u+3*u-8)*b-13*u+u*u
    v2 = (6+8*u+u*u)*b+12*u+3*u*u
    return v0+x*(v1+x*v2)


def test_sign(rows):
    for b, u, x in product(range(10), repeat=3):
        pb, pu, jb, ju = gradients(b, u, x)
        assert u*(u*(1-b)-2*b*b)*quadratic(b, u, x) == jb*pu-u*ju*pb
    count = 0
    indices = product(range(11), range(4), range(3))
    for powers, row in zip(indices, rows, strict=True):
        assert row[:3] == powers and row[3] <= 0
        if row[3]:
            count += 1
    assert count == 69
    for r, s, w in product(range(1, 12), range(1, 5), range(1, 4)):
        q, t, z = Q(r, 1+r), Q(s, 1+s), Q(1+2*w, 2+2*w)
        u = 2*q*q/(1+q)
        b = t*(q+q/(1+q))-q
        x = q-(q+b)*z
        pb, pu, jb, ju = gradients(b, u, x)
        h = u*(1-b)-2*b*b
        assert h > 0
        actual = (jb*pu-u*ju*pb)/(u*h)
        scale = (1+q)**5*(1+r)**10*(1+s)**3*(2+2*w)**2
        assert sum(c*r**i*s**j*w**k for i, j, k, c in rows) == actual*scale


def count(m, n):
    sigma = Q(2*n, m)
    base = (sigma*sigma-1)**2
    rad0 = base+sigma*sigma

    def beats(index):
        # Compare sqrt(rad) with sqrt(rad0) + 2*(x-1/4) from the Fourier limit.
        x = Q(index, m)**2
        diff = 2*x-Q(1, 2)
        assert diff > 0
        rad = base+4*sigma*sigma*x
        left = rad-rad0-diff*diff
        return left > 0 and left*left > 4*rad0*diff*diff

    left, right = m//2, m
    while right-left > 1:
        mid = (left+right)//2
        if beats(mid):
            left = mid
        else:
            right = mid
    assert not beats(right) and (left == m//2 or beats(left))
    return left-m//2


def least_turns(m, delta):
    # Strict inequality from (10) after clearing 32 delta.
    target = 12*m**4+4*delta*m*m-delta*delta
    n = m//2+1
    while 32*delta*n*n <= target:
        n += 1
    return n


def recurrences():
    # Multiply by 2+sqrt(3) twice per step, starting with powers zero and one.
    for start in ((1, 0), (2, 1)):
        a, b = start
        for _ in range(16):
            for _ in range(2):
                a, b = 2*a+3*b, a+2*b
            assert a*a-3*b*b == 1
            if start[1] == 0:
                assert b % 2 == 0
                m, last, delta = a, 3*(b//2), 3
            else:
                assert a % 2 == 0
                m, last, delta = b, a//2-1, 4*a-5
            assert m < 2*last and 3*m*m-4*last*last == delta
            assert 4*last*last < 3*m*m < 4*(last+1)**2


def test_thresholds(rows, details):
    recurrences()
    misses = []
    for m, row in enumerate(rows, 1):
        low = 1+m//2
        counts = [count(m, n) for n in (low, m, 2*m, 8*m)]
        assert counts == sorted(counts)
        assert (counts[0] > 0) == (m >= 3 and m != 4)
        assert (counts[1] > 0) == (m >= 3)
        last = next((j for j in range(m-1, low-1, -1) if 4*j*j < 3*m*m), 0)
        if last:
            assert 4*last**2 < 3*m*m < 4*(last+1)**2
            delta = 3*m*m-4*last**2
            assert delta >= 3
            total, need = last-low+1, least_turns(m, delta)
            assert count(m, need) == total
            assert need == low or count(m, need-1) < total
        else:
            assert m <= 2
            total = delta = 0
            need = low
        assert counts[-1] <= total and row == (m, low, *counts, total, last, delta, need)
        if details:
            print("cells", m, "changing pairs", counts, "possible", total, "least turns", need)
    needle = rows[96][-1]
    if any(97*row[-1] >= row[0]*needle for row in rows if row[0] != 97):
        misses.append("largest ratio at 97")
    if not 34*97 < needle < 35*97:
        misses.append("cost interval at 97")
    if not any(row[5] != row[6] for row in rows) or any(row[5] != row[6] for row in rows[:6]):
        misses.append("counts at 8m")
    return misses


def read(name, fields, length):
    with (HERE/name).open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == fields.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length and all(len(row) == len(fields.split()) for row in rows)
    return rows


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    test_derivatives()
    test_sign(read("gradients.csv", "r s w coefficient", 132))
    header = "m n0 at_n0 at_m at_2m at_8m possible last delta least_n"
    misses = test_thresholds(read("thresholds.csv", header, 128), details)
    print("389 checked four derivative identities, 132 coefficients and 128 ring sizes.")
    print("misses", misses)


if __name__ == "__main__":
    main()
