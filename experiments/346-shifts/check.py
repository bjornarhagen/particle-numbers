"""Independent determinant, exact moment-system and worst-case clock checks."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import factorial, isqrt, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
Q = 1 << 1600
S = 1 << 224
BILLION = 10**9


def read(file, header, count):
    with (BASE/file).open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        data = list(rows)
    assert len(data) == count
    return data


def g(x, unit):
    # Rationalize sqrt(1+x²)−1. The lower denominator changes
    # the scaled value by <1, then truncation loses <1.
    n = isqrt((1+x*x)*unit**2)
    c = x*x*unit**2//(unit+n)
    assert (unit+c-1)**2 <= (1+x*x)*unit**2 <= (unit+c+1)**2
    if not x:
        assert c == 0
    return c


@cache
def terms(k):
    data = []
    for perm in permutations(range(k)):
        inversions = sum(perm[i] > perm[j] for j in range(k) for i in range(j))
        data.append((perm, (-1)**inversions))
    return data


def det(rows):
    total = 0
    for perm, sign in terms(len(rows)):
        total += sign*prod(row[v] for row, v in zip(rows, perm, strict=True))
    return total


def obstruction(k, M, name):
    if name == "near":
        js = list(range(k))
    elif name == "distant":
        js = list(range(M*M, M*M+k))
    else:
        assert name == "split"
        js = [(-2*M-i-M if i & 1 else i+M) for i in range(k)]
    step = M//8
    assert step % 2 == 0 and M-step >= 2 and M+(k+1)*step <= 2*M
    rows = []
    for r in range(k+1):
        xs = [M+r*step+j for j in js]
        rows.append([g(x-step, Q)+g(x+step, Q)-2*g(x, Q) for x in xs])
    D = 4+max(abs(x) for row in rows for x in row)
    error = 4*k*factorial(k)*D**(k-1)
    minors = [det(rows[:i]+rows[i+1:]) for i in range(k+1)]
    assert min(map(abs, minors)) > error
    signed = [a*(-1)**i for i, a in enumerate(minors)]
    for col in zip(*rows, strict=True):
        assert sum(x*y for x, y in zip(col, signed, strict=True)) == 0
    full = det([[1]+row for row in rows])
    assert full == sum(signed)
    # The extra column is exact. Expand along it for the error.
    pad = (k+1)*error
    a, b = abs(full), sum(map(abs, minors))
    assert b >= a > pad
    return F(step*step*(a-pad), 4*(b+pad)), F(step*step*(a+pad), 4*(b-pad))


def check_moments(misses):
    cases = {(k, m, s) for k in range(2, 7) for m in range(4, 21, 4)
             for s in ("near", "split", "distant")}
    values = {}
    for row in read("moments.csv", "k m list exponent V9 excluded", 75):
        k, m, label, exponent, mantissa, test = row
        k, m, test = int(k), int(m), int(test)
        cases.remove((k, m, label))
        low, high = obstruction(k, 1 << m, label)
        values[k, m, label] = low, high
        scale = F(2)**int(exponent)
        assert scale <= low <= high < 2*scale
        assert int(mantissa)*scale <= low*BILLION <= high*BILLION < (int(mantissa)+1)*scale
        assert test == int(low >= 1) == int(high >= 1)
        if label == "distant":
            if test:
                misses.append((k, m, label))
        elif m in (12, 20) and not test:
            misses.append((k, m, label))
    assert not cases
    for key, (a, b) in values.items():
        k, m, name = key
        if name != "distant" and m > 4:
            old = values[k, m-4, name]
            if old[1] >= a:
                assert old[0] >= b
                misses.append(("growth", k, m, name))


def solve(rows):
    n = len(rows)
    a = [row[:] for row in rows]
    for j in range(n):
        i = next(r for r in range(j, n) if a[r][j])
        a[i], a[j] = a[j], a[i]
        factor = a[j][j]
        a[j] = [x/factor for x in a[j]]
        for i in range(n):
            if i != j:
                factor = a[i][j]
                a[i] = [x-factor*y for x, y in zip(a[i], a[j], strict=True)]
    result = [row[-1] for row in a]
    for row in rows:
        assert sum(x*y for x, y in zip(row[:-1], result, strict=True)) == row[-1]
    return result


def h2(xs):
    return (sum(xs)**2+sum(x*x for x in xs))/2


def h3(xs):
    total = sum(xs)
    return (total**3+3*total*sum(x*x for x in xs)+2*sum(x**3 for x in xs))/6


def get_design(M, k, name, parameter, R, least):
    if name == "quartic":
        assert k == 2 and R <= parameter*M*M < R+1
        js = [least, least+2*R]
        assert js == [-R-M//2, R-M//2]
        base = R*(R*R-2*M*M)
        return js, [F(base-M//2), F(base+M//2)]

    assert name == "moment" and R**k <= parameter**k*M**(k+2) < (R+1)**k
    js = [least]+[R*i for i in range(1, k)]
    b = [F(j, R) for j in js]
    assert least < 0 and h3(b) >= 0 and h3([F(least-1, R), *b[1:]]) < 0
    if k == 2:
        assert least == -R and not h3(b)
    nodes = [1/x for x in b]
    basis = [[x**r for x in nodes] for r in range(k)]
    powers = [solve([row+[F(i == target)] for i, row in enumerate(basis)])
              for target in (0, k-1)]
    u, v = [sum(a*x**3 for a, x in zip(w, b, strict=True)) for w in powers]
    assert u == h3(b) and v == (-1)**(k-1)*prod(b)*h2(b)
    matrix = [row+[F(i == 0)] for i, row in enumerate(basis[:-1])]
    approximate = [F(8*j**4-4*j**2+3, 8*j**4) for j in js]
    matrix.append([x**3*y for x, y in zip(b, approximate, strict=True)]+[F(0)])
    w = solve(matrix)
    return js, [2*abs(j)**3*x for j, x in zip(js, w, strict=True)]


def clock_bounds(M, js, coefficients):
    # Work with a common scalar denominator in F(n). Each g has
    # absolute error at most one unit in the last place.
    den = prod(x.denominator for x in coefficients)
    weights = [(x*den).numerator for x in coefficients]
    assert [F(x, den) for x in weights] == coefficients
    norm = sum(map(abs, weights))
    scale = den*4*S
    field, pieces = {}, {}
    for n in range(1-M, 2*M+1):
        pieces[n] = [abs(w)*g(n+j, S) for w, j in zip(weights, js, strict=True)]
        field[n] = sum(a if w > 0 else -a for a, w in zip(pieces[n], weights, strict=True))

    errors = []
    speeds = []
    for a in range(1, M+1):
        signs = [(j+a > 0)-(j+a < 0) for j in js]
        for b in range(1, M+1):
            errors.append(abs(field[a+b]-field[a-b]-a*b*scale))
            speeds.append(sum(s*(x-y) for s, x, y in
                              zip(signs, pieces[a+b], pieces[a-b], strict=True)))
    assert min(speeds) > 2*norm
    margin = scale//2
    e, A = max(errors), max(speeds)
    ok = e+2*norm < margin
    if not ok:
        assert e-2*norm >= margin
        rho = F(0), F(0)
    else:
        rho = tuple(min(F(margin-cost+shift, speed-shift)
                        for cost, speed in zip(errors, speeds, strict=True))
                    for shift in (-2*norm, 2*norm))
    assert 0 <= rho[0] <= rho[1]
    return (F(e-2*norm, scale), F(e+2*norm, scale)), (
        F(A-2*norm, scale), F(A+2*norm, scale)), rho, ok


def check_field(text, interval, multiplier):
    low, high = interval
    assert int(text) <= low*multiplier*BILLION <= high*multiplier*BILLION < int(text)+1


def check_designs(misses, details):
    cases = {(M, k, "moment", B) for M in (8, 16, 32, 64) for k in range(2, 7)
             for B in (1, 2, 4)}
    cases.update((M, 2, "quartic", r) for M in (8, 16, 32, 64)
                 for r in (F(2, 3), F(3, 4), 1))
    header = "M k design factor scale least peak9 error9 speed9 tolerance9 works"
    for row in read("designs.csv", header, 72):
        M, k, name, r, R, least, peak, delta, speed, tol, result = row
        M, k, r, R = int(M), int(k), F(r), int(R)
        cases.remove((M, k, name, r))
        js, c = get_design(M, k, name, r, R, int(least))
        error, A, rho, ok = clock_bounds(M, js, c)
        assert int(result) == ok
        x = max(map(abs, c))
        check_field(peak, (x, x), F(1, R**3))
        check_field(delta, error, F(1))
        check_field(speed, A, F(1, M*R**3))
        check_field(tol, rho, M*R**3)
        if name == "moment":
            prediction = r == 4 or (r == 2 and k >= 3) or k >= 4
            if ok != prediction:
                misses.append((name, M, k, r))
        else:
            if ok != (r*r > F(1, 2)):
                misses.append((name, M, r))
            if M == 64:
                target = 1/(4*r*r)
                x, y = (100*(a-target) for a in error)
                if x <= -1 or y >= 1:
                    assert y <= -1 or x >= 1
                    misses.append(("accuracy", r))
        if details:
            print("M", M, "k", k, name, r, "error in billionths", delta)
    assert not cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    failures = []
    args = parser.parse_args()
    check_moments(failures)
    check_designs(failures, args.details)
    print("346 verified 75 cofactor bounds and 72 clocks. Misses", failures)
