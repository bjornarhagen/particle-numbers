"""Audit step summaries in 156, with a second direct product for selected rows."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import isqrt, lcm
from pathlib import Path
import sys


if not __debug__:
    raise SystemExit("Checks require assertions.")
HERE = Path(__file__).resolve().parent
INPUT = HERE if (HERE/"steps.csv").exists() else HERE.parent/"156-persist"


def data(name, fields, folder=HERE):
    csv.field_size_limit(1000000)
    with (folder/(name+".csv")).open() as stream:
        rows = csv.reader(stream)
        assert next(rows) == fields.split()
        for row in rows:
            assert len(row) == len(fields.split())
            yield tuple(map(int, row))


def inequalities(details):
    grid = [(F(i, 2), F(j, 2)) for i in range(-4, 5) for j in range(-4, 5)]
    A = F(53, 16)
    expected = defaultdict(Counter)
    for x, y in grid:
        u = x*x+y*y
        for z, t in grid:
            v = z*z+t*t
            a, b = x-z, y-t
            p, q = x+z, y+t
            c, d = 2*A-u-v, a*p+b*q
            norm = (c*a-d*p)**2+(c*b-d*q)**2
            assert norm == c*c*(a*a+b*b)+(p*p+q*q-2*c)*d*d
            assert d == u-v
            lo, hi = min(u, v), max(u, v)
            full = norm <= 4*max(A-lo, 3*hi-A)**2*(a*a+b*b)
            weak = norm <= 4*max(A-lo, hi-A)**2*(a*a+b*b)
            assert full
            if (x, y, z, t) == (1, 0, 2, 0):
                assert not weak
            expected[16*u, 16*v][weak] += 1
    total = failed = 0
    for i, j, n, exact, tangent in data("inequalities", "first16 second16 pairs failures tangent_failures"):
        ref = expected.pop((i, j))
        assert exact == 0 and ref.total() == n and ref[False] == tangent
        total += n
        failed += tangent
    assert not expected and total == 81**2 and failed > 0
    if details:
        print("166 tangent failures", failed, "/", total)


def convolution(x, y):
    # A list of spatial rows for each power of time. No integer packing.
    width = len(x[0])+len(y[0])-1
    result = [[0]*width for _ in range(len(x)+len(y)-1)]
    cols = [[(m, a) for m, a in enumerate(row) if a] for row in y]
    for i, xs in enumerate(x):
        left = [(m, v) for m, v in enumerate(xs) if v]
        for j, right in enumerate(cols):
            row = result[i+j]
            for a, u in left:
                for b, v in right:
                    row[a+b] += u*v
    return result


def residual(coeff, k, p, h, S):
    rev = [row[::-1] for row in coeff]
    cube = convolution(convolution(coeff, coeff), rev)
    square = convolution(coeff, rev)
    U = sum(abs(x) for row in square for x in row)
    V = max(0, 2*square[0][2*k]-U)
    for row in cube:
        for m in range(len(row)):
            row[m] *= 16
    errors = 0
    for j in reversed(range(p+1)):
        for i, a in enumerate(coeff[j]):
            m, loc = i-k, i+2*k
            cube[j][loc] += (m*m-16)*a*S*S
            if j:
                cube[j-1][loc] += 8*j*h*a*S*S
            if j >= 2:
                cube[j-2][loc] += 16*j*(j-1)*h*h*a*S*S
    for j in range(p-1):
        bound = 8*(j+2)*(j+1)*h*h*S*S
        errors += sum(not -bound < a <= bound for a in cube[j][2*k:4*k+1])
    half = 16*h*h*S*S
    mutation = int(abs(cube[0][3*k]+2*half) > half)

    def norm(rows):
        cost = F(0)
        for j, row in enumerate(rows):
            square = sum(x*x for x in row)
            if square:
                cost += F(isqrt(square-1)+1, j+1)
        return cost*lcm(*range(1, 3*p+2))

    total = norm(cube)
    return (U, V, total, total-norm(cube[:p+1]),
            total-norm([z[2*k:4*k+1] for z in cube]), errors, mutation)


def terminal(wave, speed, k, h, S):
    density = convolution([wave], [wave[::-1]])[0]
    density[2*k] -= S*S
    J = 8*sum(x*x for x in density)
    J += S*S*sum(m*m*a*a for m, a in enumerate(wave, -k))
    J += 16*(S*h)**2*sum(v*v for v in speed)
    r = S*S*4
    root = isqrt(((J << 160)-1)//(r*r))+1 if J else 0
    gap = 2*abs(wave[k-1])-sum(map(abs, wave))
    protection = int(88000*(root+6*2**68)**2 < 939*7*2**160)
    return J, root, gap, protection, int(gap*4096 > 5*S)


def ledger(y, U, V, I, p, h, S):
    g = max(0, 165*S*S-64*V, 192*U-257*S*S)
    lim = 1536*h*S*S
    if U > 36*S*S or g >= lim:
        return None
    den = 16*S**3*h*lcm(*range(1, 3*p+2))
    num = (den*y+I*2**128)*(lim+g)**4
    den *= (lim-g)**4
    return (num+den-1)//den


def steps():
    with (INPUT/"steps.csv").open() as stream:
        rows = csv.reader(stream)
        assert next(rows) == "id step upper lower integral Y128 coefficients".split()
        yield from rows


def verify(full, details):
    inequalities(details)
    points = data("endpoints", "id step J root80 margin energy dominance match")
    original = data("targets", "id step J root80 margin energy dominance", INPUT)
    summaries = data("slabs", "id step upper lower integral time_tail space_tail failures mutated match")
    counts = Counter(int(row[0]) for row in steps())
    assert set(counts) in ({1}, {1, 2})
    done = targets = times = modes = 0
    prev = None
    for ident, tick, top, bottom, cost, printed, vec in steps():
        key, t = int(ident), int(tick)
        if key != prev:
            assert key == (1 if prev is None else prev+1)
            prev = key
            k, p, h, bits = {1: (32, 10, 8, 48), 2: (128, 16, 16, 80)}[key]
            S = 1 << bits
            wave = [S*int(j == 0) for j in range(-k, k+1)]
            signs = {-2: -1, -1: -2, 1: 2, 2: 1}
            speed = [signs.get(j, 0)*S//(2*h) for j in range(-k, k+1)]
            last = y = 0
            picks = {1, counts[key], (counts[key]+3)//4, (counts[key]+1)//2, (3*counts[key]+3)//4}
        last += 1
        assert last == t
        values = list(map(int, vec.split()))
        cols = 2*k+1
        assert len(values) == (p+1)*cols
        a = [values[j:j+cols] for j in range(0, len(values), cols)]
        assert a[:2] == [wave, speed]
        wave = [sum(c) for c in zip(*a)]
        speed = [sum(j*x for j, x in enumerate(c)) for c in zip(*a)]
        summary = int(top), int(bottom), int(cost)
        assert 0 <= summary[1] <= summary[0] and summary[2] >= 0
        y = ledger(y, *summary, p, h, S)
        assert printed == (str(y) if y is not None else "")
        if t in picks:
            row = next(summaries)
            assert row[:5] == (key, t, *summary)
            loss1, loss2, errors, altered, matches = row[5:]
            assert 0 <= loss1 <= summary[2] and 0 <= loss2 <= summary[2]
            assert (errors, altered, matches) == (0, 1, 1)
            if full:
                print("166 direct replay", key, t, flush=True)
                assert row[2:-1] == residual(a, k, p, h, S)
            if details:
                print("166 loss numerators", key, t, loss1, loss2)
            done += 1
            times += int(loss1 > 0)
            modes += int(loss2 > 0)
        if t >= 8*h and t % h == 0 and y is not None and 4096*y < 2**128:
            row = next(points)
            assert row[:-1] == next(original) == (key, t, *terminal(wave, speed, k, h, S))
            assert row[-1] == 1
            targets += 1
    for table in (points, original, summaries):
        assert next(table, None) is None
    print("166 checked", done, "slabs", targets, "endpoints",
          "strict tail losses in time and space", times, modes,
          "with direct products" if full else "conditional on saved products")


if __name__ == "__main__":
    verify("--replay" in sys.argv, "--details" in sys.argv)
