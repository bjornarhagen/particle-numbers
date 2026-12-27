"""Test hidden turns with complete site and Fourier intensities."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path


HERE = Path(__file__).resolve().parent
H = 2**48
PI = F("3.14159265358979323846")
PHASES = ((3, 4), (-3, 4), (-3, -4), (3, -4), (5, 0), (0, 5), (-5, 0), (0, -5))


def measure_pi():
    def arc(k):
        lo = sum(F((-1)**m, (2*m+1)*k**(2*m+1)) for m in range(16))
        return lo, lo+F(1, 33*k**33)
    x, y = arc(5), arc(239)
    assert PI < 16*x[0]-4*y[1] < 16*x[1]-4*y[0] < PI+F(1, 10**20)
    assert (F(1, 10**20)+F(22, 7)**41/factorial(41))*H < F(1, 2)


@lru_cache(maxsize=None)
def root(phase):
    t = 2*PI*(phase if phase <= F(1, 2) else phase-1)
    a, b = t.numerator, t.denominator
    scale = factorial(40)*b**40
    values = [0, 0]
    for i in range(41):
        values[i % 2] += (-1)**(i//2)*a**i*b**(40-i)*(factorial(40)//factorial(i))
    return tuple((H*v+scale//2)//scale for v in values)  # radius 1 in each coordinate


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, y*u+x*v


def square(a):
    return a[0]**2+a[1]**2


def turns(points):
    n = len(points)
    assert all(max(abs(x), abs(y)) > r for x, y, r in points)
    edges = list(zip(points, points[1:]+points[:1]))
    singular = sum(not (r or s or x*v-y*u) and x*u+y*v < 0
                   for (x, y, r), (u, v, s) in edges)
    if singular:
        return "", singular
    for m in range(1, n+2):
        if any(abs(m*y-x) <= (m+1)*r for x, y, r in points):
            continue
        value = 0
        for (x, y, r), (u, v, s) in edges:
            first, last = m*y > x, m*v > u
            if first == last:
                continue
            determinant = x*v-y*u
            error = r*(abs(u)+abs(v))+s*(abs(x)+abs(y))+2*r*s
            if abs(determinant) <= error:
                break
            if (determinant > 0) == last:
                value += 1 if last else -1
        else:
            return value, 0
    return "?", -1


def gaussian(points):
    n = len(points)
    powers = list(map(square, points))
    assert min(powers) > 0
    lags = []
    unit = [root(F(k, n)) for k in range(n)]
    bound = sum(abs(x)+abs(y) for x, y in points)
    for k in range(n):
        xx = yy = real = imag = 0
        for j, (x, y) in enumerate(points):
            u, v = points[(j+k) % n]
            xx += x*u+y*v
            yy += x*v-y*u
            a, b = mul((x, y), unit[(-j*k) % n])
            real += a
            imag += b
        assert max(abs(real), abs(imag)) > bound
        lags.append((xx, yy))
    return powers, lags


def divide(numerator, divisor):
    rest = list(numerator)
    q = [0]*(len(rest)-len(divisor)+1)
    assert divisor[-1] == 1
    for i in reversed(range(len(q))):
        q[i] = rest[i+len(divisor)-1]
        for j, c in enumerate(divisor):
            rest[i+j] -= q[i]*c
    return q, rest


@lru_cache(maxsize=None)
def cyclotomic(n):
    p = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d == 0:
            p, rest = divide(p, cyclotomic(d))
            assert not any(rest)
    return p


def polygon(n, sign):
    # Exponents in a primitive nth root, reduced modulo n.
    originals, shifted = [], []
    for j in range(n):
        coeff = [0]*n
        coeff[0] = 2*n*(j == 0)
        for s in (-1, 1):
            coeff[(s*j) % n] += n**3
            coeff[s] -= n**3
            coeff[(2*s*j) % n] += s*sign*n-2
            coeff[2*s] += 2
        originals.append(coeff)
        shifted.append(coeff[-j:]+coeff[:-j])
    return originals, shifted


def evaluate(coeff):
    x = y = 0
    for i, value in enumerate(coeff):
        a, b = root(F(i, len(coeff)))
        x += a*value
        y += b*value
    return x, y, sum(map(abs, coeff))


def spectra(data, sign):
    n = len(data)
    for k in range(n):
        target = [0]*n
        j = (k-1) % n
        if j == 0:
            target[0] = 2
            for s in (-1, 1):
                target[s] -= n**3
                target[2*s] += 2
        elif j in (2, n-2):
            target[0] = sign*n*(1 if j == 2 else -1)
        else:
            target[0] = 2+n**3*(j in (1, n-1))
        x, y, radius = evaluate(target)
        assert max(abs(x), abs(y)) > radius
        delta = [-n*v for v in target]
        for t, row in enumerate(data):
            for i, v in enumerate(row):
                delta[(i-k*t) % n] += v
        assert not any(divide(delta, cyclotomic(n))[1])


def site_power(row):
    n = len(row)
    return [sum(c*row[(j+k) % n] for j, c in enumerate(row)) for k in range(n)]


def four(f):
    (a, b), (c, d), (e, g), (h, j) = f
    even, odd, u, v = (a+e, b+g), (c+h, d+j), (a-e, b-g), (c-h, d-j)
    x, y = even
    # E ± O and F ∓ i G are twice the Fourier values.
    powers = tuple(square((x+s*odd[0], y+s*odd[1])) for s in (1, -1))
    powers += tuple(square((u[0]+s*v[1], u[1]-s*v[0])) for s in (1, -1))
    lengths = tuple(map(square, f))
    l = (lengths[0]-lengths[2], (powers[2]-powers[3])//4,
         lengths[1]-lengths[3], (powers[0]-powers[1])//4)
    abc = 2*(lengths[0]+lengths[2]), 2*(lengths[1]+lengths[3]), (powers[0]+powers[1])//2
    return lengths+powers, abc, l, tuple(map(square, (even, u, v, odd)))


def scan():
    alphabet = [(a, b) for a, b in product(range(-3, 4), repeat=2) if a or b]
    masks = defaultdict(int)
    positive = infinite = regular = free = connected = 0
    for triple in product(alphabet, repeat=3):
        points = ((1, 0),)+triple
        key, (a, b, c), l, modes = four(points)
        if min(key) == 0:
            continue
        positive += 1
        many = not any(l) and c in (a, b)
        constructed = (tuple(4*z for z in key[:4]) == (a, b, a, b)
                       and key[4:] in ((a, a, b, b), (b, b, a, a)))
        assert constructed == many
        infinite += many
        connected += many and modes.count(0) == 1
        w, lost = turns([(x, y, 0) for x, y in points])
        assert lost >= 0
        if lost:
            continue
        regular += 1
        if many:
            free += 1
            assert w == 0
        else:
            masks[key] |= 1 << abs(w)
    return positive, regular, infinite, free, connected, sum(x == 3 for x in masks.values())


def poly_mul(a, b):
    result = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            result[i+j] += x*y
    return result


def polynomial(points):
    _, (a, b, c), l, radii = four(points)
    v = [[0, 1], [a, -1], [b-c, 1], [c, -1]]
    values = []
    for j in range(4):
        p = poly_mul(v[j], v[(j+1) % 4])
        p[0] -= l[j]**2
        powers = [[1]]
        for _ in range(4):
            powers.append(poly_mul(p, powers[-1]))
        values.append(powers)
    h = {(0, 0, 0, 0): 1}
    for signs in product((-1, 1), repeat=3):
        factors = (1, *signs)
        new = defaultdict(int)
        for exp in product((0, 1), repeat=4):
            if sum(exp) % 2:
                continue
            k = (-1)**(sum(exp)//2)*prod(factors[i] if s else l[i] for i, s in enumerate(exp))
            if k:
                for old, y in h.items():
                    new[tuple(i+j for i, j in zip(old, exp))] += y*k
        h = new
    result = [0]*33
    for exp, k in h.items():
        if k:
            assert not any(z % 2 for z in exp)
            term = [k]
            for powers, z in zip(values, exp):
                term = poly_mul(term, powers[z//2])
            for i, x in enumerate(term):
                result[i] += x
    assert result[-1] == 1 and not sum(z*radii[0]**i for i, z in enumerate(result))
    return result


def save(name, labels, rows):
    with (HERE/(name+".csv")).open("w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(labels.split())
        writer.writerows(rows)


def run():
    measure_pi()
    cases, controls = [], []

    def row(kind, n, d, label, scale, points, target):
        actual = turns(points)
        cases.append((kind, n, d, label, scale, *actual, int(actual == target)))

    def control(name, values, passed):
        controls.append((name, " ".join(map(str, values)), int(passed)))

    small = []
    for n in (3, 4):
        reference = None
        for s in (1, -1):
            if n == 3:
                z = 24, 7*s
                data = [(3750, 0), mul((-3, 4), mul(z, z)), (-288*24, -288*7*s)]
                scale = 25
            else:
                data = [(1, s), (4, 2), (-1, s), (0, -2)]
                small.append(data)
                scale = 1
            result = gaussian(data)
            assert reference is None or result == reference
            reference = result
            row("small", n, 0, s, scale, [(x, y, 0) for x, y in data], (int(s > 0), 0))

    for n in range(6, 61):
        for d in range(3, n//2+1):
            h = n//d
            if n != d*h:
                continue
            reference = None
            targets = [(0, 0), (1, 0), (0, 0), (h-1, 0),
                       ("", h-1), ("", 1), ("", 1), ("", h-1)]
            altered = []
            for j, z in enumerate(PHASES):
                data = []
                for q in range(h):
                    data.append((5, 0))
                    direction = mul(z, (h-1 if q == 0 else -1, 0))
                    data.extend([mul(direction, (d, 0))]+[direction]*(d-3)+[mul(direction, (0, 1))])
                result = gaussian(data)
                assert reference is None or result == reference
                reference = result
                row("block", n, d, j, 5, [(x, y, 0) for x, y in data], targets[j])
                if j in (4, 6):
                    total = tuple(map(sum, zip(*data)))
                    shift = mul(z, (2*d-3, 1))
                    altered.append(square(tuple(a+b for a, b in zip(total, shift))))
            control("changed", [n, d, *altered], altered[0] != altered[1])

    for n in range(5, 41):
        reference = None
        raw = []
        for s in (1, -1):
            before, after = polygon(n, s)
            spectra(after, s)
            powers = [site_power(poly) for poly in after]
            assert reference is None or powers == reference
            reference = powers
            w, singular = turns(list(map(evaluate, before)))
            assert not singular
            raw.append(w)
            row("shift", n, 0, s, 2*n**3, list(map(evaluate, after)), (1+s, 0))
        control("before", [n, *raw], raw == [1, -1])

    counts = scan()
    control("grid", counts, min(counts) > 0)
    small.extend([[(1, 0), (0, 1), (1, 0), (0, -1)],
                  [(1, 0), (1, 1), (-1, 0), (-1, 1)],
                  [(1, 0), (2, 1), (-1, 2), (1, -3)]])
    for j, data in enumerate(small):
        control("poly"+str(j), polynomial(data), True)
    save("cases", "kind n d branch scale winding singular passed", cases)
    save("controls", "name values passed", controls)
    print("274 cases", len(cases), "grid", counts, "misses",
          [r for r in cases+controls if not r[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
