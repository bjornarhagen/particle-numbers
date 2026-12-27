"""Independently verify the spectra, turns and four-site polynomial."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import factorial, prod
from pathlib import Path


BASE = Path(__file__).resolve().parent
PI = R(314159265358979323846, 10**20)
H = 1 << 48


def check_constants():
    # Applying x -> 2x/(1-x²) twice to the tangent 1/5,
    # then subtracting the angle of tangent 1/239, gives tangent 1.
    x = R(1, 5)
    for _ in range(2):
        x = 2*x/(1-x*x)
    assert x-R(1, 239) == 1+x/239

    def atan(d, count):
        value = R(0)
        for k in reversed(range(count)):
            value = R(1, d*(2*k+1))-value/d**2
        return value

    low = 16*atan(5, 16)-4*atan(239, 17)
    high = 16*atan(5, 17)-4*atan(239, 16)
    assert PI < low < high < PI+R(1, 10**20)
    assert PI+R(1, 10**20) < R(22, 7)
    assert R(22, 7)**41/factorial(41)+R(1, 10**20) < R(1, 2*H)


@lru_cache(maxsize=None)
def unit(n, j):
    value = (PI+R(1, 2*10**20))*R(2*(j if j*2 <= n else j-n), n)
    a, b = value.numerator, value.denominator
    # Descending, simultaneous sine and cosine Taylor polynomials.
    x, y, den = 1, 0, 1
    for k in range(40, 0, -1):
        den *= k*b
        x, y = den-a*y, a*x
    return round(R(x*H, den)), round(R(y*H, den))


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def conj(a):
    return a[0], -a[1]


def times(a, b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def weight(a):
    return a[0]*a[0]+a[1]*a[1]


def winding(points):
    # Test the opposite half of each candidate line. Downward on
    # the negative ray contributes +1, upward contributes -1.
    assert all(abs(x) > r or abs(y) > r for x, y, r in points)
    singular = sum(not (r or s) and x*v == u*y and x*u+y*v < 0
                   for (x, y, r), (u, v, s) in zip(points, points[-1:]+points[:-1]))
    if singular:
        return "", singular
    for d in reversed(range(1, len(points)+2)):
        signs = []
        for x, y, r in points:
            value = d*y-x
            if abs(value) <= (1+d)*r:
                break
            signs.append(1 if value > 0 else -1)
        if len(signs) < len(points):
            continue
        answer = 0
        for j, sign in enumerate(signs):
            if sign == signs[j-1]:
                continue
            x, y, r = points[j-1]
            z, w, s = points[j]
            u = [(x+a*r)*(w+b*s) for a, b in product((-1, 1), repeat=2)]
            v = [(y+a*r)*(z+b*s) for a, b in product((-1, 1), repeat=2)]
            if min(u) > max(v):
                answer += sign < 0
            elif max(u) < min(v):
                answer -= sign > 0
            else:
                break
        else:
            return answer, 0
    return "?", -1


def check_gaussian(x):
    n = len(x)
    assert min(map(weight, x)) > 0
    auto = [(0, 0)]*n
    for j, p in enumerate(x):
        for k, q in enumerate(x):
            auto[k-j] = plus(auto[k-j], times(q, conj(p)))
    radius = sum(abs(a)+abs(b) for a, b in auto)
    for k in range(n):
        power = sum(times(c, unit(n, -k*j % n))[0] for j, c in enumerate(auto))
        assert power > radius
    return tuple(map(weight, x)), tuple(auto)


def family(n, d, index, altered=False):
    h = n//d
    z = (3, 4) if index < 4 else (5, 0)
    if index in (1, 5):
        z = (-3, 4) if index == 1 else (0, 5)
    elif index in (2, 6):
        z = -z[0], -z[1]
    elif index in (3, 7):
        z = (3, -4) if index == 3 else (0, -5)
    ring = []
    for j in range(n):
        q, r = divmod(j, d)
        if not r:
            ring.append((5, 0))
        else:
            alpha = h-1+int(altered) if not q else -1
            if r == d-1:
                ring.append((-alpha*z[1], alpha*z[0]))
            else:
                a = d*alpha if r == 1 else alpha
                ring.append((z[0]*a, z[1]*a))
    return ring


@lru_cache(maxsize=None)
def mobius(n):
    return 1 if n == 1 else -sum(mobius(k) for k in range(1, n) if n % k == 0)


def zero(coeff):
    # Sum |P(z)|² over primitive nth roots. Inclusion and exclusion
    # gives a signed sum over the dth roots, evaluated by orthogonality.
    n = len(coeff)
    return sum(d*mobius(n//d)*sum(sum(coeff[r::d])**2 for r in range(d))
               for d in range(1, n+1) if n % d == 0) == 0


def wave(n, sign, moved):
    out = []
    for j in range(n):
        # Real f uses opposite pairs of exponents, ig their differences.
        row = {}
        k = j if moved else 0
        for offset, value in [(j, n**3), (1, -n**3), (2, 2), (0, n*int(j == 0))]:
            for direction in (1, -1):
                exponent = (k+direction*offset) % n
                row[exponent] = row.get(exponent, 0)+value
        for direction in (1, -1):
            exponent = (k+2*direction*j) % n
            row[exponent] = row.get(exponent, 0)+sign*direction*n-2
        out.append({i: v for i, v in row.items() if v})
    return out


def transform(row, n):
    real = imag = radius = 0
    for k, v in row.items():
        x, y = unit(n, k)
        real += x*v
        imag += y*v
        radius += abs(v)
    assert abs(real) > radius or abs(imag) > radius
    return real, imag, radius


def exact_pair(n, moved):
    states = [wave(n, s, moved) for s in (1, -1)]
    auto = [[0]*n for _ in range(n)]
    sites = [[0]*n for _ in range(n)]
    for sign, ring in zip((1, -1), states):
        for k in range(n):
            field = {}
            for j, coeff in enumerate(ring):
                for t, value in coeff.items():
                    r = (t-j*k) % n
                    field[r] = field.get(r, 0)+value
            transform(field, n)
        for j, row in enumerate(ring):
            for t, x in row.items():
                for k, other in enumerate(ring):
                    for u, y in other.items():
                        auto[k-j][u-t] += sign*x*y
                        if k == j:
                            sites[j][u-t] += sign*x*y
    assert all(zero(v) for v in auto+sites)
    return [winding([transform(v, n) for v in ring]) for ring in states]


def opposite(points):
    a, b, c, d = points
    e = plus(a, c)
    f = a[0]-c[0], a[1]-c[1]
    g = b[0]-d[0], b[1]-d[1]
    return e, f, g, plus(b, d)


def grid():
    options = [x for x in product(range(3, -4, -1), repeat=2) if weight(x)]
    size = valid = full = regular = three = 0
    winding_set = [set(), set()]
    for a, b, c in product(options, repeat=3):
        points = [(1, 0), a, b, c]
        r, s, t, u = map(weight, points)
        lag = plus(plus(a, times(conj(a), b)), plus(times(conj(b), c), conj(c)))
        second = 2*(b[0]+a[0]*c[0]+a[1]*c[1])
        total = r+s+t+u
        if total+second == 2*abs(lag[0]) or total-second == 2*abs(lag[1]):
            continue
        size += 1
        e, f, g, o = opposite(points)
        A, B, C = weight(e)+weight(f), weight(g)+weight(o), weight(e)+weight(o)
        links = (times(conj(e), f)[0], times(conj(f), g)[1],
                 times(conj(g), o)[0], times(conj(o), e)[0])
        many = not any(links) and C in (A, B)
        # In an opposite pair x₂=±x₀, x₃=∓x₁, giving exactly
        # zero lag one and real lag two equal to ±2(r-s).
        assert many == (t == r and u == s and lag == (0, 0) and abs(second) == 2*abs(r-s))
        full += many
        three += many and 3 == sum(bool(weight(z)) for z in (e, f, g, o))
        if any(times(conj(x), y)[1] == 0 and times(conj(x), y)[0] < 0
               for x, y in zip(points, points[1:]+points[:1])):
            continue
        regular += 1
        w, missing = winding([(x, y, 0) for x, y in points])
        assert not missing and w in (-1, 0, 1)
        if many:
            assert w == 0
            valid += 1
        else:
            winding_set[abs(w)].add((s, t, u, lag, second))
    return size, regular, full, valid, three, len(winding_set[0] & winding_set[1])


def evaluate_polynomial(points, x):
    e, f, g, o = opposite(points)
    lengths = [weight(z) for z in (e, f, g, o)]
    links = [times(conj(e), f)[0], times(conj(f), g)[1],
             times(conj(g), o)[0], times(conj(o), e)[0]]
    shifted = [l+(-1)**j*(x-lengths[0]) for j, l in enumerate(lengths)]
    squares = [shifted[j]*shifted[(j+1) % 4]-links[j]**2 for j in range(4)]

    # Multiply by the conjugate in each of three formal square roots.
    # Mask j represents the product of the selected roots.
    masks = {i: (-1)**(i.bit_count()//2)*prod(
        v for k, v in enumerate(links) if not (1 << k) & i)
        for i in range(16) if i.bit_count() % 2 == 0}
    for index in (1, 2, 3):
        out = {}
        for left, p in masks.items():
            for right, q in masks.items():
                value = p*(-q if right & (1 << index) else q)
                repeat = left & right
                while repeat:
                    low = repeat & -repeat
                    value *= squares[low.bit_length()-1]
                    repeat ^= low
                out[left ^ right] = out.get(left ^ right, 0)+value
        masks = {i: v for i, v in out.items() if v}
    assert not any(masks)
    return masks.get(0, 0)


def read(name, header):
    with (BASE/(name+".csv")).open(newline="") as file:
        rows = csv.reader(file)
        assert next(rows) == header.split()
        yield from rows


def verify(details):
    check_constants()
    cases = read("cases", "kind n d branch scale winding singular passed")
    controls = read("controls", "name values passed")
    missed = []
    total = 0

    def match(kind, n, d, branch, scale, result, predicted):
        nonlocal total
        total += 1
        row = next(cases)
        expected = [kind, n, d, branch, scale, *result, int(predicted == result)]
        assert row == list(map(str, expected)), (expected, row)
        if result != predicted:
            missed.append((kind, n, d, branch))

    def control(name, values, ok):
        tag, numbers, success = next(controls)
        assert name == tag and list(map(int, numbers.split())) == list(values)
        assert int(success) == int(ok)
        if not ok:
            missed.append(name)

    def compare(kind, n, d, rows, targets, scale):
        baseline = None
        for j, data in enumerate(rows):
            result = check_gaussian(data)
            assert baseline is None or result == baseline
            baseline = result
            turns = winding([(x, y, 0) for x, y in data])
            label = 1-2*j if n <= 4 else j
            match(kind, n, d, label, scale, turns, targets[j])

    triples, fours = [], []
    for sign in (1, -1):
        angle = 24, sign*7
        triples.append([(3750, 0), times(times(angle, (-3, 4)), angle),
                        times(angle, (-288, 0))])
        fours.append([(1, sign), (4, 2), (-1, sign), (0, -2)])
    compare("small", 3, 0, triples, [(1, 0), (0, 0)], 25)
    compare("small", 4, 0, fours, [(1, 0), (0, 0)], 1)
    for n in range(6, 61):
        for h in range(n//3, 1, -1):
            if n % h:
                continue
            d = n//h
            altered = []
            for j in (4, 6):
                variant = family(n, d, j, True)
                altered.append(weight(tuple(map(sum, zip(*variant)))))
            control("changed", (n, d, *altered), altered[0] != altered[1])
            rows = [family(n, d, j) for j in range(8)]
            expected = [(w, 0) for w in [0, 1, 0, h-1]]
            expected.extend(("", v) for v in [h-1, 1, 1, h-1])
            compare("block", n, d, rows, expected, 5)

    for n in range(5, 41):
        original = exact_pair(n, False)
        assert all(not lost for _, lost in original)
        control("before", [n, *(w for w, _ in original)], original == [(1, 0), (-1, 0)])
        for sign, output in zip((1, -1), exact_pair(n, True)):
            match("shift", n, 0, sign, 2*n**3, output, (1+sign, 0))
    counts = grid()
    control("grid", counts, min(counts) > 0)
    fours += [[(1, 0), (0, 1), (1, 0), (0, -1)],
              [(1, 0), (1, 1), (-1, 0), (-1, 1)],
              [(1, 0), (2, 1), (-1, 2), (1, -3)]]
    for j, points in enumerate(fours):
        label, values, passed = next(controls)
        coeff = list(map(int, values.split()))
        assert len(coeff) == 33 and coeff[32] == 1
        assert label == "poly"+str(j) and passed == "1"
        # Degree at most 32. Compare at all 33 interpolation nodes.
        for k in range(33):
            value = sum(v*k**m for m, v in enumerate(coeff))
            assert value == evaluate_polynomial(points, k)
        assert evaluate_polynomial(points, weight(opposite(points)[0])) == 0
    assert next(cases, None) is None and next(controls, None) is None
    if details:
        print("274 grid", counts)
    print("274 checked", total, "cases, misses", missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true", help="always performed")
    verify(parser.parse_args().details)
