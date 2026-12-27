"""Challenge every-time winding ambiguities using exact cyclotomic tests."""
import csv
from functools import cache
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent


def divide(p, m):
    p = p[:]
    q = [0]*(len(p)-len(m)+1)
    assert m[-1] == 1
    for j in reversed(range(len(q))):
        q[j] = p[j+len(m)-1]
        for k, t in enumerate(m):
            p[j+k] -= q[j]*t
    assert not any(p[len(m)-1:])
    return q, p[:len(m)-1]


@cache
def cyclotomic(n):
    p = [-1]+[0]*(n-1)+[1]
    for d in range(1, n):
        if n % d == 0:
            p, r = divide(p, cyclotomic(d))
            assert not any(r)
    return p


def multiple(p, q, n):
    _, a = divide(p, cyclotomic(n))
    _, b = divide(q, cyclotomic(n))
    assert any(b)
    ratio = next(x//y for x, y in zip(a, b) if y)
    return all(x == ratio*y for x, y in zip(a, b))


def times_x(p):
    return [p[j-1]+p[(j+1) % len(p)] for j in range(len(p))]


def branches():
    for n in range(5, 25):
        if n == 6:
            continue
        unit = [1]+[0]*(n-1)
        q2 = [2*x+y for x, y in zip(unit, times_x(unit))]
        for test, d in product((1, 2, 3), repeat=2):
            a = b = 0
            for h in range(1, n):
                q = [0]*n
                for j in range(h):
                    for k in range(h):
                        q[(j-k) % n] += d
                a |= int(multiple(q, unit, n)) << h
                if test == 1:
                    singular = multiple(q, q2, n)
                elif test == 2:
                    singular = multiple(times_x(q), [2*x for x in unit], n)
                else:
                    singular = multiple(times_x(q), unit, n)
                b |= int(singular) << h
            # A tangent at mode k can move at a harmonic for which
            # the derivative at l is nonzero, and conversely.
            hu = 1 if b & 2 == 0 else 2
            hv = 1 if a & 2 == 0 else 2
            ok = not (a & b or b & (1 << hu) or a & (1 << hv))
            if test == 1:
                ok &= bool((a & 2) and (b & 4))
            yield n, test, d, a, b, hu, hv, int(ok)


def rotate(x, k):
    r, s = x
    return [(r, s), (-s, r), (-r, -s), (s, -r)][k % 4]


def dft4(x, direction):
    y = []
    for k in range(4):
        terms = [rotate(a, direction*j*k) for j, a in enumerate(x)]
        y.append(tuple(map(sum, zip(*terms))))
    return y


def winding(x):
    total = 0
    for k, (a, b) in enumerate(x):
        u, v = x[k-1]
        before = 3*v-u
        after = 3*b-a
        assert before*after
        if before*after < 0:
            area = u*b-v*a
            assert area
            if after*area > 0:
                total += 1 if after > 0 else -1
    return total


def four(p, q):
    assert p % 3 == q % 3 == 0
    alpha, beta = p//3, q//3
    z = [alpha, beta, -alpha, -beta]
    probabilities = []
    values = []
    expected = [0, 1]
    for bit in (0, 1):
        one = (5, 0)
        if alpha % 2 == beta % 2:
            w = (-3, 4) if bit else one
            x = [one, w, (0, 5), rotate(w, 1)]
        else:
            c = -4 if bit else 4
            x = [one, one, (c, 3), (c, -3)]
            if alpha % 2:
                x = [rotate(v, j) for j, v in enumerate(x)]
                expected = [1, 0]
        assert all(a*a+b*b == 25 for a, b in x)
        modes = dft4(x, -1)
        out = dft4([rotate(v, h) for v, h in zip(modes, z)], 1)
        data = [a*a+b*b for a, b in out]
        assert sum(data) == 1600
        probabilities.append(data)
        values.extend([winding(x), sum(v != (0, 0) for v in modes)])
    ok = (probabilities[0] == probabilities[1] and values[::2] == expected
          and min(values[1::2]) >= 3)
    return values+probabilities[0], ok


def short_support(x):
    # Coefficients in 1,√3 of twice the unnormalized Fourier amplitudes.
    n = len(x)
    occupied = 0
    for k in range(n):
        a = b = c = d = 0
        for j, (v, w) in enumerate(x):
            angle = -k*j*(6//n) % 6
            real = [2, 1, -1, -2, -1, 1][angle]
            imag = [0, 1, 1, 0, -1, -1][angle]
            a += real*v
            b -= imag*w
            c += real*w
            d += imag*v
        if any((a, b, c, d)):
            occupied |= 1 << k
    return occupied


def controls():
    for n in (3, 4):
        for p, q in product(range(12), repeat=2):
            z = [0, p, q] if n == 3 else [p, q, -p, -q]
            masks = []
            for k in range(n):
                missing = sum(1 << h for h in range(1, n)
                              if (z[(k+h) % n]+z[k-h]-2*z[k]) % 12 == 0)
                masks.append(missing)
            shift = len({(z[k]-z[k-1]) % 12 for k in range(n)}) == 1
            fails = bool(masks[0] and masks[1] and masks[n-1])
            if n == 3:
                ok = (shift == fails == (p % 4 == 0 and q == 2*p % 12))
            else:
                ok = (fails == (p % 3 == q % 3 == 0)
                      and shift == (p % 6 == q % 6 == 0))
            yield "grid", n, p, q, masks+[int(shift)], ok
            if fails and n == 4:
                data, ok = four(p, q)
                yield "four", n, p, q, data, ok
            if shift and n == 3:
                pair = [[(5, 0), (5, 0), (0, 5)], [(5, 0), (-3, 4), (0, -5)]]
                values = []
                for x in pair:
                    assert all(a*a+b*b == 25 for a, b in x)
                    values += [winding(x), short_support(x), winding(x*2), short_support(x*2)]
                yield "repeat", 3, p, q, values, values == [0, 7, 0, 21, 1, 7, 2, 21]

    # π/3 pilot after modulation. Cosine squares are both 1/4,
    # so the Hadamard readings agree. Test the lost distinction.
    turns = []
    for level in (2, 4):
        angles = [0, 3, 6+level, 9-level]  # units π/6
        increments = [(a-angles[j-1]+6) % 12-6 for j, a in enumerate(angles)]
        assert min(increments) > -6 and sum(increments) % 12 == 0
        turns.append(sum(increments)//12)
    yield "pilot", 4, 0, 0, turns, turns == [1, -1]


def save(file, fields, data):
    rows = list(data)
    with (HERE/(file+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(rows)
    print("282", file, len(rows), "misses", [row for row in rows if not row[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("branches", "n test d first second hu hv passed", branches())
    save("controls", "kind n p q values passed",
         ((key, n, p, q, " ".join(map(str, data)), int(ok))
          for key, n, p, q, data, ok in controls()))
