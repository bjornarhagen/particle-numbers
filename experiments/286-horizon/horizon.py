"""286. Cover the singular phase cases with exact rank and winding controls."""
import csv
from functools import cache
from itertools import permutations, product
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def exponent_cases():
    for n in range(5, 151):
        h = n//2
        r = h if n % 2 else h-1 if n % 4 == 0 else h-2
        # Twist in turns. The boundaries below are in units of 1/(4n).
        cuts = sorted({(a*n-4*j) % (4*n) for j in range(n) for a in (1, 3)})
        signatures = set()
        triples = []
        for left, right in zip(cuts, cuts[1:]+[cuts[0]+4*n]):
            angles = [(left+right+8*j) % (8*n) for j in range(n)]
            assert all(t not in (2*n, 6*n) for t in angles)
            signs = tuple(t < 2*n or t > 6*n for t in angles)
            assert sum(signs) in (h, n-h)
            signatures.add(signs)
            if n % 2 == 0:
                assert all(signs[j] != signs[j+h] for j in range(h))
            triples.append(sum(signs[j-1] == signs[j] == signs[(j+1) % n]
                               for j in range(n)))
        ok = gcd(r, n) == 1 and n < 4*r <= 2*n
        if n == 6:
            assert not ok
            ok = not any(n < 4*k < 3*n and gcd(k, n) == 1 for k in range(n))
        ok &= min(triples) > 0 and len(signatures) == len(cuts)
        yield n, r, len(signatures), min(triples), max(triples), int(ok)


def parity(seq):
    return 1-2*(sum(b > a for j, b in enumerate(seq) for a in seq[j+1:]) % 2)


def small_cases():
    for n in (3, 5):
        known = {}
        for shift in range(n):
            for flip in range(-1, n if n == 5 else 0):
                exponents = tuple((2*j*shift+n*((j == flip)-(flip == 0))) % (2*n)
                                  for j in range(n))
                assert exponents not in known
                known[exponents] = flip
        for mask in range(1 if n == 3 else 32):
            steps = [1+((mask >> j) & 1) for j in range(n)]
            constraints = [[2*(k == j)-(k == (j+s) % n)-(k == (j-s) % n)
                            for k in range(1, n)] for j, s in enumerate(steps)]
            minors = []
            for skip in range(n):
                rows = constraints[:skip]+constraints[skip+1:]
                det = 0
                for perm in permutations(range(n-1)):
                    weight = parity(perm)
                    for k, v in enumerate(perm):
                        weight *= rows[k][v]
                    det += weight
                minors.append(abs(det))
            den = min(v for v in minors if v)
            # An invertible integer block constrains all phases to
            # fractions whose denominators divide its determinant.
            counts = [0]*(n+1)
            passed = True
            for tail in product(range(den), repeat=n-1):
                x = (0,)+tail
                if any((2*x[j]-x[(j+h) % n]-x[j-h]) % den
                       for j, h in enumerate(steps)):
                    continue
                key = tuple(2*n*u//den for u in x)
                if any((2*n*u) % den for u in x) or key not in known:
                    passed = False
                else:
                    counts[known[key]+1] += 1
            yield "choices", n, mask, 0, counts, passed and counts[0] == n


# Exact integers in the primitive 24th root, with ζ⁸=ζ⁴−1.
ZERO = (0,)*8
ONE = (1,)+ZERO[1:]


def total(terms):
    values = list(terms)
    return tuple(map(sum, zip(*values))) if values else ZERO


def scale(z, v):
    return tuple(v*a for a in z)


def mul(x, y):
    c = [0]*15
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                c[i+j] += a*b
    for i in range(14, 7, -1):
        c[i-4] += c[i]
        c[i-8] -= c[i]
    return tuple(c[:8])


@cache
def root(k):
    if k not in range(24):
        return root(k % 24)
    if k < 8:
        return tuple(int(k == j) for j in range(8))
    return mul(root(1), root(k-1))


def bar(z):
    return total(scale(root(-j), a) for j, a in enumerate(z) if a)


def det(A):
    s = []
    for perm in permutations(range(len(A))):
        value = scale(ONE, parity(perm))
        for j, k in enumerate(perm):
            value = mul(value, A[j][k])
        s.append(value)
    return total(s)


def matrix(z):
    # Return n times the circulant unitary, exponents in 24ths.
    n = len(z)
    return [[total(root(u+(24//n)*k*(j-l)) for k, u in enumerate(z))
             for l in range(n)] for j in range(n)]


def readings(U, x):
    # Unit site magnitudes, common n² removed later. Drop the
    # zeroth site and fix the zeroth phase for the Jacobian.
    n = len(x)
    powers, rows = [], []
    for j in range(n):
        weights = [mul(v, a) for v, a in zip(U[j], x)]
        out = total(weights)
        powers.append(mul(out, bar(out)))
        if j:
            columns = [mul(mul(bar(out), root(6)), z) for z in weights[1:]]
            rows.append([total([v, bar(v)]) for v in columns])
    assert total(powers) == scale(ONE, n**3)
    jac = det(rows)
    return powers, mul(jac, jac)


def compare(U, phases, expected):
    outputs = []
    ok = True
    for angles in phases:
        observed, size = readings(U, [root(a) for a in angles])
        outputs.append(observed)
        n = len(angles)
        num, den = expected
        ok &= scale(size, den) == scale(ONE, num*n**(4*(n-1)))
    return outputs[0] == outputs[1] and ok


def winding(angles, period=24):
    increments = [(a-angles[j-1]+period//2) % period-period//2 for j, a in enumerate(angles)]
    assert min(increments)*2 > -period
    assert sum(increments) % period == 0
    return sum(increments)//period


def five_cases():
    U = [[scale(ONE, 5*(j == k)-2) for j in range(5)] for k in range(5)]
    pair = [(0, 1, -1, 1, -1), (0, 1, -1, -1, 1)]
    ok = compare(U, [[8*h for h in x] for x in pair], (1008**2, 3125**2))
    for k in range(-2, 3):
        z = [int(j == k % 5) for j in range(5)]
        singular = sum(int(any((2*z[j]-z[(j+h) % 5]-z[j-h]) % 2 == 0 for h in (1, 2)))
                       for j in range(5))
        sign = -1 if k < 0 else 1
        turns = [winding([5*sign*h+3*k*j for j, h in enumerate(x)], 15) for x in pair]
        expected = [[1, 0], [-2, -1], [-1, 0]][abs(k)]
        yield "flip", 5, k, 0, [*turns, singular], (ok and singular == 5 and
                                                   turns == [v*sign for v in expected])


def four_case(p, q):
    ramp = p % 6 != 0
    U = matrix([2*p, 2*q, -2*p, -2*q])
    pair = []
    for c in [1, 11]:
        phases = [2+3+c, 2-3-c, -2+3-c, -2-3+c]
        assert all(a % 2 == 0 for a in phases)
        pair.append([a//2+6*j*ramp for j, a in enumerate(phases)])
    turns = list(map(winding, pair))
    ok = turns == ([1, 0] if ramp else [0, 1])
    return turns, ok and compare(U, pair, (3, 64))


def six_shift(p, q):
    z = [p, q, q-p, -p, -q, p-q]
    u = ((p+q) % 12)//4
    valid = [(p-q-2*u+8*u*sign) % 6 != 0 for sign in [1, -1]]
    sign = 1 if valid[0] else -1
    pair = [[8*sign*(j % 3)+(beta if j < 3 else -beta)
             for j in range(6)] for beta in (1, 5)]
    turns = list(map(winding, pair))
    ok = any(valid) and turns == [2*sign, sign]
    U = matrix([2*j for j in z])
    return list(map(int, valid))+turns, ok and compare(U, pair, (81, 65536))


def six_odd(p, q):
    z = [p, q, q-p, -p, -q, p-q]
    E = matrix([2*v for v in z[::2]])
    O = [[total(root(2*z[k]+4*k*(r-l)) for k in (1, 3, 5)) for l in range(3)]
         for r in range(3)]
    for r, l in product(range(3), repeat=2):
        assert O[r][l] == scale(bar(E[l][r]), 1-2*((r+l) % 2))
    active = sum(1 << j for j in range(3)
                 if (z[(2*j+2) % 6]+z[2*j-2]-2*z[2*j]) % 12)
    coeffs = []
    for h in (1, 2):
        cols = [[scale(mul(bar(O[r][0]), E[r][h]), -1),
                 mul(bar(E[r][0]), O[r][1]), mul(bar(E[r][0]), O[r][2])]
                for r in range(3)]
        coeffs.append(int(det(cols) != ZERO))
    full = int(all(row[0] != ZERO for row in E))
    valid = (active and full and any(coeffs)) if p or q else not (active or any(coeffs))
    return [active, full, *coeffs], valid


def grid_cases():
    for n in (4, 6):
        for p, q in product(range(12), repeat=2):
            z = [p, q, -p, -q] if n == 4 else [p, q, q-p, -p, -q, p-q]
            masks = [sum(1 << h for h in range(1, n)
                         if (z[(k+h) % n]+z[k-h]-2*z[k]) % 12 == 0)
                     for k in range(n)]
            usable = range(n//2)
            fail = all(masks[k] for k in usable)
            roots4, roots3 = p % 3 == q % 3 == 0, p % 4 == q % 4 == 0
            ok = fail == (roots4 or (n == 6 and roots3))
            scaled = set()
            if fail:
                if n == 4:
                    if p % 6 == q % 6:
                        scaled = {1, 2, 3} if p % 6 == 0 else {2}
                    else:
                        values, test = four_case(p, q)
                        yield "mixed", n, p, q, values, test
                elif p == q == 0:
                    scaled = set(range(1, 6))
                    values, test = six_odd(p, q)
                    yield "odd", n, p, q, values, test
                elif roots3:
                    if (p+q) % 12 == 0:
                        scaled = {2, 4}
                    else:
                        values, test = six_shift(p, q)
                        yield "shift", n, p, q, values, test
                elif p % 6 == q % 6 == 0:
                    scaled = {3}
                else:
                    values, test = six_odd(p, q)
                    yield "odd", n, p, q, values, test
            keep = sum(1 << h for h in scaled)
            ready = sum(1 << k for k in usable if masks[k] == keep)
            if scaled:
                for h in scaled:
                    ok &= len({(z[(k+h) % n]-z[k]) % 12 for k in range(n)}) == 1
                # At every scaled harmonic the second difference is
                # a nonzero multiple of (A,B[,B−A]) respectively.
                forms = [(1, 0), (0, 1), (-1, 1)][:n//2]
                ok &= ready.bit_count() >= 2
                for k in usable:
                    for h in scaled:
                        for j in range(2):
                            f = [u[j] for u in forms]
                            f += [-v for v in f]
                            factor = {4: [0, 2, 4, 2], 6: [0, 1, 3, 4, 3, 1]}[n][h]
                            ok &= (f[(k+h) % n]+f[k-h]-2*f[k]) == -factor*f[k]
            yield "grid", n, p, q, [*masks, keep, ready], ok


def save(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)
    print("286", name, len(rows), "misses", [row for row in rows if not row[-1]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("conjugates", "n r patterns least most passed", list(exponent_cases()))
    tests = [*small_cases(), *five_cases(), *grid_cases()]
    save("controls", "kind n p q values passed",
         [(kind, n, p, q, " ".join(map(str, values)), int(bool(ok)))
          for kind, n, p, q, values, ok in tests])
