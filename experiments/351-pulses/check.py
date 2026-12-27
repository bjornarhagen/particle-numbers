"""Check 351 summaries, or rerun all cells with alternate verifier arithmetic."""
import argparse
import csv
from fractions import Fraction as F
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
Q, S, Y = 2**224, 2**116, 2**128
MASK = "000100100101001010010010010001000010001000010000100000000000000010000001"


def load(name, header):
    with (HERE/name).open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == header.split()
        table = [list(map(int, row)) for row in reader]
    assert all(len(row) == len(header.split()) for row in table)
    return table


def scaled_pi():
    lo = hi = F(0)
    for q in (2, 3):
        a = sum(F(4*(-1)**i, (2*i+1)*q**(2*i+1)) for i in range(160))
        lo += a
        hi += a+F(4, 321*q**321)
    k = math.floor(Q*lo)
    assert k+1 > Q*hi and 3*Q < k and 7*(k+1) < 22*Q
    return k


def cosine(t):
    # The argument t/Q underestimates the intended one by <2/Q.
    # Exact integer Horner evaluation of alternating partial sums.
    def partial(last):
        a, b = 1, 1
        for k in range(2*last, 0, -2):
            b *= k*(k-1)*Q*Q
            a = b-a*t*t
        return a*Q//b
    lo, hi = partial(55)-2, partial(56)+3
    assert lo <= hi
    return lo, hi


def integer(pair):
    a, b = pair
    value = (2*a*S+Q)//(2*Q)
    assert a <= b and (2*value-1)*Q < 2*a*S and 2*b*S < (2*value+1)*Q
    return value


def scale(pair, numerator, denominator):
    a, b = pair
    assert numerator >= 0 and denominator > 0
    return a*numerator//denominator, -(-b*numerator//denominator)


def maps(p, pi):
    indices = range(p+1)
    table = [cosine(i*pi//p) for i in indices]

    def cos(k):
        return table[abs((p+k) % (2*p)-p)]

    def sin(k):
        return cos(p//2-k)

    def endpoint(j):
        return 2 if j == 0 or j == p else 1

    yield p
    for j in indices:
        a, b = cos(j)
        yield integer(scale((Q-b, Q-a), 1, 2))
    coeff = []
    for k in indices:
        row = [scale(cos((p-j)*k), 2, p*endpoint(k)*endpoint(j)) for j in indices]
        coeff.append(row)
        yield from map(integer, row)

    # Build D from dT_k(2s-1)/ds on each node times the coefficient map.
    columns = list(zip(*coeff))
    for i in indices:
        derivatives = [(0, 0)]
        for k in range(1, p+1):
            if i in (0, p):
                v = 2*k*k*Q*(1 if i == p or k % 2 else -1)
                derivatives.append((v, v))
            else:
                a, b = sin(k*(p-i))
                c, d = sin(p-i)
                assert 0 < c <= d
                vals = [2*k*Q*x for x in (a, b)]
                derivatives.append((min(x//y for x in vals for y in (c, d)),
                                    -min((-x)//y for x in vals for y in (c, d))))
        norm = 0
        for col in columns:
            lo = hi = 0
            for (a, b), (c, d) in zip(derivatives, col):
                vals = (a*c, a*d, b*c, b*d)
                lo += min(vals)
                hi += max(vals)
            pair = scale((lo, hi), 1, 2*p*p*Q)
            norm += max(abs(pair[0]), abs(pair[1]))
            yield integer(pair)
        assert norm <= 2*Q


def velocity_coefficients(m, j):
    if j == -1:
        return [-3]+[0]*24
    slope = F(m, 4)
    center = F((j*m) % 4, 2)+slope
    if center > 1:
        center, slope = 2-center, -slope
    # Repeated multiplication by center+slope*T_1.
    poly = [F(6)]
    for c in (-15, 10, 0, 0, 0):
        out = [F(c)]+[F(0)]*len(poly)
        for k, x in enumerate(poly):
            out[k] += center*x
            out[k+1] += slope*x/2
            out[abs(k-1)] += slope*x/2
        poly = out
    result = [27*x for x in poly]
    result[0] -= 3
    return result + [0]*(49-len(result))


def inputs():
    f = HERE/"masks.csv"
    if not f.exists():
        f = HERE.parent/"160-binary"/"masks.csv"
    with f.open(newline="") as stream:
        saved = [row[2] for row in csv.reader(stream) if row[:2] == ["156", "72"]]
        assert saved == [MASK] and MASK.count("1") == 16
    pi = scaled_pi()
    data = [integer(scale((pi, pi+1), 1, 36*8)),
            integer(scale((pi*pi, (pi+1)**2), 1, 36*36*4*Q))]
    for p in (24, 48):
        data.extend(maps(p, pi))
    for m in (1, 2):
        for j in range(-1, 4):
            for v in velocity_coefficients(m, j):
                a, b = sorted((pi*v, (pi+1)*v))
                data.append(integer((math.floor(F(a, 36)), math.ceil(F(b, 36)))))
    return pi >> 104, data


def degree(j):
    return 48 if MASK[(j//4) % 72] == "1" else 24


def root_bound(num, den):
    assert num >= 0 and den > 0
    k = math.isqrt(num*Y*Y//den)
    k += (k*k*den < num*Y*Y)
    assert k*k*den >= num*Y*Y and (k == 0 or (k-1)**2*den < num*Y*Y)
    return k


def ceiling(bound, value):
    assert bound-1 < value <= bound


def ledger(m, rows, h, upper):
    assert len(rows) == 505
    need = []
    for n, row in enumerate(rows):
        assert row[:2] == [m, n] and min(row[2:]) >= 0
        assert row[2] == sum((degree(j)+1)*(degree(j-n)+1) for j in range(288))
        if n:
            assert row[7:10] == [0]*3
        e, t, u, a = row[3:7]
        r, f = row[10:12]
        ceiling(r-root_bound(u+2, S), F(121*(a+2**27)*Y, 98*S))
        ceiling(f, (F(4*(e+2**45), S)/h**2+F(t+2**39, S))*Y)
        assert r <= 6*Y
        need.append(F(24*r*r, Y*Y)+F(3, 8))
    assert rows[-1][13] == 0
    first = rows[0]
    a, b, c = first[7:10]
    ceiling(first[12], (F(b+c+2**41, S)/h + F((1+first[13])*(a+2**26), 4*S))*Y)
    for n in range(504):
        k = rows[n][13]
        assert k >= 6 and k >= rows[n+1][13]
        limit = max(need[n:])
        assert k*k+17 >= limit and (k == 6 or (k-1)**2+17 < limit)
        x = (17+k*k-2*k)*upper/(128*k)
        assert 0 < x < 1
        force = max(rows[n][11], rows[n+1][11])
        after = (rows[n][12]+upper*force/2)*(1+x)**4/(1-x)**4
        ceiling(rows[n+1][12], after)
    return all(r[12]*4096 < Y for r in rows)


def monomials():
    # T_k on [-1,1], in ordinary powers.
    polys = [[1], [0, 1]]
    for k in range(2, 97):
        n = [0]+[2*x for x in polys[-1]]
        for j, v in enumerate(polys[-2]):
            n[j] -= v
        polys.append(n)
    return polys


BASIS = monomials()


def powers(coeff):
    result = [0]*len(coeff)
    for a, p in zip(coeff, BASIS):
        for j, v in enumerate(p):
            result[j] += a*v
    return result


def squares(*arrays):
    n = len(arrays[0])
    total = [0]*(2*n-1)
    for a in arrays:
        for i, x in enumerate(a):
            total[2*i] += x*x
            for j in range(i):
                total[i+j] += 2*x*a[j]
    return total


def mean(poly):
    return sum(F(poly[j], j+1) for j in range(0, len(poly), 2))


def turn(points):
    # The positive vertical ray in these coordinates becomes the
    # positive real ray after rotating the polygon clockwise by pi/2.
    total = 0
    for (x, y), (u, v) in zip(points, points[1:]+points[:1]):
        assert x*v-y*u or x*u+y*v > 0
        if x <= 0 < u or u <= 0 < x:
            if (u*y-x*v)*(u-x) > 0:
                total += 1 if u < x else -1
    return total


def inside_disk(coeff, vertices):
    x, y = coeff[0][:2]
    width = 2**25+sum(abs(t[0])+abs(t[1]) for t in coeff[1:])
    assert width-2**25+abs(x)+abs(y) <= 6*S
    assert all((v-x)**2+(w-y)**2 <= width*width for v, w in vertices)
    return (width+5*(S//4096))**2 < x*x+y*y


def terminal(m, iterator, h):
    values, first, last = F(0), [], []
    disks = True
    for j in range(288):
        coeff = []
        for k in range(degree(j)+degree(j-504)+1):
            row = next(iterator)
            assert row[:3] == [m, j, k]
            coeff.append(row[3:9])
            if k:
                assert row[9:] == [0]*4
            else:
                first.append(row[9:11])
                last.append(row[11:13])
        disks &= inside_disk(coeff, [first[-1], last[-1]])
        u, v, ax, ay, bx, by = map(powers, zip(*coeff))
        g = squares(u, v)
        g[0] -= S*S
        values += 2*mean(squares(ax, ay, bx, by))/(S*h)**2 + mean(squares(g))/(2*S**4)
    assert first[1:]+first[:1] == last
    exact = values/288
    assert isinstance(exact, F)
    return root_bound(exact.numerator, exact.denominator), turn(first), disks


def energy_bound(j, y, h):
    r = F(j+6*y, Y) + F(2**39, S)/h + F(9*2**25, S)
    return math.ceil(F(88*Y, 7)*r*r)


def controls(rows, h, upper):
    square = [(0, 1), (-1, 0), (0, -1), (1, 0)]
    assert turn(square) == 1 and turn(square[::-1]) == -1
    assert turn([(x, y+2) for x, y in square]) == 0
    assert not inside_disk([(0, 0)], [(0, 0)])
    bad = [list(r) for r in rows]
    bad[0][3] += S
    for try_bad in (lambda: turn([(1, 1), (-1, -1), (-1, 1)]),
                    lambda: inside_disk([(S, 0)], [(0, S)]),
                    lambda: ledger(1, bad, h, upper)):
        try:
            try_bad()
        except AssertionError:
            pass
        else:
            raise AssertionError("bad evidence accepted")
    assert energy_bound(Y, 0, h)*1000 >= 939*Y


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true",
                        help="Also regenerate and verify every cell from a scratch build")
    args = parser.parse_args()
    pi, setup = inputs()
    sys.dont_write_bytecode = True
    import pulses
    assert pulses.calibrate() == (pi, setup)
    h, upper = F(pi, 36*2**120), F(pi+1, 36*2**120)
    layers = load("layers.csv", "m n nodes E cubic U H B0 B1 B2 radius128 F128 Y128 mass4")
    endpoint = load("endpoint.csv", "m j k P_re P_im A_re A_im B_re B_im left_re left_im right_re right_im")
    dec = load("decisions.csv", "m sqrtJ128 energy128 Y128 winding")
    assert len(layers) == 1010 and len(dec) == 2
    controls(layers[:505], h, upper)
    if args.replay:
        fresh, terminals = pulses.certified_stream(setup, reverse=True)
        assert fresh == [row[:10] for row in layers] and terminals == endpoint
    points = iter(endpoint)
    misses = []
    for m in (1, 2):
        rows = layers[(m-1)*505:m*505]
        ok = ledger(m, rows, h, upper)
        y = rows[-1][12]
        root, w, disks = terminal(m, points, h)
        energy = energy_bound(root, y, h)
        assert dec[m-1] == [m, root, energy, y, w]
        protected = ok and disks and 1000*energy < 939*Y
        tests = (("turn", disks and w == (0, -1)[m-1]),
                 ("barrier", 1000*energy < 939*Y),
                 ("error", y*40000 < Y),
                 ("energy", 10*energy < Y*(1, 8)[m-1]),
                 ("tight", y*100000000 < Y))
        misses.extend((m, test) for test, hit in tests if not (ok and hit))
        if args.details:
            print(m, "peak radius", max(r[10] for r in rows)/Y,
                  "peak defect", max(r[11] for r in rows)/Y,
                  "root J", root/Y, "Y", y/Y, "energy", energy/Y,
                  "polygon", w, "protected", protected)
    assert next(points, None) is None
    print("351", "full replay" if args.replay else "conditional on raw layer maxima, joins and traces",
          "checked", len(layers), "layers and", len(endpoint), "trace coefficients. Misses", misses)


if __name__ == "__main__":
    main()
