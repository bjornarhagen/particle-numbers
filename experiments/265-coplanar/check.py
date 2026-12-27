"""Rebuild the contrasts and audit the finite searches by rational identities."""
import argparse
import csv
from fractions import Fraction as R
from itertools import combinations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent


def table(name, header):
    with (HERE/(name+".csv")).open(newline="") as f:
        it = csv.reader(f)
        assert next(it) == header.split()
        yield from it


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum((-1)**j*v*determinant([r[:j]+r[j+1:] for r in matrix[1:]])
               for j, v in enumerate(matrix[0]) if v)


def wedge(a, b):
    return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]


def block(S, C):
    u, v, r = S[-1]
    return [row+extra for row, extra in zip(S, C)]+[
        [x for x, y in C]+[-2*r-2*u, -2*v],
        [y for x, y in C]+[-2*v, -2*r+2*u]]


def check_sectors(S, C, roots):
    # Match the polynomial for m=0 and both signed differences.
    # The trace relation supplies the other two sums.
    (a, b, c), (_, d, e), (_, _, r) = S
    assert a+d == r
    quartic = [2*a+d+2*c, 4*(b+e), 6*d, 4*(e-b), 2*a+d-2*c]
    (x, y), (z, w), (u, v) = C
    assert 3*u == -x-w and 3*v == y-z
    cubic = [z, w-2*x, -z-2*y, -w]
    for poly in (quartic, cubic):
        for root in roots:
            if root == "infinity":
                assert not poly[0]
            elif isinstance(root, tuple):
                # Check both signs of the given square root.
                t = root[0]
                assert not sum(x*t**(i//2) for i, x in enumerate(poly[::-1]) if not i % 2)
                assert not sum(x*t**(i//2) for i, x in enumerate(poly[::-1]) if i % 2)
            else:
                assert not sum(x*root**i for i, x in enumerate(poly[::-1]))


def in_plane(axes, excluded):
    total = sum(axes)
    pairs = sum(i*j for i, j in combinations(axes, 2))
    p = axes[0]*axes[1]*axes[2]
    ok = []
    for k in axes:
        value = 6*p-total*pairs+(total**2-pairs)*k-total*k*k
        if value:
            ok.append((k, value))
        else:
            excluded.append([*axes, k])
    k, r = ok[0]
    i, j = sorted(set(axes)-{k})
    even, odd = 2*k-i-j, (k-i)*j+(k-j)*i
    A = [1-i*j, -i-j, 1+i*j]
    B = [even-k*odd, -k*even-odd, even+k*odd]
    S = [[A[m]*B[n]+A[n]*B[m] for n in range(3)] for m in range(3)]
    C = [[0, 0] for _ in range(3)]
    L = block(S, C)
    check_sectors(S, C, axes)
    z = wedge(A, B)
    assert any(z) and not any(dot(row, z+[0, 0]) for row in L)
    assert L[3][3]*L[4][4] < L[3][4]**2
    t, u = 1+2*i*j, even+2*k*odd
    f, d, e = 2*even, -u-even*t, 2*t*u
    h = f-e
    assert 4*f == S[0][0]+2*S[0][2]+S[2][2]
    assert 4*d == S[0][0]-2*S[0][2]-3*S[2][2]
    assert h == L[4][4] and d*d-f*e == 4*r*r > 0
    for idx in range(5):
        tau = R(64-idx*idx, 64)
        angle = (64*f-16*d*idx+idx*idx*e)/64
        if angle != 0 and angle != h*tau:
            break
    assert angle != 0 and angle != h*tau
    prefix = [k, r, f, d, e, h, idx]
    for m in range(21):
        a = 1 << (2*m)
        b = a-h
        if b <= 0:
            continue
        # Determinant lemma for U plus the rank-one correction.
        det = -4*r*r+h*angle/(a*b)
        shift = (angle-h*tau)/2
        x, y = a*tau+shift, b*tau-shift
        assert x-y == angle
        if det < 0 and x > 0 and y > 0:
            assert -shift**2/(a*b) < 0
            return prefix+[m, det, x, y, -shift/a, shift/b]
    return prefix+[""]*6


def vert(axes):
    p = [R(1)]
    for t in axes:
        p = [a-t*b for a, b in zip(p+[0], [0]+p)]
    _, B, C, D = p
    x, y = -(D+B)/2, -(C+1)/2
    mixed = [[x, y], [R(1), -D], [(D-x)/3, (y-1)/3]]
    fields = []
    for u, v, w, t, q in (p+[R(0)], [R(0)]+p):
        a = (3*u+3*q-w)/12
        b = (v-t)/8
        c = (u-q)/4
        e = (v+t)/8
        s = [[a, b, c], [b, w/6, e], [c, e, a+w/6]]
        check_sectors(s, [[0, 0]]*3, axes)
        fields.append(s)
    check_sectors([[0]*3]*3, mixed, axes)
    zero = [[0, 0]]*3
    trace = sum(dot(r, r) for r in mixed)
    square = sum((i*l-j*k)**2 for (i, j), (k, l) in combinations(mixed, 2))
    z = wedge(*zip(*mixed))
    w = [[dot(row, z) for row in s] for s in fields]
    area = determinant([[dot(a, b) for a in w] for b in w])
    energy = sum(dot(row, row) for s in fields for row in block(s, zero))
    for i in range(21):
        gap = square*2**(2*i)-energy*trace
        if gap > 0:
            top = [[v*2**i for v in row] for row in mixed]
            left = determinant(block(fields[0], top))
            right = determinant(block([[-v for v in row] for row in fields[0]], top))
            assert left+right == 0
            return [area, i, gap, left]
    return [area, "", "", ""]


def intensities(data):
    # Each real entry is a coefficient times one of 1, sqrt(2),
    # sqrt(5), sqrt(10). Products use the two independent square roots.
    def parse(s):
        a, b = (s+"@1").split("@")[:2]
        return R(a), (1, 2, 5, 10).index(int(b))
    values = [[parse(s) for s in row.split()] for row in data]

    def inner(v, w, offset):
        out = [R(0)]*4
        for (a, i), (b, j) in zip(v[offset:offset+2], w[offset:offset+2]):
            out[i ^ j] += a*b*(1, 2, 5, 10)[i & j]
        return out
    return [[[inner(v, w, offset) for w in values] for v in values] for offset in (0, 2)]


def explicit(special):
    if special:
        data = ["0 0 1@5 0", "0 1@5 0 1", "-2/5@5 0 3/5@5 0",
                "0 1@10 0 1@2", "14/15@10 5/3 -2/5@10 5/3@5"]
        roots = [(R(2),), 0]
    else:
        data = ["-5/4 0 -3/4 0", "0 1 0 1@2", "1 0 1 0",
                "-2 1@2 -2 1", "0 1 0 1@2"]
        roots = [(R(1, 3),), "infinity"]
    x, y = intensities(data)
    L = []
    for i in range(5):
        line = []
        for j in range(5):
            item = [p-q for p, q in zip(x[i][j], y[i][j])]
            entry = item.pop(int(special and ((i < 3) != (j < 3))))
            assert not any(item)
            line.append(entry)
        L.append(line)
    S, C = [r[:3] for r in L[:3]], [r[3:] for r in L[:3]]
    assert block(S, C) == L
    check_sectors(S, C, roots)
    if special:
        assert determinant(S)
        assert L[1][1]*L[3][3] == 2*L[1][3]**2 and L[1][1] > 0
        assert L[0][0]*L[2][2] < L[0][2]**2
        det = determinant([[L[i][j] for j in (0, 2, 4)] for i in (0, 2, 4)])
        assert L[4][4] < 0 and 2*det-L[4][4]*(L[0][0]*L[2][2]-L[0][2]**2) > 0
        control = [[0, 1, 0], [1, 0, -R(1, 3)], [0, -R(1, 3), 0]]
        check_sectors(control, C, roots)
        z = wedge(*zip(*C))
        assert any(z) and not any(dot(row, z) for row in control)
    answer = []
    for gram in (x, y):
        assert all(not any(col[1:]) for row in gram[:3] for col in row[:3])
        minors = [gram[i][i][0]*gram[j][j][0]-gram[i][j][0]**2
                  for i, j in combinations(range(3), 2)]
        answer.append(2*minors[0]-sum(minors))
    return answer


def tilted(record):
    for index, (a, b, c) in enumerate([(1, 2, 3), (2, 3, 1), (1, 3, 2),
                                        (3, -1, 2), (0, 1, 2), (3, 4, 5)]):
        points = sorted({R(sign*((a+j*b)**2-c*c), c*c)
                         for sign, j in product((-1, 1), repeat=2)})
        values = set(points)|{R(1 << j, 8) for j in range(8)}
        values.update((x+y)/2 for x, y in zip(points, points[1:]))
        count = 0
        for t in values:
            # Direct signed determinant on the chart Z=-(aX+bY)/c.
            signs = []
            for s in (1, -1):
                center = 1-R(a*a+b*b, c*c)
                mixed = -R(2*a*b, c*c)-s*t
                signs.append(t*t*(mixed*mixed-center*center))
                # Reflection across X followed by conjugation.
                def value(x, y, z, sigma):
                    return (x*x+y*y-2*z*z-2*x*y*sigma*t, sigma*t*(x*x-y*y))
                for x, y, z in product((0, 1), repeat=3):
                    re, im = value(-x, y, z, s)
                    assert value(x, y, z, -s) == (re, -im)
            count += int(signs[0]*signs[1] < 0)
        record("tilted", [a, b, c, len(values), count], bool(count) == (index < 4))


def run(details):
    cases = table("cases", "i j k choice R f d e h bindex m detUprime alpha2 beta2 "
                  "winding1 winding2 independent scale_power gap determinant passed")
    controls = table("controls", "name values passed")
    failed = []

    def record(name, vals, good):
        tag, values, status = next(controls)
        assert tag == name and [R(x) for x in values.split()] == vals, name
        assert int(status) == int(good)
        if not good:
            failed.append(name)

    omissions = []
    for axes in combinations(map(R, ("-2", "-1", "-1/2", "0", "1/2", "1", "2")), 3):
        first = in_plane(axes, omissions)
        second = vert(axes)
        good = first[-1] != "" and second[0] > 0 and second[1] != ""
        expected = [*axes, *first, *second, int(good)]
        assert next(cases) == list(map(str, expected)), axes
        if not good:
            failed.append(axes)
        if details:
            print("265", tuple(map(str, axes)), "powers", first[7], second[1])
    for values in omissions:
        record("excluded", values, True)
    record("omissions", [len(omissions)], bool(omissions))
    for flag, name in [(False, "equilateral"), (True, "exception")]:
        pair = explicit(flag)
        if flag:
            record("radical", [0, 0, 0], True)
        record(name, pair, pair[0]*pair[1] < 0)
    tilted(record)
    assert next(cases, None) is None and next(controls, None) is None
    print("265 checked all 35 triples and controls, misses", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true", help="always performed")
    parser.add_argument("--details", action="store_true")
    run(parser.parse_args().details)
