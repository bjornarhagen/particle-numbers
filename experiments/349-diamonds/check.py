"""Read the 349 summaries and independently check the saved cell samples."""
import argparse
import csv
from decimal import Decimal as D, getcontext
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 2**116
Q = 2**216
getcontext().prec = 92


def constants():
    def atan(k):
        return sum(D((-1)**i) / ((2*i+1)*k**(2*i+1)) for i in range(180))
    return 4*(atan(2)+atan(3))


PI = constants()
H = PI/36


def read_mask():
    f = ROOT/"masks.csv"
    if not f.is_file():
        f = ROOT.parent/"160-binary"/"masks.csv"
    with f.open(newline="") as stream:
        masks = [line[2] for line in csv.reader(stream) if line[:2] == ["156", "72"]]
    bits, = masks
    assert bits == "000100100101001010010010010001000010001000010000100000000000000010000001"
    return [int(b) for b in bits for _ in range(4)]


def rows(name, header):
    with (ROOT/name).open(newline="") as f:
        it = csv.reader(f)
        assert next(it) == header.split()
        out = [list(map(int, row)) for row in it]
    assert all(len(row) == len(header.split()) for row in out)
    return out


def trans(x):
    return list(zip(*x))


def left(matrix, f):
    columns = trans(f)
    return [[sum(v*w for v, w in zip(row, col))//Q for col in columns]
            for row in matrix]


def transform(f, a, b):
    return trans(left(b, trans(left(a, f))))


def cosine(x):
    term = D(1)
    value = D(1)
    for k in range(1, 70):
        term *= -x*x / (2*k*(2*k-1))
        value += term
    return value


@lru_cache(None)
def axis(p):
    # T_k of a mapped node is cos(k (p-i) pi/p).
    cosine_values = [int((cosine(PI*i/p)*Q).to_integral_value()) for i in range(p+1)]
    assert cosine_values[0] == Q and cosine_values[-1] == -Q
    n = range(p+1)
    points = [(Q-x)//2 for x in cosine_values]
    V = [[cosine_values[abs((k*(p-i)+p) % (2*p)-p)] for k in n] for i in n]
    C = [[(2*V[i][k])//(p*(1+int(i in (0, p)))*(1+int(k in (0, p))))
          for i in n] for k in n]
    return points, V, C


def diff(rows_):
    """Chebyshev recurrence for d/dr with T_j(2r-1)."""
    result = []
    for row in rows_:
        d = [0]*(len(row)+1)
        for j in range(len(row)-1, 0, -1):
            d[j-1] = d[j+1]+4*j*row[j]
        d[0] //= 2
        result.append(d[:-1])
    return result


def derivatives(coeff, V, W):
    s = trans(diff(trans(coeff)))
    r = diff(coeff)
    sr = diff(s)
    return s, r, [transform(z, V, W) for z in (s, r, sr)]


def diagonal(coeff):
    d = [0]*(len(coeff)+len(coeff[0])-1)
    for i, row in enumerate(coeff):
        for j, c in enumerate(row):
            b = c if j % 2 == 0 else -c
            d[i+j] += b
            d[abs(i-j)] += b
    return [x//2 for x in d]


def hidden(a):
    b = [0]*(2*len(a)-1)
    for i, v in enumerate(a):
        for j, w in enumerate(a):
            b[i+j] += v*w
    return sum(v*sum(b[len(a)-i:]) for i, v in enumerate(a))//(Q*Q)


def spectrum(x, y):
    p, q = len(x)-1, len(x[0])-1
    mag = [[abs(a)+abs(b) for a, b in zip(r, s)] for r, s in zip(x, y)]
    r, c = list(map(sum, mag)), list(map(sum, trans(mag)))
    curvature = (sum(i*i*v for i, v in enumerate(r))//(p*p)
                 + sum(i*i*v for i, v in enumerate(c))//(q*q))
    return 2*(hidden(r)+hidden(c)), curvature


def apply_launch(m, j, marked, X, C):
    values = []
    for point in X:
        z = ((j*Q+point)*m) % (4*Q)
        a = D(min(z, 4*Q-z))/(2*Q)
        velocity = 27*marked*(10*a**3-15*a**4+6*a**5)-3
        values.append(int(velocity*H*Q))
    return [sum(x*y for x, y in zip(row, values))//Q for row in C]


def measure(data, m, n, j, marked):
    p, q = len(data)-1, len(data[0])-1
    X, V, A = axis(p)
    _, W, B = axis(q)
    fields, coeff, deriv = [], [], []
    launch = [0, 0, 0]
    for part in (0, 1):
        z = [[node[part]*(Q//S) for node in row] for row in data]
        modes = transform(z, A, B)
        ds, dr, values = derivatives(modes, V, W)
        if n == 0:
            target = apply_launch(m, j, marked, X, A) if part else []
            trace, s, r = map(diagonal, (modes, ds, dr))
            trace[0] -= (1-part)*Q
            launch[0] += sum(map(abs, trace))
            launch[1] += sum(abs(a+b-c) for a, b, c in
                             zip(s, r, target+[0]*(len(s)-len(target))))
            launch[2] += sum(abs(a-b) for a, b in zip(s, r))
        fields.append(z)
        coeff.append(modes)
        deriv.append(values)
    tail, curvature = spectrum(*coeff)
    U = resid = 0
    damp, factor = int(H*Q/8), int(H**2*Q/4)
    for a in range(p+1):
        for b in range(q+1):
            sq = sum(z[a][b]**2 for z in fields)//Q
            U = max(U, sq)
            err = 0
            for z, (s, r, sr) in zip(fields, deriv):
                err += abs(sr[a][b] + damp*(s[a][b]+r[a][b])//Q
                           - factor*(Q-sq)*z[a][b]//(Q*Q))
            resid = max(resid, err)
    return [2*max(p, q)*resid, tail, U, curvature, *launch]


def controls():
    for p in (12, 16, 24, 32, 48):
        x, V, C = axis(p)
        poly = [[2*Q+a*b//Q for b in x] for a in x]
        linear = [[a-b for b in x] for a in x]
        for z, line in ((poly, False), (linear, True)):
            ds, dr, mixed = derivatives(transform(z, C, C), V, V)[-1]
            for i, a in enumerate(x):
                for j, b in enumerate(x):
                    goal = (Q, -Q, 0) if line else (b, a, Q)
                    got = (ds[i][j], dr[i][j], mixed[i][j])
                    assert max(abs(v-w) for v, w in zip(goal, got)) <= Q >> 76
        for k in (0, 1, 2, 5):
            values = [u**k*Q//Q**k for u in x]
            coeff = [sum(a*b for a, b in zip(row, values))//Q for row in C]
            coeff.extend((0, 0))
            integral = [0, (2*coeff[0]-coeff[2])//4]
            integral.extend((coeff[i-1]-coeff[i+1])//(4*i) for i in range(2, p+1))
            integral[0] = -sum((-1)**i*v for i, v in enumerate(integral))
            for u, row in zip(x, V):
                result = sum(a*b for a, b in zip(row, integral))//Q
                assert abs(result - u**(k+1)//((k+1)*Q**k)) <= Q >> 96
        w = [[row[-1]//2]*(p+1) for row in V]
        assert all(z**3 == z*Q*Q//4 for row in w for z in row)
        tail = spectrum(transform(w, C, C), [[0]*(p+1) for _ in w])[0]
        assert abs(tail-Q//4) <= Q >> 76
        assert 3*Q//64 == Q//16-Q//64 < tail


def logarithm_test(x, k):
    if x == 0:
        assert k == -999
    else:
        assert -998 <= k < 500 and D(2)**k <= x < D(2)**(k+1)


def inspect(series, bits, missed, details):
    m, p = series[0][:2]
    allowance = D(1)/S
    cost, radius = [], []
    for n, row in enumerate(series):
        assert row[:3] == [m, p, n]
        assert row[3] == sum((1+p*(1+bits[j]))*(1+p*(1+bits[j-n])) for j in range(288))
        assert 1 <= row[4] <= 20 and (row[5] <= 2**14 or row[4] == 20)
        assert min(row[5:13]) >= 0
        if n > 0:
            assert row[10:13] == [0, 0, 0]
        assert all(0 <= x < 288 for x in row[13:15])
        rate = (4*row[6]/H**2)*allowance
        cost.append((rate, row[7]*allowance))
        radius.append((row[8]*allowance).sqrt()+row[9]*PI**2*allowance/8)
    peak = max(e+t for e, t in cost)
    for i in range(36):
        # Reconstruct the least admissible mass from all remaining radii.
        R = max(radius[i:])
        k = series[i][17]
        needed = 24*(R**2+D(1)/64)
        assert k >= 6 and 17+k*k >= needed
        assert k == 6 or 17+(k-1)**2 < needed
    assert series[-1][17] == 0
    b0, b1, b2 = series[0][10:13]
    value = (D(b1+b2)/H + D(1+series[0][17])*b0/4)/S
    for i, row in enumerate(series):
        logarithm_test(value, row[15])
        if i < 36:
            k = row[17]
            exponent = D(17+k*k-2*k)*H/(16*k)
            value = (value + max(map(sum, cost[i:i+2]))*H/2)*exponent.exp()
    extra = 24-18*H
    future = (value+extra*peak)*extra.exp()
    for row in series:
        logarithm_test(future, row[16])

    def require(name, passed):
        if not passed:
            missed.append((m, p, name))

    require("updates", all(r[5] <= 2**14 for r in series))
    require("radius", max(radius) < 4)
    require("dominant", cost[-1][0] > cost[-1][1] if p == 24
            else any(e < t for e, t in cost))
    require("projected", (future < D(1)/4096 and max(radius) <= 6) ==
            ((m, p) in {(1, 16), (1, 24), (2, 24)}))
    if p == 24:
        require("tight", future < D(1)/40000 and max(radius) <= 6)
    count = max(r[4] for r in series)
    if details:
        print(m, p, "maximum updates", count,
              f"peak F {peak:.7E} max radius {max(radius):.7f} projection {future:.7E}")
    return peak, count


def joined(probes, j):
    current = probes[1, j]
    left = probes[0, j-1][-1]
    lower = [row[-1] for row in probes[0, j]]
    return current[0] == left and [row[0] for row in current] == lower


def audit_probes(it, series, bits):
    m, p = series[0][:2]
    required = [(0, j) for j in (11, 12, 13)] + [(1, 12), (1, 13)]
    last_e, last_t = series[-1][13:15]
    required.append((36, last_e))
    if last_e != last_t:
        required.append((36, last_t))
    saved = {}
    for n, j in required:
        s, r = 1+p*(1+bits[j]), 1+p*(1+bits[j-n])
        cell = []
        for i in range(s):
            line = []
            for k in range(r):
                node = next(it)
                assert node[:6] == [m, p, n, j, i, k]
                if not n and i+k == s-1:
                    assert node[6:] == [S, 0]
                line.append(tuple(node[6:]))
            cell.append(line)
        saved[n, j] = cell
        diagnostics = measure(cell, m, n, j, bits[j])
        for index, result in enumerate(diagnostics):
            slack = Q >> (96 if index == 2 else 76)
            difference = series[n][6+index]*(Q//S)-result
            assert difference >= -slack, (m, p, n, j, index, "summary too low", difference)
            if n == 36 and index < 2 and j == series[n][13+index]:
                assert difference <= slack, (m, p, n, j, index, "summary too high", difference)
    assert joined(saved, 12) and joined(saved, 13)
    assert len(saved[1, 12]) != len(saved[1, 12][0])
    for i, j in ((0, 1), (1, 0)):
        row = saved[1, 12][i]
        old = row[j]
        row[j] = (old[0]+1, old[1])
        assert not joined(saved, 12)
        row[j] = old
        assert joined(saved, 12)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true",
                        help="Also rebuild and compare the C++ run in the calling build directory")
    args = parser.parse_args()
    layers = rows("layers.csv", "m degree n nodes updates change E T U H B0 B1 B2 ie it logY logFuture mass4")
    cells = rows("probes.csv", "m degree n j s r real imag")
    assert len(layers) == 222
    controls()
    bits = read_mask()
    probes = iter(cells)
    fails, results = [], {}
    keys = [(m, d) for m in (1, 2) for d in (12, 16, 24)]
    for k, key in enumerate(keys):
        group = layers[37*k:37*(k+1)]
        assert tuple(group[0][:2]) == key
        results[key] = inspect(group, bits, fails, args.details)
        audit_probes(probes, group, bits)
    assert next(probes, None) is None
    for m in (1, 2):
        for a, b in ((12, 16), (16, 24)):
            if not results[m, a][0] > results[m, b][0]:
                fails.append((m, a, b, "decrease"))
    for p in (12, 16, 24):
        if results[1, p][0] >= results[2, p][0]:
            fails.append((p, "larger defect"))
        if results[1, p][1] >= results[2, p][1]:
            fails.append((p, "more updates"))
    if args.replay:
        from diamonds import tables
        assert tables() == (layers, cells)
    print("349", "C++ replay" if args.replay else "conditional audit",
          "verified 222 layers and", len(cells), "saved nodes. Misses", fails)


if __name__ == "__main__":
    main()
