"""Certify the shared mode and compare the two contributions to the switch shift."""
import csv
import hashlib
import sys
from fractions import Fraction as F
from math import floor, ceil, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent/"402-branch"
if not (HERE/"branch.py").is_file():
    sys.path.insert(0, str(SOURCE))
import branch as lib


S, M = 2**160, 224
R = F(1, 2**80)
C, B = 10**24, 10**18
TIMES = (0, 1, 10, 100, 1000, 10000, 100000,
         1000000, 2000000, 4000000, 8000000, 16000000)
MISSES = []


def test(label, result):
    if not result:
        MISSES.append(label)


def load():
    path = HERE/"modes.csv"
    if not path.is_file():
        path = SOURCE/path.name
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == (
        "454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c")
    src = csv.reader(data.decode("ascii").splitlines())
    assert next(src) == ["m", "q", "p", "v", "rate"]
    rows = [tuple(map(int, row)) for row in src]
    assert [row[0] for row in rows] == list(range(-224, 225))
    for m, q, p, v, rate in rows:
        assert (q == 0 if m % 2 else p == 0)
        assert m == -M or (v == 0 and rate == 0)
    return [r[1] for r in rows], [r[2] for r in rows], rows[0][3:]


def roots(q):
    a = sum(q)**2
    b = sum(q[m+M]*(-1 if m % 4 else 1) for m in lib.EVEN)**2

    def pair(x):
        v = (isqrt(4*(a*a-a*x+x*x))-a-x)//(2*S)
        return v, isqrt(v*S+S*S//16)-S//4

    return pair(b), pair(2*S*S-a-b)


def shared(op, v):
    indices = [m for m in lib.EVEN if m]
    rhs = [[lib.nearest(-op.entry(i, 0), S)] for i in indices]
    proposal = lib.solve(op.matrix(indices, S*v), rhs)
    field = lib.row_to_field(indices, proposal)
    field[M] = S
    scale = sum(field)
    p = [lib.nearest(S*x, scale) for x in field]
    p[M] += S-sum(p)
    return p


def verify_mode(op, name, p, v, rate):
    assert all(not p[M+i] for i in (lib.ODD if name == "C" else lib.EVEN))
    test((name, "magnitude"), 45*S < 100*v < 46*S)
    test((name, "rate"), 46*S < 100*rate < 48*S)
    test((name, "value"), sum(p) == S)
    test((name, "size"), lib.norm(p) <= 4*S)
    test((name, "slope"), sum(abs(m*x) for m, x in zip(lib.MODES, p)) <= 32*S)
    # This 402 routine forms the full residual without a parity restriction.
    error = 8*(F(lib.norm(op.odd_residual(p, v)), S**3)+29*R*F(lib.norm(p), S))
    test((name, "residual"), error <= F(2, 10**19))


def means(q, pc, pb):
    # Each dot product carries denominator 2S².
    def dot(f, g):
        h = lib.conv(f, g[::-1])
        return [a+b for a, b in zip(h, h[::-1])]

    def average(f, g):
        return F(sum(x*y for x, y in zip(f, g[::-1])), 4*S**4)

    cc, bb = dot(pc, pc), dot(pb, pb)
    qc, qb = dot(q, pc), dot(q, pb)
    return (F(cc[2*M], 2*S*S), F(bb[2*M], 2*S*S),
            -3*average(qc, cc), -2*average(qb, dot(pc, pb))-average(qc, bb))


def rounded(interval, scale):
    a, b = interval
    assert a <= b
    return F(floor(scale*a), scale), F(ceil(scale*b), scale)


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def opposite(a):
    return -a[1], -a[0]


def times(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def divide(a, b):
    assert b[0] > 0
    return times(a, (F(1)/b[1], F(1)/b[0]))


def twice(a):
    return 2*a[0], 2*a[1]


def padded(x, r):
    return x-r, x+r


def constants(data, tc, tb):
    rows = []

    def add(interval):
        row = rounded(interval, C)
        test((len(rows), "coefficient width"), row[1]-row[0] < F(1, 10**8))
        rows.append(row)
        return row

    nc, nb, ic, mixed = [add(padded(x, rad)) for x, rad in zip(
        data, [F(1, 10**16)]*2+[F(12, 10**15)]*2)]
    slow, fast = [add(padded(F(x, S), 20*R)) for x in (tc, tb)]
    gap = add(plus(fast, opposite(slow)))
    test("norms", min(nc[0], nb[0]) > 0)
    test("overlaps", max(ic[1], mixed[1]) < 0)
    test("rates", F(".46") < slow[0] <= slow[1] < fast[0] <= fast[1] < F(".48"))
    test("gap", F(172, 10**9) < gap[0] <= gap[1] < F(173, 10**9))
    if min(nc[0], nb[0], slow[0], fast[0], 2*fast[0]-slow[1]) <= 0:
        MISSES.append("unresolved denominators, skipping derived quantities")
        return rows

    rho = add(divide(fast, slow))
    half = F(1, 2), F(1, 2)
    dc = times(nc, plus(twice(slow), half))
    db = times(nb, plus(twice(fast), half))
    c20 = add(divide(ic, times(dc, slow)))
    c02 = add(divide(mixed, times(dc, plus(twice(fast), opposite(slow)))))
    c11 = add(divide(twice(mixed), times(db, slow)))
    left = add(plus(times(rho, c20), opposite(c11)))
    right = add(opposite(times(rho, c02)))
    for name, row in (("L", left), ("H", right)):
        test(name, F(".01") < row[0] <= row[1] < 10)
    if left[0] > 0:
        ratio = add(divide(right, left))
        test("relative size", 1 < ratio[0] <= ratio[1] < F("1.0002"))
    else:
        MISSES.append("H/L unresolved")
    return rows


def decay(x, up):
    assert 0 <= x <= 6
    if x == 0:
        return F(1)
    term = total = F(1)
    direction = ceil if up else floor
    for n in range(1, 129):
        term *= x/n
        total += term
        if n >= 64:
            tail = term*x/(n+1)/(1-F(6, n+2))
            a, b = direction(B/(total+tail)), direction(B/total)
            if a == b:
                return F(a, B)
    raise ArithmeticError("Exponential endpoint unresolved")


def setting(ratio, up):
    lo, hi = 0, B
    while lo+1 < hi:
        mid = (lo+hi)//2
        if (B-mid)**2 >= ratio*mid**2:
            lo = mid
        else:
            hi = mid
    if up and (B-lo)**2 != ratio*lo**2:
        return F(hi, B)
    return F(lo, B)


def strict_sign(interval):
    a, b = interval
    return int(a > 0)-int(b < 0)


def balance(rows):
    if len(rows) < 14 or rows[13][0] <= 0 or not 0 <= rows[6][0] <= rows[6][1] <= F(3, max(TIMES)):
        MISSES.append("balance table unresolved, skipped")
        return
    gap, rho = rows[6:8]
    left, right, ratio = rows[11:]
    prev = None
    for t in TIMES:
        try:
            q = decay(2*t*gap[1], False), decay(2*t*gap[0], True)
        except ArithmeticError:
            MISSES.append((t, "exponential and dependent tests unresolved"))
            continue
        scaled = rounded(times(ratio, q), B)
        if not scaled[0] > 0:
            MISSES.append((t, "scaled ratio unresolved"))
            continue
        a = setting(scaled[1], False), setting(scaled[0], True)
        m = rounded(divide(plus(times(right, q), opposite(left)),
                           twice(twice(plus((1, 1), rho)))), B)
        signs = []
        for pct in (45, 50, 55):
            z = F(pct, 100)
            s = strict_sign((z-a[1], z-a[0]))
            direct = strict_sign(tuple(v*z*z-(1-z)**2 for v in scaled))
            test((t, pct, "strict"), s and s == direct)
            if pct == 50:
                test((t, pct, "mean"), s and s == strict_sign(m))
            signs.append(s)
        test((t, 45), signs[0] == -1)
        if not t or t >= 1000:
            test((t, 50), signs[1] == (-1 if t else 1))
        test((t, 55), signs[2] == (1 if t <= 1000000 else -1))

        limits = {0: (499, 500), 1000000: (540, 550), 16000000: (930, 950)}
        if t in limits:
            l, h = limits[t]
            test((t, "range"), l < a[0]*1000 <= a[1]*1000 < h)
        test((t, "increase"), prev is None or prev < a[0])
        prev = a[1]
        bounds = q+scaled+a+m
        for i in range(0, 8, 2):
            test((t, i, "width"), 0 <= bounds[i+1]-bounds[i] < F(1, 10**8))
        assert all((x*B).denominator == 1 for x in bounds)
        yield (t, *(int(x*B) for x in bounds), *signs)


def save(file, header, rows):
    names = header.split()
    with (HERE/file).open("w", newline="", encoding="ascii") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(names)
        for row in rows:
            assert len(row) == len(names) and all(type(x) is int for x in row)
            writer.writerow(row)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    assert (S, M) == (lib.S, lib.M)
    q, pb, pair = load()
    (v, tc), (b, tb) = roots(q)
    assert pair == (b, tb)
    op = lib.Operator(q)
    pc = shared(op, v)
    verify_mode(op, "C", pc, v, tc)
    verify_mode(op, "B", pb, b, tb)
    fields = [(m, x, v if not i else 0, tc if not i else 0)
              for i, (m, x) in enumerate(zip(lib.MODES, pc))]
    save("shared.csv", "m p_C v_C t_C", fields)

    rows = constants(means(q, pc, pb), tc, tb)
    data = [(i, int(C*x), int(C*y)) for i, (x, y) in enumerate(rows)]
    save("coefficients.csv", "index low24 high24", data)
    table = list(balance(rows))
    save("balance.csv", "T qlo18 qhi18 Rlo18 Rhi18 alo18 ahi18 Mlo18 Mhi18 s45 s50 s55", table)
    test("counts", (len(fields), len(rows), len(table)) == (449, 14, 12))
    print("427 checked both modes and", len(rows), "coefficients at", len(table), "times")
    print("427 misses", MISSES)


if __name__ == "__main__":
    main()
