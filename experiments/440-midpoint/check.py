"""Audit the midpoint witness directly, including frequencies outside the solve."""
import argparse
import importlib.util
from fractions import Fraction as Q
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE/"check429.py"
if not SOURCE.is_file():
    SOURCE = HERE.parent/"429-weights"/"check.py"
SPEC = importlib.util.spec_from_file_location("check429", SOURCE)
prior = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(prior)

GRID = 1 << 160
CUT = 5 << 96
R = Q(1, 1 << 80)
N = tuple(range(-224, 225))
ZERO = (0,)*449
ORDERS = [(j, k) for j in range(21) for k in range(3)]
MISSES = []


def check(name, value, valid=True):
    if DETAILS or not valid:
        v = 10**30*value
        print("440", name, "bounds 1e-30", v//1, -(-v//1), flush=True)
    if not valid:
        MISSES.append(name)


def audit_modes(q, pc, pb):
    def multiply(left, right):
        out = {}
        for k, v in left.items():
            for m, w in right.items():
                out[k+m] = out.get(k+m, 0)+v*w
        return out

    def to_map(row, sign):
        return {sign*m: x for m, x in zip(N, row) if x}

    q0 = to_map(q, 1)
    for row, file, folder in ((pc, "shared.csv", "427-drift"),
                              (pb, "modes.csv", "402-branch")):
        path = prior.BASE/file
        if not path.exists():
            path = prior.BASE.parent/folder/file
        v = int(path.read_bytes().splitlines()[1].split(b",")[-2])
        first = multiply(q0, multiply(to_map(q, -1), to_map(row, 1)))
        second = multiply(q0, multiply(q0, to_map(row, -1)))
        total = 0
        for m in range(-672, 673):
            defect = 2*first.get(m, 0)+second.get(m, 0)
            if m in N:
                defect += GRID*row[224+m]*((m*m-64)*(GRID//64)+v)
            total += abs(defect)
        error = Q(8*total, GRID**3)+232*R*sum(Q(abs(a), GRID) for a in row)
        check(file, error, 40*error <= Q("8.4e-21"))


def constants(rate, diff):
    a, b = Q(46645, 100000), Q(46646, 100000)
    d0, d1 = Q(172, 10**9), Q(173, 10**9)
    slow, gap = Q(rate, GRID), Q(diff, GRID)
    assert a < slow-20*R and slow+gap+20*R < b
    assert d0 < gap-40*R and gap+40*R < d1
    h = Q(0)
    for n in range(47, 0, -2):
        h = Q(8, n)+h/9
    h /= 3
    assert Q(277, 100) < h and h+Q(9, 49*3**49) < Q(278, 100)
    assert Q(9, 49*3**49) < Q(1, 10**24)
    x = gap*h/slow
    assert 0 < x < Q(2, 10**6)
    c = Q(1)
    for i in range(4, 0, -1):
        c = 1-x*c/i
    bound = (120*R+d1*Q(1, 10**24))/a + d1*60*R/a**2
    assert bound+Q(2, 10**6)**5/120 < Q(3, 10**22)

    mode = Q(84, 10**22)
    assert mode == 40*Q("2.1e-22")
    small = (3*mode+8*Q(3, 10**22))/32
    assert small+R+Q(449, GRID) < Q(9, 10**22)
    assert small+Q(449*28, GRID) < Q(1, 10**21)
    hmax = Q(17, 100)
    assert 1+hmax+Q(9, 10**22) < Q(59, 50)
    assert 20*b+4*d1 < 10
    assert 560*Q(41, 2) < 12000 and hmax**2*(3*(1+R)+hmax) < Q(1, 10)
    t = Q(1)
    for i in range(8, 0, -1):
        t = 1+3*t/i
    assert t > 20 and 27 < 14*20*a**3
    force = Q(13, 10**21)
    parts = [Q(1, 10**23), Q(59, 50)**2*Q(27, 10**22),
             12000*R*hmax, 14*d1**3/10]
    assert sum(parts) < force
    mu = Q(9, 8)
    assert (1+48*mu) < 48*mu**2
    lip = mu**2+Q(17, 16)
    assert 3*(Q(59, 50)+Q(1, 256))**2 < 2*lip
    assert lip == 2*mu*(Q(113, 144)+Q(1, 4))
    assert 55*(2*a-Q(113, 144)) > 8 and 2*a+Q(1, 4) > 1
    y, k = 55*force, 441*force
    assert y*256 < 1 and k+y/4 < Q(1, 10**17)
    assert y+hmax+Q(9, 10**22) < Q(18, 100)
    assert 560*R*hmax+Q(3, 10**21) < Q(4, 10**21)
    assert mu**2+Q(25, 16)+1 < 4
    check("Y", y+Q(64, 10**21), y+Q(64, 10**21) < Q(1, 10**18))
    check("characteristic", k+Q(12, 10**21), k+Q(12, 10**21) < Q(1, 10**17))
    assert k+y/4+R+Q(4, 10**21) < Q(2, 10**17)
    s, t = Q(4, 10**7), Q(64, 10**14)
    assert d1 < s*a and 4*d1*d1 < t*a*a
    for i, (u, v) in enumerate(CAPS):
        size = u+v*s+20*hmax*t
        e = size/2+Q(1, 10**17)
        f = 12*size/25+d1*(v/2+2*s*hmax)+Q(1, 10**17)
        if i:
            assert max(e, f) < Q(6, 10**10)
        else:
            assert e < Q(11, 1000) and f < Q(1, 100)
            assert Q(14, 1000)*32 < a
    lo, hi = Q(1, 10**6), Q(105, 10**8)
    assert lo*b < d0*Q(277, 100) and d1*Q(278, 100) < a*hi
    eps = Q(6, 10**10)
    assert lo-hi**2/2 > 32*(Q("3e-8")+eps) and hi < 32*(Q("3.4e-8")-eps)
    assert a*(lo-hi**2/2)-d1 > 32*(Q("8e-9")+eps)
    assert b*hi-d0 < 32*(Q("1.1e-8")-eps)
    return c


CAPS = ((Q(1, 50), Q(17, 5)), (Q(1, 10**9), Q(1, 10**4)))


def sites(values):
    even = sum(values[::2])
    odd = sum(values[1::2])
    return even+odd, even-odd


def reconstruct(q, pc, pb, c):
    def nearest(x):
        n = (x+Q(1, 2))//1
        assert n-Q(1, 2) <= x < n+Q(1, 2)
        return n

    data = prior.read(HERE/"shape.csv", "case,j,k,m,u", 25593)
    rows = {(0, 0): q, (0, 1): ZERO, (0, 2): ZERO, (1, 2): ZERO,
            (1, 0): [nearest((x+c*y)/32) for x, y in zip(pc, pb)],
            (1, 1): [nearest(c*y/32) for y in pb]}
    records = iter(data)
    for j, k in ORDERS:
        if j < 2:
            continue
        values = []
        for m in N:
            a, r, s, n, x = next(records)
            assert (a, r, s, n) == (0, j, k, m)
            values.append(x)
        rows[j, k] = values
    assert next(records, None) is None
    size = Q(sum(abs(x) for (j, k), row in rows.items() if j for x in row), GRID)
    check("H", size, size < Q(17, 100))
    for i, bounds in enumerate(CAPS):
        for k, threshold in enumerate(bounds):
            v = Q(sum(j*abs(sites(rows[j, k])[i]) for j in range(2, 21)), GRID)
            check(("T", i, k), v, v < threshold)
    return rows


def residual(rows, rate, diff):
    def D(table):
        return {(j, k): [(rate*j+diff*k)*x+diff*(k+1)*y
                         for x, y in zip(row, table.get((j, k+1), ZERO))]
                for (j, k), row in table.items()}

    first = D(rows)
    second = D(first)
    packed = [prior.encode(rows[key]) for key in ORDERS]
    reverse = [prior.encode(rows[key][::-1]) for key in ORDERS]
    squares = {}
    for i, (j, k) in enumerate(ORDERS):
        for pos in range(i+1):
            r, s = ORDERS[pos]
            if k+s <= 2:
                key = j+r, k+s
                product = packed[i]*packed[pos]
                squares[key] = squares.get(key, 0)+(product if i == pos else 2*product)
    total = 0
    for j in range(2, 61):
        for k in range(3):
            cube = sum(x*squares.get((j-r, k-s), 0)
                       for (r, s), x in zip(ORDERS, reverse) if r <= j and s <= k)
            for i, numerator in enumerate(prior.extract(cube, 1345)):
                m = i-672
                if j <= 20 and abs(m) <= 224:
                    u = m+224
                    numerator += second[j, k][u]+(GRID//2)*first[j, k][u]
                    numerator += ((m*m-64)*rows[j, k][u])*(GRID**2//64)
                total += abs(numerator)
    value = Q(total, GRID**3)
    check("residual", value, value < Q(1, 10**23))


def handoff(rows, rate, diff):
    records = prior.read(HERE/"handoff.csv", "case,m,field,step_velocity", 385)
    assert [line[:2] for line in records] == [(0, m) for m in range(-192, 193)]
    x, y = zip(*(line[-2:] for line in records))
    check("cut size", Q(max(map(abs, x+y)), CUT), max(map(abs, x+y)) <= 2*CUT)
    df = dx = dv = Q(0)
    for i, m in enumerate(N):
        field = slope = z = 0
        for j in range(20, -1, -1):
            slope += field
            field += rows[j, 0][i]
            z += rows[j, 1][i]
        value = Q(field, GRID)
        velocity = Q(rate*slope+diff*z, GRID**2)
        a = b = 0
        if abs(m) <= 192:
            a, b = x[m+192], y[m+192]
            assert 2*a-1 <= 2*CUT*value < 2*a+1
            assert 2*b-1 <= CUT*velocity/4 < 2*b+1
        delta = abs(value-Q(a, CUT))
        df += delta
        dx += abs(m)*delta/8
        dv += abs(velocity-Q(8*b, CUT))
    for name, loss in zip(("field", "slope", "velocity"), (df, dx, dv)):
        check(name, loss, loss <= Q(1, 10**21))
    first, second = (Q(t, CUT) for t in sites(x))
    v0, v1 = (Q(8*t, CUT) for t in sites(y))
    disp = second-Q(sum(rows[0, 0]), GRID)
    tol = Q(2, 10**17)
    check("initial length", Q(sum(rows[0, 0]), GRID))
    check("first field", first, Q(24, 100)+tol < first < Q(28, 100)-tol)
    check("first speed", v0, v0 > Q(1, 50)+tol)
    check("second field", second)
    check("second displacement", disp, Q(30, 10**9)+tol < disp < Q(34, 10**9)-tol)
    check("second speed", v1, Q(8, 10**9)+tol < v1 < Q(11, 10**9)-tol)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    assert prior.GRID == GRID and prior.BITS == 544
    prior.packing()
    q, pc, pb, rate, gap = prior.fields()
    audit_modes(q, pc, pb)
    c = constants(rate, gap)
    rows = reconstruct(q, pc, pb, c)
    residual(rows, rate, gap)
    handoff(rows, rate, gap)
    print("440 verified 25593 shape entries and 385 cut rows")
    print("440 midpoint misses", MISSES)
    if MISSES:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    DETAILS = parser.parse_args().details
    main()
