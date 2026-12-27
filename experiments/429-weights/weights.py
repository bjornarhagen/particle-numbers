"""Two complete motions at the cut. Check a finite witness before exporting its traces."""
import csv
import hashlib
import sys
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path


HERE = Path(__file__).resolve().parent
if not (HERE/"branch.py").is_file():
    sys.path.insert(0, str(HERE.parent/"402-branch"))
import branch as lib


S, GRID, M, J = 2**160, 5*2**96, 224, 20
R = F(1, 2**80)
MODES = range(-M, M+1)
CASES = (F(9, 20), F(11, 20))
ZERO = [0]*(2*M+1)
MISSES = []


def test(label, result):
    if not result:
        MISSES.append(label)


def read(name, folder, digest, header):
    path = HERE/name
    if not path.is_file():
        path = HERE.parent/folder/name
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    records = csv.reader(data.decode("ascii").splitlines())
    assert next(records) == header.split()
    table = [tuple(map(int, row)) for row in records]
    assert all(len(row) == len(header.split()) for row in table)
    assert [row[0] for row in table] == list(MODES)
    assert all(row[-2:] == (0, 0) for row in table[1:])
    v, rate = table[0][-2:]
    assert 45*S < v*100 < 46*S < rate*100 < 48*S
    return table


def inputs():
    old = read("modes.csv", "402-branch",
               "454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c",
               "m q p v rate")
    new = read("shared.csv", "427-drift",
               "beda0acc7dc2efec56a3ae36538a2197063283c3720b8fde18fd6bc3eeb5f0a4",
               "m p_C v_C t_C")
    q = [x[1] for x in old]
    c = [x[1] for x in new]
    b = [x[2] for x in old]
    assert not any(q[1::2]+c[1::2]+b[::2])
    assert all(lib.norm(p) <= 4*S for p in (q, c, b))
    assert all(sum(p) == S and sum(abs(m*x) for m, x in zip(MODES, p)) <= 32*S
               for p in (c, b))
    assert F(".19")+R < F(sum(q), S) < F(".21")-R
    a = sum(q)**2
    z = sum(q[::4])-sum(q[2::4])
    for table, other in ((new, z*z), (old, 2*S*S-a-z*z)):
        v, t = table[0][-2:]
        left = a+other+2*S*v
        assert left**2 <= 4*(a*a-a*other+other*other) < (left+2*S)**2
        assert (t+S//4)**2 <= v*S+S*S//16 < (t+1+S//4)**2
    slow, fast = new[0][-1], old[0][-1]
    return q, c, b, slow, fast-slow


def early(slow, gap):
    l, u = F(".46645"), F(".46646")
    d, f = F(172, 10**9), F(173, 10**9)
    assert l < F(slow, S)-20*R < F(slow+gap, S)+20*R < u
    assert d < F(gap, S)-40*R < F(gap, S)+40*R < f
    mu = F(9, 8)
    assert 1/(48*mu**2)+1/mu < 1
    assert 3*(F("1.18")+F(1, 256))**2 < 2*(mu**2+F(17, 16))
    alpha = (mu**2+F(17, 16))/(2*mu)-F(1, 4)
    assert alpha == F(113, 144) and 2*l-alpha > F(".14")
    assert 40**2*((u+F(1, 4))**2+1+mu**2) < 70**2
    assert 70*2 < 10*16 and 1/(1-u) < 2
    assert sum(F(".7")**i/factorial(i) for i in range(4)) > 2
    assert 100*l > F(".7")*65 and 40000 < 2**65
    assert 32*11**2 < 40000*F(".14")
    assert 2*72*11 < F(".14")*2**65
    assert 80000*10**14 < 2**65
    assert F(20, 100)+F(2, 3000)*F(100, 99) < F(".201")
    assert 3 > 4*F(".7")
    assert -1200000 < -F(".201")/d-3 and -F(".2")/f+3/l < -1150000
    assert F("2.143") < 1/u < 1/l < F("2.144")
    assert F("2.143")-F(".002") > F("2.14") and F("2.144")+F(".002") < F("2.15")

    assert (1150000-1)*l > (750000+4)*F(".7") and 11 < 2**4
    assert l*F(".45")/16 > F(".013")
    assert F(".013")*d/2000 > F(1, 10**12)
    assert F(".013")*d*(1-f/1000) > F(1, 10**9)
    assert F(".55")*l-F(".45")*u > 16*F(".0028")
    h = 8*sum(F(1, (2*i+1)*3**(2*i+1)) for i in range(24))
    assert F(9, 49*3**49) < F(1, 10**23) and h < 3
    x = h*gap/slow
    err = 3*(40*R/l+f*20*R/l**2)+f/(10**23*l)
    assert err < F(1, 10**21) and 0 < x < F(2, 10**6)-err
    assert err+x**5/120 < F(1, 10**20)
    return 1-x+x*x/2-x**3/6+x**4/24


def transfer():
    error, h, tiny = F(1, 10**16), F(".17"), F(1, 10**18)
    gap = F(173, 10**9)
    assert (F(1, 10**21)+F("1.55")*8*tiny/16
            +F("1.1")*5*tiny/1600+F(449*28, S) < tiny)
    assert h+tiny < F(".18") and 4+h+tiny < 5
    assert 20*F(".48")+4*gap < 10 and (20*20+4*40)*F("20.5") < 12000
    assert 12*h*h+h**3 < F(".36")
    assert sum(F(3**i, factorial(i)) for i in range(9)) > 20
    assert (3/F(".08"))**3 < 20*2700

    assert (85*tiny+12000*R*h+F(".36")*2700*gap**3) < error
    assert 2*F(".46645")-F(".08") > F(".85") > F(113, 144)+F(1, 16)
    assert F(".85")+F(1, 4) > 1 and 3*(F("1.18")+F(1, 256))**2 < 8
    y, k = 128*error, 1025*error
    assert y < F(1, 256) and h+tiny+y < F(".18")
    assert k+y/4 < F(1, 10**12) and 560*R*h+2*tiny < 10*tiny
    assert 64*(F(25, 16)+1+F(49, 16)) < 32**2
    cut = F(14, 9)*y+320*tiny
    characteristic = k+30*tiny
    assert cut < F(1, 2**45) and characteristic < F(1, 2**42)
    assert characteristic+cut/4 < F(1, 10**12)
    high, low = F(".46646"), F(".46645")
    assert 1-gap*(100+3/low) > F(".99997")
    for a in CASES:
        eps = F(1, 10**12)
        for site in (0, 1):
            e = -1 if site and a > F(".5") else 1
            for lam, rate, chi in product((low, high), (low, high), (1, F(".99997"))):
                part = (-1 if site else 1)*a*chi
                assert e*(1-a+part)/16 > (F(".006") if site else F(".06"))
                assert e*((1-a)*lam+part*rate)/16 > (F(".0028") if site else F(".027"))

            b = F(".001") if site else F(".02")
            assert b/2+h*F(".00002")+eps < (F(".006") if site else F(".06"))
            assert (F(".48")*b+h*(10*F(".00002")+2*F(".0000002"))+eps
                    < (F(".0028") if site else F(".027")))


def packing():
    assert lib.BASE == 2**536 and lib.S == S and lib.M == M
    assert 63**2*449**2*(2*S)**3 < 2**513 < lib.HALF
    a, b, c = [-2*S, 1, S, 0], [2*S, -3], [2*S, S, -2*S, 0]
    direct = lib.conv(lib.conv(a, b), c)
    assert lib.unpack(lib.pack(a)*lib.pack(b)*lib.pack(c), len(direct)) == direct


def seed(q, pc, pb, chi, a):
    def nearest(x):
        return lib.nearest(x.numerator, x.denominator)

    alt = [a*chi*y/16 for y in pb]
    mixed = [nearest((1-a)*x/16+y) for x, y in zip(pc, alt)]
    return {(0, 0): q, (0, 1): ZERO, (0, 2): ZERO,
            (1, 0): mixed, (1, 1): list(map(nearest, alt)), (1, 2): ZERO}


class Curve:
    def __init__(self, rows):
        self.rows = rows
        self.plain, self.reverse, self.density = {}, {}, {}
        self.insert(0)
        self.insert(1)

    def insert(self, j):
        # Insert the full degree together, after the triangular k solves.
        for k in range(3):
            row = self.rows[j, k]
            assert len(row) == 449 and max(map(abs, row)) <= 2*S
            self.plain[j, k] = lib.pack(row)
            self.reverse[j, k] = lib.pack(row[::-1])
        for k in range(3):
            for (i, m), value in self.plain.items():
                if k+m > 2:
                    continue
                term = self.plain[j, k]*self.reverse[i, m]
                if i < j:
                    term += value*self.reverse[j, k]
                key = i+j, k+m
                self.density[key] = self.density.get(key, 0)+term

    def cubic(self, j, k):
        total = sum(value*self.density.get((j-i, k-m), 0)
                    for (i, m), value in self.plain.items() if i <= j and m <= k)
        return lib.unpack(total)

    def force(self, j, k, alpha, beta):
        # Includes all cubic terms formed from the currently inserted degrees.
        body = self.cubic(j, k)
        first = self.rows.get((j, k+1), ZERO)
        second = self.rows.get((j, k+2), ZERO)
        for i, (x, y) in enumerate(zip(first, second)):
            body[2*M+i] += alpha*x+beta*y
        return body


def times(j, k, slow, gap):
    b = j*slow+k*gap
    return (b*(b+S//2), (k+1)*gap*(2*b+gap+S//2), (k+1)*(k+2)*gap**2)


def build(curves, op, slow, gap):
    for j in range(2, J+1):
        for k in (2, 1, 0):
            shift, alpha, beta = times(j, k, slow, gap)
            rhs = [path.force(j, k, alpha, beta) for path in curves]
            for path in curves:
                path.rows[j, k] = ZERO.copy()
            for block in (lib.EVEN, lib.ODD):
                target = [[lib.nearest(-f[3*M+m], S*S) for f in rhs] for m in block]
                sol = lib.solve(op.matrix(block, shift), target)
                for m, line in zip(block, sol):
                    for path, x in zip(curves, line):
                        path.rows[j, k][m+M] = x
        for path in curves:
            path.insert(j)
        if j % 4 == 0:
            print("429 both curves through degree", j, flush=True)


def verify(path, case, slow, gap):
    rows = path.rows
    h = sum(lib.norm(values) for (j, _), values in rows.items() if j)
    test((case, "size"), h*100 < 17*S)
    for site in range(2):
        center = sum(j*abs(sum((1-2*((m*site) % 2))*x for m, x in zip(MODES, rows[j, 0])))
                     for j in range(2, J+1))
        test((case, site, "higher terms"), (50, 1000)[site]*center < S)
    total = 0
    for j in range(2, 3*J+1):
        for k in range(3):
            shift, alpha, beta = times(j, k, slow, gap)
            body = path.force(j, k, alpha, beta)
            if j <= J:
                for m, value in zip(MODES, rows[j, k]):
                    body[3*M+m] += (shift+(m*m-64)*(S*S//64))*value
            total += lib.norm(body)
    test((case, "residual"), total*10**17 < S**3)
    print("429 case, size and residual in units S and S³", case, h, total, flush=True)


def cut(rows, case, slow, gap):
    data = []
    field_error = slope_error = speed_error = 0
    for i, m in enumerate(MODES):
        f = sum(rows[j, 0][i] for j in range(J+1))
        g = sum(j*slow*rows[j, 0][i]+gap*rows[j, 1][i] for j in range(J+1))
        x = y = 0
        if abs(m) <= 192:
            x = lib.nearest(GRID*f, S)
            y = lib.nearest(GRID*g, 8*S*S)
            test((case, m, "cut size"), max(abs(x), abs(y)) <= 2*GRID)
            data.append((case, m, x, y))
        err = abs(S*x-GRID*f)
        field_error += err
        slope_error += abs(m)*err
        speed_error += abs(8*S*S*y-GRID*g)
    for name, value in (("field", F(field_error, GRID*S)),
                        ("slope", F(slope_error, 8*GRID*S)),
                        ("velocity", F(speed_error, GRID*S*S))):
        test((case, name), value*10**18 <= 1)
    eps = F(2, 10**12)
    for site in (0, 1):
        x0 = F(sum(x*(-1)**((m*site) % 2) for _, m, x, _ in data), GRID)
        v0 = F(8*sum(y*(-1)**((m*site) % 2) for _, m, _, y in data), GRID)
        if site:
            x0 = (1-2*case)*(x0-F(sum(rows[0, 0]), S))
            v0 *= 1-2*case
            test((case, "second displacement"), F(".004")+eps < x0 < F(".009")-eps)
            test((case, "second velocity"), F(".002")+eps < v0 < F(".005")-eps)
        else:
            test((case, "first field"), F(".24")+eps < x0 < F(".28")-eps)
            test((case, "first velocity"), v0 > F(".02")+eps)
    return data


def save(file, names, rows, count):
    assert len(rows) == count
    fields = names.split()
    with (HERE/file).open("w", newline="", encoding="ascii") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(fields)
        for row in rows:
            assert len(row) == len(fields) and all(type(x) is int for x in row)
            writer.writerow(row)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    q, pc, pb, slow, gap = inputs()
    chi = early(slow, gap)
    transfer()
    packing()
    curves = [Curve(seed(q, pc, pb, chi, a)) for a in CASES]
    build(curves, lib.Operator(q), slow, gap)
    data, traces = [], []
    for case, path in enumerate(curves):
        verify(path, case, slow, gap)
        data.extend((case, j, k, m, x) for j in range(2, J+1) for k in range(3)
                    for m, x in zip(MODES, path.rows[j, k]))
        traces.extend(cut(path.rows, case, slow, gap))
    save("shape.csv", "case j k m u", data, 51186)
    save("handoff.csv", "case m field step_velocity", traces, 770)
    print("429 generated two curves and two cuts")
    print("429 misses", MISSES)


if __name__ == "__main__":
    main()
