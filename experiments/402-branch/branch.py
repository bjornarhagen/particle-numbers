"""Propose a finite alternating motion and check its residual from the remote past."""
import argparse
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
M, J, LOW = 224, 22, 96
S = 1 << 160
U = 16*S
S0 = 5 << 96
R = F(1, 2**80)
CUT = 192
W = 2*M+1
MODES = range(-M, M+1)
CORE = range(-LOW, LOW+1, 2)
EVEN = range(-M, M+1, 2)
ODD = range(-M+1, M, 2)


def nearest(a, b):
    return (2*a+b)//(2*b)


def norm(row):
    return sum(map(abs, row))


def conv(a, b):
    c = [0]*(len(a)+len(b)-1)
    nz = [(i, x) for i, x in enumerate(b) if x]
    for i, x in enumerate(a):
        if x:
            for j, y in nz:
                c[i+j] += x*y
    return c


def solve(matrix, rhs):
    """All entries on the grid 1/S. Only the upper triangle is used."""
    n = len(matrix)
    d = len(rhs[0])
    half = S//2
    for k, (pivot, source) in enumerate(zip(matrix, rhs)):
        if not pivot[k]:
            raise ArithmeticError(("zero pivot", k))
        for i in range(k+1, n):
            factor = nearest(S*pivot[i], pivot[k])
            if factor:
                row, b = matrix[i], rhs[i]
                for j in range(i, n):
                    row[j] -= (factor*pivot[j]+half) >> 160
                for j in range(d):
                    b[j] -= (factor*source[j]+half) >> 160
    for i in reversed(range(n)):
        row = matrix[i]
        for j in range(d):
            num = S*rhs[i][j] - sum(row[k]*rhs[k][j] for k in range(i+1, n))
            rhs[i][j] = nearest(num, row[i])
    return rhs


def row_to_field(indices, values):
    out = [0]*W
    for i, (x,) in zip(indices, values):
        out[M+i] = x
    return out


class Operator:
    """Integer numerators for M_q and F(q), with denominators S² and S³."""
    def __init__(self, q):
        self.q = q
        self.rho = conv(q, q[::-1])
        self.square = conv(q, q)

    def entry(self, i, j):
        a = 2*self.rho[2*M+i-j] if abs(i-j) <= 2*M else 0
        b = self.square[2*M+i+j] if abs(i+j) <= 2*M else 0
        return a+b+((i*i-64)*(S*S//64) if i == j else 0)

    def matrix(self, indices, shift=0):
        return [[nearest(self.entry(i, j)+(shift if j == i else 0), S)
                 for j in indices] for i in indices]

    def residual(self):
        out = conv(self.rho, self.q)
        for m, x in zip(MODES, self.q):
            out[3*M+m] += (m*m-64)*(S*S//64)*x
        return out

    def odd_residual(self, p, v):
        out = [2*x+y for x, y in zip(conv(self.rho, p), conv(self.square, p[::-1]))]
        for m, x in zip(MODES, p):
            out[3*M+m] += ((m*m-64)*(S*S//64)+S*v)*x
        return out


def stationary():
    q = [0]*W
    q[M] = q[M+2] = nearest(S, 10)
    for j in range(24):
        factor = (S >> (4*j+1))*comb(2*j, j)
        for k in range(2*j+1):
            val = factor*comb(2*j, k)
            m = M+2*(k-j)
            q[m+2] += val
            q[m] -= val
    for _ in range(10):
        h = Operator(q)
        f = h.residual()
        solutions = solve(h.matrix(EVEN), [[nearest(-f[3*M+i], S*S)] for i in EVEN])
        for m, (c,) in zip(EVEN, solutions):
            q[M+m] += c
    return q


def estimate(q):
    a = sum(q)**2
    b = sum(q[m+M]*(-1 if m % 4 else 1) for m in EVEN)**2
    c = 2*S*S-a-b
    v = (isqrt(4*(a*a-a*c+c*c))-a-c)//(2*S)
    rate = isqrt(v*S+S*S//16)-S//4
    return v, rate


def alternating(op, v):
    indices = [m for m in ODD if m != 1]
    rhs = [[nearest(-op.entry(i, 1), S)] for i in indices]
    field = row_to_field(indices, solve(op.matrix(indices, S*v), rhs))
    field[M+1] = S
    scale = sum(field)
    p = [nearest(S*x, scale) for x in field]
    p[M+1] += S-sum(p)
    return p


BYTES = 67
BASE = 1 << (8*BYTES)
HALF = BASE//2


@lru_cache(maxsize=8)
def offsets(n):
    return HALF*((BASE**n-1)//(BASE-1))


def pack(values):
    assert max(map(abs, values)) <= 2*U
    buf = b"".join((x+HALF).to_bytes(BYTES, "little") for x in values)
    return int.from_bytes(buf, "little")-offsets(len(values))


def unpack(value, n=6*M+1):
    buf = (value+offsets(n)).to_bytes(n*BYTES, "little")
    return [int.from_bytes(buf[i:i+BYTES], "little")-HALF
            for i in range(0, len(buf), BYTES)]


def packing_check():
    assert (J+1)**2*W**2*(2*U)**3 < 1 << 522 < HALF
    for a in ([2*U, -2*U, -5], [-7, -2*U, 2*U, 0]):
        b, c = [-2*U, 1, 2*U], [3, -1]
        direct = conv(conv(a, b), c)
        assert unpack(pack(a)*pack(b)*pack(c), len(direct)) == direct


def curve(op, p, rate):
    """Numerators throughout in units of 1/(16S), including the linear term."""
    rows = [[16*x for x in op.q], [-x for x in p]]
    h = [pack(row) for row in rows]
    rev = [pack(row[::-1]) for row in rows]
    rho = [h[0]*rev[0], h[1]*rev[0]+h[0]*rev[1]]
    for j in range(2, J+1):
        partial = sum(h[t]*rev[j-t] for t in range(1, j))
        cubic = unpack(partial*h[0]+sum(rho[t]*h[j-t] for t in range(1, j)))
        indices = ODD if j % 2 else EVEN
        matrix = op.matrix(indices, j*rate*(j*rate+S//2))
        rhs = [[nearest(-cubic[m+3*M]*S, U**3)] for m in indices]
        row = [16*x for x in row_to_field(indices, solve(matrix, rhs))]
        rows.append(row)
        h.append(pack(row))
        rev.append(pack(row[::-1]))
        rho.append(partial+h[0]*rev[j]+h[j]*rev[0])
    return rows


def cubic_residual(rows, rate):
    a = [pack(row) for row in rows]
    b = [pack(row[::-1]) for row in rows]
    rho = [0]*(2*J+1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            rho[i+j] += x*y
    total = 0
    for j in range(2, 3*J+1):
        out = unpack(sum(a[i]*rho[j-i] for i in range(max(0, j-2*J), min(J, j)+1)))
        if j <= J:
            shift = j*rate*(j*rate+S//2)
            for m, x in zip(MODES, rows[j]):
                out[3*M+m] += (shift+(m*m-64)*(S*S//64))*256*x
        total += norm(out)
    return F(total, U**3)


def column_estimates(op, inverse):
    """Form the low rows of I - L M_q on the entire interacting range."""
    b0 = max(F(norm(column), S) for column in zip(*inverse))
    b0 = max(b0, F(1))
    cols = range(-LOW-2*M, LOW+2*M+1, 2)
    block = [[op.entry(i, j) for j in cols] for i in CORE]
    sums = [0]*len(cols)
    for i, line in zip(CORE, inverse):
        product = [0]*len(cols)
        for x, row in zip(line, block):
            for k, y in enumerate(row):
                product[k] += x*y
        product[(i-cols.start)//2] -= S**3
        for k, y in enumerate(product):
            sums[k] += abs(y)
    rho = op.rho[:]
    rho[2*M] -= S*S
    v0 = F(2*norm(rho)+norm(op.square), S*S)
    k0 = F(max(sums), S**3)+v0/F(64+98**2, 64)
    return b0, k0, v0


def defect(op, inverse):
    f = op.residual()
    low = sum(abs(sum(x*f[3*M+m] for m, x in zip(CORE, line))) for line in inverse)
    tail = sum(F(64*abs(x), 64+m*m) for m, x in enumerate(f, -3*M) if abs(m) > LOW)
    return F(norm(f), S**3), F(low, S**4)+tail/S**3


def truncate(rows, rate):
    field, step = [], []
    errors = [0, 0, 0]
    for m, col in enumerate(zip(*rows), -M):
        f = S0*sum(col)
        g = S0*rate*sum(j*x for j, x in enumerate(col))
        a = b = 0
        if abs(m) <= CUT:
            a, b = nearest(f, U), nearest(g, 8*U*S)
            field.append(a)
            step.append(b)
        errors[0] += abs(a*U-f)
        errors[1] += abs(a*U-f)*abs(m)
        errors[2] += abs(8*U*S*b-g)
    bounds = [F(errors[0], S0*U), F(errors[1], 8*S0*U), F(errors[2], S0*U*S)]
    return field, step, bounds


def constants():
    """Uniform budgets in (4) through (14)."""
    r, E, H, d = R, F(2, 10**19), F(14, 100), F(1, 10**16)
    assert 10**4*(24*r+3*r*r) < F(1, 4)
    assert 4*(4+r)**3 < 500
    assert (2+r)*r < 3*r and F(27, 2)*r+2*r*r < 20*r
    assert F(45, 100)+F(1, 16) > (F(46, 100)+F(1, 4))**2
    assert F(46, 100)+F(1, 16) < (F(48, 100)+F(1, 4))**2
    assert F(45, 100)-F(1, 10**12) > F(44, 100) > F(1, 3)
    assert 3*(2+r)+20 < 29
    assert 3**2+3 <= 4**2 and 1+3*3 <= 10
    assert F(9, 48)+24 < 25 and F(16, 48)+80 < 81
    assert 9+5*4 < 40*(1-5*E)
    tiny = F(1, 10**18)
    assert r < F(1, 10**21) and F(1, 10**21)+40*E/16 < tiny
    assert 4+H+tiny < 5
    assert 85*tiny+20*r*(J*J+F(J, 2))*H < d
    assert 1+H+tiny < F(115, 100)
    assert F(19, 100)-H-tiny > F(49, 1000)
    mu = F(3, 2)
    assert F(1, 48)/mu**2+1/mu < 1
    assert 3*(F(115, 100)+F(1, 256))**2 < 2*(mu**2+F(17, 16))
    assert (mu**2+F(17, 16))/(2*mu)-F(1, 4) == F(41, 48)
    assert 2*F(46, 100)-F(41, 48) > F(1, 16)
    assert 128*d < F(1, 256) and F(49, 1000)-128*d > F(4, 100)
    assert 2*F(46, 100)+F(1, 4) > 1 and 8*128+1 == 1025
    assert 2*tiny+20*r*J*H < 10*tiny
    assert 64*(F(25, 16)+1+F(49, 16)) < 32**2
    assert F(7, 6)*128*d+320*tiny < F(1, 2**45)
    assert 1025*d+30*tiny < F(1, 2**42)
    assert F(1, 2**42)+F(1, 2**45) < F(1, 10**12)


def write(name, header, rows, count):
    with (HERE/name).open("w", newline="", encoding="ascii") as out:
        csvout = csv.writer(out, lineterminator="\n")
        csvout.writerow(header.split())
        n = 0
        for row in rows:
            assert len(row) == len(header.split()) and all(type(x) is int for x in row)
            csvout.writerow(row)
            n += 1
        assert n == count


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("--details", action="store_true")
    details = options.parse_args().details
    packing_check()
    constants()
    misses = []

    def test(name, value, passed):
        if details or not passed:
            print(name, "floor in units of 10^-30", (value*10**30)//1, flush=True)
        if not passed:
            misses.append(name)

    q = stationary()
    op = Operator(q)
    inverse = solve(op.matrix(CORE), [[int(i == j)*S for j in CORE] for i in CORE])
    v, rate = estimate(q)
    p = alternating(op, v)
    write("modes.csv", "m q p v rate",
          ((m, q[M+m], p[M+m], v if m == -M else 0, rate if m == -M else 0)
           for m in MODES), 449)
    write("inverse.csv", "i j b", ((i, j, x) for i, row in zip(CORE, inverse)
                                   for j, x in zip(CORE, row)), 9409)
    assert len(p) == len(q) == W and not any(q[1::2]) and not any(p[::2])
    assert max(map(abs, p+q)) <= 2*S
    assert (v, rate) == estimate(q)
    test("v", F(v, S), 45*S < 100*v < 46*S)
    test("rate", F(rate, S), 46*S < 100*rate < 48*S)
    b0, k0, v0 = column_estimates(op, inverse)
    test("b0", b0, b0 <= 10**4)
    test("k0", k0, 2*k0 <= 1)
    test("q norm", F(norm(q), S), norm(q) <= 4*S)
    raw, adjusted = defect(op, inverse)
    test("F(q)", raw, raw*10**22 <= 1)
    test("L F(q)", adjusted, adjusted*4 <= R)
    slope = (raw+v0*R+3*F(norm(q), S)*R**2+R**3)/2
    test("slope", slope, slope*10**21 < 1)
    a = F(sum(q), S)
    b = F(sum(q[M+m]*(-1 if m % 4 else 1) for m in EVEN), S)
    current = F(sum(m*x for m, x in zip(MODES, q)), 8*S)
    energy = F(44, 7)*(1-F(sum(x*x for x in op.rho), S**4)+500*R)
    test("q(0)", a, F(19, 100)+R < a < F(21, 100)-R)
    test("q(4pi)", b, b < -F(95, 100)-R)
    test("imag derivative", current, current > F(3, 5)+F(1, 10**21))
    test("cell energy", energy, energy < F(5, 4))
    test("p(0)", F(sum(p), S), sum(p) == S)
    test("p norm", F(norm(p), S), norm(p) <= 4*S)
    slope = F(sum(abs(m*x) for m, x in zip(MODES, p)), 8*S)
    test("p slope norm", slope, slope <= 4)
    E = 8*(F(norm(op.odd_residual(p, v)), S**3)+29*R*norm(p)/S)
    test("E", E, E*10**19 <= 2)
    print("402 checked the stationary wave and alternating eigenfield", flush=True)


    rows = curve(op, p, rate)
    assert len(rows) == J+1
    for j, row in enumerate(rows):
        assert len(row) == W and max(map(abs, row)) <= 2*U
        assert all(not x for m, x in zip(MODES, row) if (m-j) % 2)
        if j != 1:
            assert not any(x % 16 for x in row)
    write("curve.csv", "j m u", ((j, m, rows[j][M+m]//16) for j in range(2, J+1)
                                 for m in MODES), 9429)
    size = F(sum(norm(row) for row in rows[1:]), U)
    test("H", size, 100*size < 14)
    error = cubic_residual(rows, rate)
    test("curve residual", error, 10**17*error < 1)
    field, step, bounds = truncate(rows, rate)
    write("handoff.csv", "m field step_velocity",
          ((m, x, y) for m, (x, y) in enumerate(zip(field, step), -CUT)), 385)
    for label, bound in zip(("field", "slope", "velocity"), bounds):
        test("cut error "+label, bound, bound*10**18 <= 1)
    eps = F(1, 10**12)
    f0 = F(sum(field), S0)
    g0 = F(8*sum(step), S0)
    f1 = F(sum(field[::2])-sum(field[1::2]), S0)
    g1 = F(8*(sum(step[::2])-sum(step[1::2])), S0)
    test("field at 0", f0, F(11, 100)+eps < f0 < F(16, 100)-eps)
    test("velocity at 0", g0, g0 < -F(2, 100)-eps)
    test("field at 8pi", f1, F(24, 100)+eps < f1 < F(30, 100)-eps)
    test("velocity at 8pi", g1, g1 > F(2, 100)+eps)
    print("402 checked the curve and cut. Misses", misses)


if __name__ == "__main__":
    main()
