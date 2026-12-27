"""Build and test witnesses for a single inward two-turn dip."""
import argparse
import importlib.util
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
SRC = HERE/"branch.py"
if not SRC.is_file():
    SRC = HERE.parent/"402-branch"/"branch.py"
SPEC = importlib.util.spec_from_file_location("branch402", SRC)
lib = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(lib)
M, S, S0, U, J, R = 224, 2**160, 5*2**96, 16*2**160, 22, F(1, 2**80)
MODES = range(-M, M+1)
CORE = range(-96, 97)
lib.HERE = HERE
lib.CORE = CORE
lib.EVEN = lib.ODD = MODES


def stationary():
    # A common denominator for the entire seed. Round after summing.
    scale = 1 << (4*79+1)
    seed = [0]*len(MODES)
    seed[M+1] = seed[M+2] = 7*scale
    for j in range(80):
        w = 50*(scale >> (4*j+1))*comb(2*j, j)
        for k in range(2*j+1):
            term = w*comb(2*j, k)
            seed[M+2+k-j] += term
            seed[M+1+k-j] -= term
    q = [lib.nearest(S*x, 50*scale) for x in seed]
    for i in range(10):
        op = lib.Operator(q)
        f = op.residual()
        rhs = [[lib.nearest(-f[3*M+m], S*S)] for m in MODES]
        step = lib.solve(op.matrix(MODES), rhs)
        q = [x+h for x, (h,) in zip(q, step)]
        if i in (0, 4, 9):
            print("417 Newton step", i+1, flush=True)
    return q


def estimate(q):
    a = sum(q)**2
    b = (sum(q[::2])-sum(q[1::2]))**2
    v = (isqrt(4*(a*a-a*b+b*b))-a-b)//(2*S)
    return v, isqrt(v*S+S*S//16)-S//4


def columns(op, inverse):
    b0 = F(max([S]+[lib.norm(col) for col in zip(*inverse)]), S)
    cols = range(-544, 545)
    product_rows = [[op.entry(i, j) for j in cols] for i in CORE]
    sums = [0]*len(cols)
    for i, row in zip(CORE, inverse):
        product = [0]*len(cols)
        for coefficient, line in zip(row, product_rows):
            for k, y in enumerate(line):
                product[k] += coefficient*y
        product[i-cols.start] -= S**3
        for j, x in enumerate(product):
            sums[j] += abs(x)
    rho = op.rho[:]
    rho[2*M] -= S*S
    v0 = F(2*lib.norm(rho)+lib.norm(op.square), S*S)
    return b0, F(max(sums), S**3)+64*v0/(64+97**2), v0


def constants():
    assert (M, S, S0, U, J, R) == (lib.M, lib.S, lib.S0, lib.U, lib.J, lib.R)
    assert lib.MODES == MODES and lib.CUT == 192 and lib.LOW == 96
    assert len(CORE) == 193 and len(MODES) == 449
    assert 96+2*M == 544 and CORE.stop == 97
    assert 10**4*(24*R+3*R**2) < F(1, 4)
    assert 4*(4+R)**3 < 500 and 2 < 2*F(116, 100)
    assert (2+R)*R < 3*R and 9*R+2*R**2 < 20*R
    low, high = F(43, 100), F(44, 100)
    assert F(40, 100)+F(1, 16) > (low+F(1, 4))**2
    assert F(41, 100)+F(1, 16) < (high+F(1, 4))**2
    assert 3*(2+R)+20 < 29 and F(40, 100) > F(1, 3)
    assert 9+3 <= 4**2 and 1+3*3 <= 10
    assert F(9, 48)+24 < 25 and F(16, 48)+80 < 81
    E, H, d = F(2, 10**19), F(14, 100), F(1, 10**16)
    assert 9+5*4 < 40*(1-5*E)
    tiny = F(1, 10**18)
    assert R < F(1, 10**21) and F(1, 10**21)+40*E/16 < tiny
    assert 4+H+tiny < 5 and 2*high < 1
    assert 85*tiny+20*R*(J**2+F(J, 2))*H < d
    assert 1+H+tiny < F(115, 100)
    assert F(27, 100)-H-tiny > F(129, 1000)
    mu = F(9, 8)
    assert F(1, 48)/mu**2+1/mu < 1
    assert 3*(F(115, 100)+F(1, 256))**2 < 2*(mu**2+F(17, 16)) < 8
    assert (mu**2+F(17, 16))/(2*mu)-F(1, 4) == F(113, 144)
    assert 2*low-F(113, 144) > F(1, 16)
    assert 128*d < F(1, 256) and F(129, 1000)-128*d > F(12, 100)
    assert H+tiny+128*d < F(15, 100)
    assert 2*low+F(1, 4) > 1 and 8*128+1 == 1025
    assert 2*tiny+20*R*J*H < 10*tiny
    assert F(7, 4)/mu == F(14, 9)
    assert 64*(F(25, 16)+1+F(49, 16)) < 32**2
    assert F(14, 9)*128*d+320*tiny < F(1, 2**45)
    assert 1025*d+30*tiny < F(1, 2**42)
    assert F(1, 2**42)+F(1, 2**45) < F(1, 10**12)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details
    constants()
    lib.packing_check()
    misses = []

    def test(name, value, passed):
        if details or not passed:
            print(name, "floor in units of 10^-30", (value*10**30)//1, flush=True)
        if not passed:
            misses.append(name)

    q = stationary()
    op = lib.Operator(q)
    inverse = lib.solve(op.matrix(CORE), [[S*int(i == j) for j in CORE] for i in CORE])
    v, rate = estimate(q)
    # This solver omits row and column 1. Its index set now includes all modes.
    p = lib.alternating(op, v)
    assert len(p) == len(q) == len(MODES) and max(map(abs, p+q)) <= 2*S
    lib.write("modes.csv", "m q p v rate",
              ((m, q[M+m], p[M+m], v if m == -M else 0, rate if m == -M else 0)
               for m in MODES), 449)
    lib.write("inverse.csv", "i j b", ((i, j, x) for i, row in zip(CORE, inverse)
                                       for j, x in zip(CORE, row)), 37249)

    b0, k0, v0 = columns(op, inverse)
    test("b0", b0, b0 <= 10**4)
    test("k0", k0, 2*k0 <= 1)
    test("q norm", F(lib.norm(q), S), lib.norm(q) <= 4*S)
    raw, adjusted = lib.defect(op, inverse)
    test("F(q)", raw, raw*10**22 <= 1)
    test("L F(q)", adjusted, adjusted*4 <= R)
    derivative = (raw+v0*R+3*F(lib.norm(q), S)*R**2+R**3)/2
    test("slope error", derivative, derivative*10**21 < 1)
    a = F(sum(q), S)
    b = F(sum(q[::2])-sum(q[1::2]), S)
    slope = F(sum(m*x for m, x in zip(MODES, q)), 8*S)
    energy = F(88, 7)*(1-F(sum(x*x for x in op.rho), S**4)+500*R)
    test("q(0)", a, F(27, 100)+R < a < F(29, 100)-R)
    test("q(8pi)", b, b > F(96, 100)+R)
    test("imag derivative", slope, slope > F(3, 5)+F(1, 10**21))
    test("energy bound", energy, energy < 2)
    test("v", F(v, S), 40*S < 100*v < 41*S)
    test("rate", F(rate, S), 43*S < 100*rate < 44*S)
    test("p(0)", F(sum(p), S), sum(p) == S)
    test("p norm", F(lib.norm(p), S), lib.norm(p) <= 4*S)
    ps = F(sum(abs(m*x) for m, x in zip(MODES, p)), 8*S)
    test("p slope norm", ps, ps <= 4)
    # Both this residual and its 402 implementation include every Fourier row.
    E = 8*(F(lib.norm(op.odd_residual(p, v)), S**3)+29*R*lib.norm(p)/S)
    test("E", E, E*10**19 <= 2)
    print("417 verified the proposed dip and mode. Misses", misses, flush=True)


    rows = lib.curve(op, p, rate)
    assert len(rows) == J+1 and rows[:2] == [[16*x for x in q], [-x for x in p]]
    for j, row in enumerate(rows):
        assert len(row) == len(MODES) and max(map(abs, row)) <= 2*U
        if j != 1:
            assert all(x % 16 == 0 for x in row)
    lib.write("curve.csv", "j m u", ((j, m, rows[j][M+m]//16) for j in range(2, J+1)
                                     for m in MODES), 9429)
    h = F(sum(lib.norm(row) for row in rows[1:]), U)
    test("H", h, 100*h < 14)
    error = lib.cubic_residual(rows, rate)
    test("curve residual", error, 10**17*error < 1)
    field, speed, bounds = lib.truncate(rows, rate)
    lib.write("handoff.csv", "m field step_velocity",
              ((m, x, y) for m, (x, y) in enumerate(zip(field, speed), -192)), 385)
    for name, value in zip(("field", "slope", "velocity"), bounds):
        test("cut error "+name, value, value*10**18 <= 1)
    eps = F(1, 10**12)
    f0 = F(sum(field), S0)
    g0 = F(8*sum(speed), S0)
    f1 = F(sum(field[::2])-sum(field[1::2]), S0)
    test("field at 0", f0, F(19, 100)+eps < f0 < F(24, 100)-eps)
    test("velocity at 0", g0, g0 < -F(18, 1000)-eps)
    test("field at 8pi", f1, f1 > F(9, 10)+eps)
    print("417 checked the curve and cut. Misses", misses)


if __name__ == "__main__":
    main()
