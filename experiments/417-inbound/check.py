"""Audit all four tables for the inward two-turn motion on the full ring."""
import argparse
import importlib.util
from fractions import Fraction as Q
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"check402.py"
if not SOURCE.is_file():
    SOURCE = ROOT.parent/"402-branch"/"check.py"
SPEC = importlib.util.spec_from_file_location("check402", SOURCE)
verify = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(verify)
verify.BASE = ROOT
S = 1 << 160
G = 5 << 96
R = Q(1, 2**80)
ALL = range(-224, 225)
LOW = range(-96, 97)
CUT = range(-192, 193)
test = verify.measure


def read_tables():
    assert (S, G, R, ALL, CUT) == (verify.S, verify.G, verify.R, verify.INDEX, verify.CUT)
    assert verify.N == 16*S and verify.M == 224 and verify.DEG == 22
    freq = verify.read("modes.csv", "m,q,p,v,rate", 449)
    matrix = verify.read("inverse.csv", "i,j,b", 37249)
    poly = verify.read("curve.csv", "j,m,u", 9429)
    final = verify.read("handoff.csv", "m,field,step_velocity", 385)
    assert [m for m, *_ in freq] == list(ALL)
    assert [m for m, *_ in final] == list(CUT)
    assert [r[:2] for r in matrix] == [(i, j) for i in LOW for j in LOW]
    assert [r[:2] for r in poly] == [(j, m) for j in range(2, 23) for m in ALL]
    q, p = {}, {}
    for m, a, b, v, l in freq:
        assert max(abs(a), abs(b)) <= 2*S
        if m != -224:
            assert v == l == 0
        q[m], p[m] = a, b
    inv = {i: {} for i in LOW}
    for i, j, x in matrix:
        inv[i][j] = x
    layers = [{m: 16*q[m] for m in ALL}, {m: -p[m] for m in ALL}]
    layers.extend({} for _ in range(21))
    for j, m, x in poly:
        assert abs(x) <= 2*S
        layers[j][m] = 16*x
    assert all(list(row) == list(ALL) for row in layers)
    return q, p, freq[0][3], freq[0][4], inv, layers, final


def dip(q, inv):
    sq = verify.multiply(q, q)
    adj = verify.conjugate(q)
    density = verify.multiply(adj, q)
    fourth = Q(sum(c*c for c in density.values()), S**4)
    difference = dict(density)
    difference[0] = difference.get(0, 0)-S**2
    potential = Q(2*verify.size(difference)+verify.size(sq), S**2)
    b = Q(max([S]+[sum(abs(inv[i][j]) for i in LOW) for j in LOW]), S)
    test("inverse norm", b, b <= 10**4)

    assert max(LOW)+2*max(ALL) == 544 and LOW.stop == 97
    worst = 0
    for j in range(-544, 545):
        col = {i: 2*density.get(i-j, 0)+sq.get(i+j, 0) for i in LOW}
        if j in col:
            col[j] += (S*S//64)*(j*j-64)
        result = verify.apply_block(inv, col)
        if j in result:
            result[j] -= S**3
        worst = max(worst, verify.size(result))
    k = Q(worst, S**3)+potential/(1+Q(97, 8)**2)
    test("inverse defect", k, k <= Q(1, 2))


    size = Q(verify.size(q), S)
    test("q norm", size, size <= 4)
    f = verify.multiply(sq, adj)
    for m, x in q.items():
        f[m] = f.get(m, 0)+x*(m*m-64)*(S*S//64)
    assert all(abs(m) <= 672 for m in f)
    raw = Q(verify.size(f), S**3)
    preconditioned = Q(verify.size(verify.apply_block(inv, f)), S**4)
    for m, x in f.items():
        if m not in LOW:
            preconditioned += Q(abs(x), S**3)/(1+Q(m, 8)**2)
    test("F(q)", raw, raw <= Q(1, 10**22))
    test("L F(q)", preconditioned, preconditioned <= R/4)
    lip = b*R*(6*size+3*R)
    test("nonlinear Lipschitz", lip, lip < Q(1, 4))
    dx = (raw+R*(potential+R*(3*size+R)))/2
    test("q derivative error", dx, dx < Q(1, 10**21))
    assert 4*(4+R)**3 < 500 and 2 < 2*Q(116, 100)
    cost = Q(88, 7)*(1-fourth+500*R)
    test("energy bound", cost, cost < 2)
    first = Q(sum(q.values()), S)
    other = Q(sum((1-2*(m % 2))*x for m, x in q.items()), S)
    deriv = Q(sum(x*m for m, x in q.items()), 8*S)
    test("q at zero", first, Q(27, 100) < first-R and first+R < Q(29, 100))
    test("q at 8pi", other, other-R > Q(24, 25))
    test("imaginary derivative", deriv, deriv-Q(1, 10**21) > Q(3, 5))
    return first**2, other**2


def mode(q, p, a, b, vv, ll):
    v, l = Q(vv, S), Q(ll, S)
    step = Q(1, S)
    w = v+(a+b)/2
    assert w >= 0 and w**2 <= a*a-a*b+b*b < (w+step)**2
    w = l+Q(1, 4)
    assert w >= 0 and w**2 <= v+Q(1, 16) < (w+step)**2
    test("v", v, Q(2, 5) < v < Q(41, 100))
    test("rate", l, Q(43, 100) < l < Q(11, 25))
    assert (2+R)*R < 3*R and (3+3)*R*Q(3, 2)+2*step < 20*R
    assert Q(43, 100)*(Q(43, 100)+Q(1, 2)) < Q(2, 5)
    assert Q(11, 25)*(Q(11, 25)+Q(1, 2)) > Q(41, 100)
    test("normalization", Q(sum(p.values()), S), sum(p.values()) == S)
    norm = Q(verify.size(p), S)
    slope = Q(sum(abs(m*x) for m, x in p.items()), 8*S)
    test("p norm", norm, norm <= 4)
    test("p derivative norm", slope, slope <= 4)

    c1 = verify.multiply(verify.multiply(p, q), verify.conjugate(q))
    c2 = verify.multiply(verify.multiply(q, q), verify.conjugate(p))
    full = 0
    for n in range(-672, 673):
        x = 2*c1.get(n, 0)+c2.get(n, 0)
        x += S*p.get(n, 0)*((n*n-64)*(S//64)+vv)
        full += abs(x)
    E = 8*(Q(full, S**3)+29*R*norm)
    test("E", E, E <= Q(2, 10**19))
    assert 3*(2+R)+20 < 29 and Q(5, 2) < 3
    assert 3+9 < 4**2 and 1+3*3 <= 10
    assert Q(3**2, 48)+2*3*4 < 5**2 and Q(4**2, 48)+2*4*10 < 9**2
    assert 9+5*4 < 40*(1-5*Q(2, 10**19))


def bounds():
    tiny = Q(1, 10**18)
    assert R < Q(1, 10**21) and Q(1, 10**21)+40*Q(2, 10**19)/16 < tiny
    h = Q(7, 50)
    d = Q(1, 10**16)
    assert 4+h+tiny < 5 and 2*Q(11, 25) < 1
    assert Q(1, 10**17)+75*tiny+20*R*(22**2+11)*h < d
    lo, hi = Q(129, 1000), Q(23, 20)
    assert Q(27, 100)-h-tiny > lo and 1+h+tiny < hi
    mass = Q(9, 8)
    force = mass**2+Q(17, 16)
    assert 1/(48*mass**2)+1/mass < 1
    assert 3*(hi+Q(1, 256))**2 < 2*force
    assert Q(17, 16)+3*(hi+Q(1, 256))**2 < 8
    growth = force/(2*mass)-Q(1, 4)
    assert growth == Q(113, 144)
    assert 2*Q(43, 100)-growth > Q(1, 16)
    y = 128*d

    assert y < Q(1, 256) and lo-y > Q(3, 25) and h+tiny+y < Q(3, 20)
    char = d+8*y
    assert char == 1025*d and 2*Q(43, 100)+Q(1, 4) > 1
    assert tiny+Q(11, 25)*tiny+20*R*22*h < 10*tiny
    change = Q(7, 4)/mass
    assert change == Q(14, 9)
    assert 8**2*(Q(5, 4)**2+1+Q(7, 4)**2) < 32**2
    y = y*change+32*10*tiny
    char += 3*10*tiny
    assert char+y/4 < Q(1, 10**12) and y < Q(1, 10**12)
    test("Y at cut", y, y < Q(1, 2**45))
    test("characteristics at cut", char, char < Q(1, 2**42))


def cut(rows, rate, table):
    data = {m: (x, y) for m, x, y in table}
    d0 = d1 = d2 = Q(0)
    for m in ALL:
        total, slope = 0, 0
        for row in reversed(rows):
            slope += total
            total += row[m]
        f = Q(total, 16*S)
        g = Q(slope*rate, 16*S**2)
        a, b = data.get(m, (0, 0))
        if m in data:
            assert 2*a-1 <= 2*G*f < 2*a+1
            assert 2*b-1 <= G*g/4 < 2*b+1
        gap = abs(f-Q(a, G))
        d0 += gap
        d1 += abs(m)*gap/8
        d2 += abs(g-Q(8*b, G))
    for name, val in zip(("field cut", "derivative cut", "velocity cut"), (d0, d1, d2)):
        test(name, val, val <= Q(1, 10**18))
    eps = Q(1, 10**12)
    a = Q(sum(x for m, x, _ in table), G)
    g = Q(8*sum(y for m, _, y in table), G)
    b = Q(sum((1-2*(m % 2))*x for m, x, _ in table), G)
    test("first center field", a, Q(19, 100) < a-eps and a+eps < Q(6, 25))
    test("first center velocity", g, g+eps < -Q(9, 500))
    test("other center field", b, b-eps > Q(9, 10))


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify.DETAILS = parser.parse_args().details
    q, p, vv, ll, inv, rows, table = read_tables()
    a, b = dip(q, inv)
    mode(q, p, a, b, vv, ll)
    verify.bound_curve(rows, ll)
    bounds()
    cut(rows, ll, table)
    print("417 verified all four tables and the full residual. Misses", verify.BAD)


if __name__ == "__main__":
    main()
