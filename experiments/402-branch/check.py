"""Audit the stationary point, growing mode, polynomial residual and cut from tables."""
import argparse
from fractions import Fraction as Q
from pathlib import Path


BASE = Path(__file__).resolve().parent
S, M, DEG = 2**160, 224, 22
N = 16*S
G = 5*2**96
R = Q(1, 2**80)
INDEX = range(-224, 225)
LOW = range(-96, 97, 2)
CUT = range(-192, 193)
BAD = []
DETAILS = False


def read(name, headings, length):
    content = (BASE/name).read_bytes()
    lines = content.decode("ascii").splitlines()
    assert len(lines) == 1+length and lines[0] == headings
    rows = []
    for line in lines[1:]:
        values = tuple(int(s) for s in line.split(","))
        assert len(values) == headings.count(",")+1
        assert line == ",".join(map(str, values))
        rows.append(values)
    assert content == ("\n".join(lines)+"\n").encode("ascii")
    return rows


def measure(name, value, valid):
    if DETAILS or not valid:
        a = value*10**30
        print(name, "in 10^-30", a//1, -((-a)//1), flush=True)
    if not valid:
        BAD.append(name)


def size(f):
    return sum(abs(x) for x in f.values())


def multiply(f, g):
    out = {}
    for j, x in f.items():
        if x:
            for k, y in g.items():
                if y:
                    out[j+k] = out.get(j+k, 0)+x*y
    return out


def conjugate(f):
    return {-k: v for k, v in f.items()}


def load_witnesses():
    modes = read("modes.csv", "m,q,p,v,rate", 449)
    mat = read("inverse.csv", "i,j,b", 9409)
    coeffs = read("curve.csv", "j,m,u", 9429)
    cut = read("handoff.csv", "m,field,step_velocity", 385)
    assert [row[0] for row in modes] == list(INDEX)
    assert [row[0] for row in cut] == list(CUT)
    assert [row[:2] for row in mat] == [(i, j) for i in LOW for j in LOW]
    assert [row[:2] for row in coeffs] == [(j, m) for j in range(2, DEG+1) for m in INDEX]
    assert all(row[3:] == (0, 0) for row in modes[1:])
    v, rate = modes[0][3:]
    q, p = {}, {}
    for m, a, b, _, _ in modes:
        assert max(abs(a), abs(b)) <= 2*S
        assert not (a if m % 2 else b)
        q[m], p[m] = a, b
    inv = {i: {} for i in LOW}
    for i, j, x in mat:
        inv[i][j] = x
    rows = [{m: 16*q[m] for m in INDEX}, {m: -p[m] for m in INDEX}]
    rows.extend({} for j in range(2, DEG+1))
    for j, m, u in coeffs:
        assert abs(u) <= 2*S and (not u or (m-j) % 2 == 0)
        rows[j][m] = 16*u
    assert all(list(f) == list(INDEX) for f in rows)
    return q, p, v, rate, inv, rows, cut


def apply_block(inv, h):
    return {i: sum(a*h.get(j, 0) for j, a in row.items()) for i, row in inv.items()}


def even_estimates(q, inv):
    sq = multiply(q, q)
    power = multiply(q, conjugate(q))
    p4 = Q(sum(a*a for a in power.values()), S**4)
    diff = dict(power)
    diff[0] = diff.get(0, 0)-S*S
    v0 = Q(2*size(diff)+size(sq), S**2)
    b = Q(max([S]+[sum(abs(inv[i][j]) for i in LOW) for j in LOW]), S)
    measure("B", b, b <= 10000)
    assert max(LOW)+2*M == 544
    worst = 0
    for j in range(-544, 545, 2):
        # Apply M_q to exp(ijx/8) before projecting onto the low block.
        proj = {m: 2*power.get(m-j, 0)+sq.get(m+j, 0) for m in LOW}
        if j in proj:
            proj[j] += S**2*(j*j-64)//64
        col = apply_block(inv, proj)
        if j in col:
            col[j] -= S**3
        worst = max(worst, size(col))
    k = Q(worst, S**3)+v0/(1+Q(98, 8)**2)
    measure("K", k, k <= Q(1, 2))
    magnitude = Q(size(q), S)
    measure("q norm", magnitude, magnitude <= 4)

    res = multiply(sq, conjugate(q))
    for j, x in q.items():
        res[j] = res.get(j, 0)+S**2*x*(j*j-64)//64
    assert all(abs(j) <= 3*M and (j % 2 == 0 or not x) for j, x in res.items())
    fre = Q(size(res), S**3)
    adj = Q(size(apply_block(inv, res)), S**4)
    for j, x in res.items():
        if j not in LOW:
            adj += Q(abs(x), S**3)/(1+Q(j, 8)**2)
    measure("F(q)", fre, fre <= Q(1, 10**22))
    measure("L F(q)", adj, adj <= R/4)
    lip = b*(6*magnitude*R+3*R**2)
    measure("nonlinear Lipschitz", lip, lip < Q(1, 4))
    der = (fre+R*(v0+R*(3*magnitude+R)))/2
    measure("q derivative error", der, der < Q(1, 10**21))
    assert 4*(4+R)**3 < 500
    energy = Q(44, 7)*(1-p4+500*R)
    measure("energy bound", energy, energy < Q(5, 4))
    q0 = Q(sum(q.values()), S)
    q1 = Q(sum(x*(1-2*((j//2) % 2)) for j, x in q.items()), S)
    im = Q(sum(m*x for m, x in q.items()), 8*S)
    measure("q at first center", q0, Q(19, 100) < q0-R and q0+R < Q(21, 100))
    measure("q at half cell", q1, q1+R < -Q(19, 20))
    measure("slope at center", im, im-Q(1, 10**21) > Q(3, 5))
    return q0**2, 2-q0**2-q1**2


def odd_estimates(q, p, a, c, vv, ll):
    v = Q(vv, S)
    l = Q(ll, S)
    u = v+(a+c)/2
    assert u >= 0 and u*u <= a*a-a*c+c*c < (u+Q(1, S))**2
    t = l+Q(1, 4)
    assert t >= 0 and t*t <= v+Q(1, 16) < (t+Q(1, S))**2
    measure("v", v, Q(45, 100) < v < Q(46, 100))
    measure("rate", l, Q(46, 100) < l < Q(48, 100))
    assert (2+R)*R < 3*R and (3+6)*R*Q(3, 2)+Q(2, S) < 20*R
    assert Q(46, 100)*(Q(46, 100)+Q(1, 2)) < Q(45, 100)
    assert Q(48, 100)*(Q(48, 100)+Q(1, 2)) > Q(46, 100)
    measure("normalization", Q(sum(p.values()), S), sum(p.values()) == S)
    measure("p norm", Q(size(p), S), size(p) <= 4*S)
    sl = Q(sum(abs(k*x) for k, x in p.items()), 8*S)
    measure("p slope", sl, sl <= 4)
    term1 = multiply(multiply(p, q), conjugate(q))
    term2 = multiply(multiply(q, q), conjugate(p))
    acc = 0
    for m in range(-3*M, 3*M+1):
        num = 2*term1.get(m, 0)+term2.get(m, 0)
        num += p.get(m, 0)*S*((m*m-64)*(S//64)+vv)
        acc += abs(num)
    e = 8*(Q(acc, S**3)+29*R*Q(size(p), S))
    measure("E", e, e <= Q(2, 10**19))
    assert 3*(2+R)+20 < 29 and Q(45, 100)-Q(1, 10**12) > Q(44, 100)
    assert Q(100, 44) < 3 and 3+9 < 16 and 1+3*3 <= 10
    assert Q(3**2, 48)+2*3*4 < 5**2 and Q(4**2, 48)+2*4*10 < 9**2
    assert (9+5*4) < 40*(1-5*Q(2, 10**19))


BITS = 544
MASK = 2**BITS-1


def encode(a):
    v = 0
    for x in reversed(a):
        assert abs(x) <= 32*S
        v = (v << BITS)+x
    return v


def extract(value, count):
    for _ in range(count):
        d = value & MASK
        if d > MASK//2:
            d -= MASK+1
        yield d
        value = (value-d) >> BITS
    assert value == 0


def check_base():
    assert 23**2*449**2*(32*S)**3 < 2**522 < 2**(BITS-1)
    for a in ([0, -32*S, 5, 32*S], [7, 32*S, -32*S]):
        b, c = [3, -32*S], [32*S, 7, -2]
        want = [0]*(len(a)+len(b)+len(c)-2)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                for k, z in enumerate(c):
                    want[i+j+k] += x*y*z
        assert list(extract(encode(a)*encode(b)*encode(c), len(want))) == want


def bound_curve(rows, rate):
    check_base()
    h = Q(sum(size(row) for row in rows[1:]), N)
    measure("H", h, h < Q(7, 50))
    a = [encode(list(row.values())) for row in rows]
    adj = [encode([row[-m] for m in INDEX]) for row in rows]
    sq = [0]*(2*DEG+1)
    for i, x in enumerate(a):
        for j in range(i):
            sq[i+j] += 2*x*a[j]
        sq[2*i] += x*x
    total = 0
    for j in range(2, 3*DEG+1):
        product = sum(y*sq[j-k] for k, y in enumerate(adj) if 0 <= j-k <= 2*DEG)
        for m, num in enumerate(extract(product, 6*M+1), -3*M):
            if j <= DEG and m in INDEX:
                u = rows[j][m]
                alpha = 16*rate*j
                num += u*(alpha*(alpha+N//2)+(m*m-64)*(N*N//64))
            total += abs(num)
    measure("residual on degrees 2 to 66", Q(total, N**3), 10**17*total < N**3)


def propagated_bounds():
    e = Q(2, 10**19)
    h = Q(7, 50)
    tiny = Q(1, 10**18)
    assert R < Q(1, 10**21) and Q(1, 10**21)+40*e/16 < tiny
    assert 4+h+tiny < 5
    d = Q(1, 10**16)
    assert Q(1, 10**17)+75*tiny+20*R*(DEG**2+DEG//2)*h < d
    hi = Q(115, 100)
    lo = Q(49, 1000)
    assert 1+h+tiny < hi and Q(19, 100)-h-tiny > lo
    mu = Q(3, 2)
    assert 1/(48*mu**2)+1/mu < 1
    force = mu**2+Q(17, 16)
    assert 3*(hi+Q(1, 256))**2 < 2*force
    alpha = force/(2*mu)-Q(1, 4)
    assert alpha == Q(41, 48) and 2*Q(46, 100)-alpha > Q(1, 16)
    y = 128*d
    assert y < Q(1, 256) and lo-y > Q(1, 25)
    k = 8*y+d
    assert k == 1025*d and 2*Q(46, 100)+Q(1, 4) > 1
    assert tiny+Q(48, 100)*tiny+20*R*DEG*h < 10*tiny
    assert 8**2*(Q(5, 4)**2+1+Q(7, 4)**2) < 32**2
    y = y*Q(7, 6)+32*10*tiny
    k += 3*10*tiny
    assert k+y/4 < Q(1, 10**12) and y < Q(1, 10**12)
    measure("Y at cut", y, y < Q(1, 2**45))
    measure("characteristics at cut", k, k < Q(1, 2**42))


def handoff(rows, rate, table):
    saved = {m: (x, y) for m, x, y in table}
    d0 = d1 = d2 = Q(0)
    for m in INDEX:
        value, slope = 0, 0
        for layer in reversed(rows):
            slope += value
            value += layer[m]
        f = Q(value, N)
        g = Q(slope*rate, S*N)
        x, y = saved.get(m, (0, 0))
        if m in saved:
            assert 2*x-1 <= 2*G*f < 2*x+1
            assert 2*y-1 <= G*g/4 < 2*y+1
        change = abs(f-Q(x, G))
        d0 += change
        d1 += abs(m)*change/8
        d2 += abs(g-Q(8*y, G))
    for name, value in zip(("field cut", "derivative cut", "velocity cut"), (d0, d1, d2)):
        measure(name, value, value <= Q(1, 10**18))
    eps = Q(1, 10**12)
    for i, (a, b) in enumerate(((11, 16), (24, 30))):
        f = Q(sum(x*(1-2*(i*m % 2)) for m, x, y in table), G)
        g = Q(sum(8*y*(1-2*(i*m % 2)) for m, x, y in table), G)
        measure(f"center {i} field", f, f-eps > Q(a, 100) and f+eps < Q(b, 100))
        measure(f"center {i} velocity", g, (2*i-1)*g-eps > Q(2, 100))


def main():
    global DETAILS
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    DETAILS = parser.parse_args().details
    q, p, v, rate, inv, rows, cut = load_witnesses()
    a, c = even_estimates(q, inv)
    odd_estimates(q, p, a, c, v, rate)
    bound_curve(rows, rate)
    propagated_bounds()
    handoff(rows, rate, cut)
    print("402 checked all four tables and the full residual. Misses", BAD)


if __name__ == "__main__":
    main()
