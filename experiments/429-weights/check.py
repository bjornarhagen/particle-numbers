"""Check both cut certificates independently of the solver and the driver."""
import argparse
import hashlib
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


BASE = Path(__file__).resolve().parent
GRID, CUT = 1 << 160, 5 << 96
R = Q(1, 1 << 80)
BITS = 544
MASK = (1 << BITS)-1
INDICES = tuple(range(-224, 225))
KEYS = list(product(range(21), range(3)))
ZERO = (0,)*449
BAD = []


def read(file, names, size, folder=None, digest=None):
    path = BASE/file
    if not path.exists() and folder is not None:
        path = BASE.parent/folder/file
    data = path.read_bytes()
    if digest is not None:
        assert hashlib.sha256(data).hexdigest() == digest
    header, *lines = data.decode("ascii").splitlines()
    assert len(lines) == size and header == names
    rows = [tuple(map(int, s.split(","))) for s in lines]
    assert all(len(row) == names.count(",")+1 for row in rows)
    lines = [header]+[",".join(map(str, row)) for row in rows]
    assert data == ("\n".join(lines)+"\n").encode("ascii")
    return rows


def report(label, value, valid=True):
    if DETAILS or not valid:
        scaled = value*10**30
        print(label, "in 1e-30", scaled//1, -((-scaled)//1), flush=True)
    if not valid:
        BAD.append(label)


def fields():
    alt = read("modes.csv", "m,q,p,v,rate", 449, "402-branch",
               "454305a7fe121e5e5ae2206deccbe0d4b76c571dc46b70369d182dc35073893c")
    shared = read("shared.csv", "m,p_C,v_C,t_C", 449, "427-drift",
                  "beda0acc7dc2efec56a3ae36538a2197063283c3720b8fde18fd6bc3eeb5f0a4")

    q, c, b = [], [], []
    for i, m in enumerate(INDICES):
        ma, x, y, _, _ = alt[i]
        ms, z, _, _ = shared[i]
        assert ma == ms == m
        if i:
            assert not any(alt[i][-2:]+shared[i][-2:])
        assert (x == z == 0 if m % 2 else y == 0)
        q.append(x)
        b.append(y)
        c.append(z)
    for p in (q, b, c):
        assert sum(map(abs, p)) <= 4*GRID
        if p is not q:
            assert sum(p) == GRID and sum(abs(x*i) for i, x in zip(INDICES, p)) <= 32*GRID
    a = Q(sum(q), GRID)
    assert Q(19, 100)+R < a < Q(21, 100)-R
    u = a*a
    v = Q(sum(x*(-1 if m % 4 else 1) for x, m in zip(q, INDICES)), GRID)**2
    for row, w in ((alt[0], 2-u-v), (shared[0], v)):
        y, t = (Q(x, GRID) for x in row[-2:])
        assert Q(45, 100) < y < Q(46, 100) < t < Q(48, 100)
        s = y+(u+w)/2
        assert s > 0 and s*s <= u*u-u*w+w*w < (s+Q(1, GRID))**2
        assert (t+Q(1, 4))**2 <= y+Q(1, 16) < (t+Q(1, 4)+Q(1, GRID))**2
    rate = shared[0][-1]
    return q, c, b, rate, alt[0][-1]-rate


def bounds(rate, diff):
    low, high = Q(46645, 100000), Q(46646, 100000)
    dmin, dmax = Q(172, 10**9), Q(173, 10**9)
    assert (Q(rate, GRID)-low > 20*R and high-Q(rate+diff, GRID) > 20*R)
    assert dmin+40*R < Q(diff, GRID) < dmax-40*R
    mass = Q(9, 8)
    bound = mass*mass+Q(17, 16)
    assert 48*mass**2 > 48*mass+1
    assert 3*(Q(118, 100)+Q(1, 256))**2 < 2*bound < 8
    growth = bound/(2*mass)-Q(1, 4)
    assert growth == Q(113, 144)
    assert 8*8*25*(1+mass**2+(Q(1, 4)+high)**2) < 70**2
    assert 70*2 < 160 and high < Q(1, 2)
    assert 1+Q(7, 10)+Q(49, 200)+Q(343, 6000) > 2
    tiny = Q(1, 2**65)
    assert 100*low > Q(455, 10) and 40000*tiny < 1
    assert 2*low-growth > Q(14, 100)
    assert 32*121 < Q(14, 100)*40000 and 72*11*tiny < Q(7, 100)
    assert 80000*tiny < Q(1, 10**14)
    assert 55*low-45*high > 1600*Q(28, 10000)
    assert Q(1, 5)+Q(2, 3000)*Q(100, 99) < Q(201, 1000)
    assert 1200000 > Q(201, 1000)/dmin+3
    assert Q(1, 5)/dmax-3/low > 1150000

    assert high*2143 < 1000 < low*2144
    assert 2140 < 2143-2 < 2144+2 < 2150
    assert low*9/320 > Q(13, 1000)
    assert Q(13, 1000)*dmin/2000 > Q(1, 10**12)
    assert Q(13, 1000)*dmin*(1-dmax/1000) > Q(1, 10**9)
    assert low*1149999 > Q(7, 10)*750004
    h = Q(0)
    for j in reversed(range(24)):
        h = Q(1, 2*j+1)+h/9
    h *= Q(8, 3)
    tail = Q(9, 49*3**49)
    assert tail < Q(1, 10**23) and h+tail < 3
    x = diff*h/rate
    arg_lo = (Q(diff, GRID)-40*R)*h/(Q(rate, GRID)+20*R)
    arg_hi = (Q(diff, GRID)+40*R)*(h+tail)/(Q(rate, GRID)-20*R)
    assert 0 < arg_lo < x < arg_hi < Q(2, 10**6)
    error = max(x-arg_lo, arg_hi-x)
    assert error < Q(1, 10**21) and error+x**5/120 < Q(1, 10**20)
    chi = Q(1)
    for k in range(4, 0, -1):
        chi = 1-x*chi/k

    H = Q(17, 100)
    step = Q(1, 10**18)
    assert Q(1, 10**21)+Q(31*8, 320)*step+Q(110, 320*100)*step+Q(28*449, GRID) < step
    assert H+step < Q(18, 100)
    assert 20*Q(48, 100)+Q(8, 10**7) < 10
    assert (20*20+4*40)*Q(41, 2) < 12000

    assert H**2*(12+H) < Q(36, 100)
    term = partial = Q(1)
    for i in range(1, 9):
        term *= Q(3, i)
        partial += term
    assert partial > 20 and (Q(75, 2))**3 < 2700*20
    d = Q(1, 10**16)
    assert 10*step+75*step+12000*R*H+Q(36, 100)*2700*dmax**3 < d
    assert 2*low-Q(8, 100) > Q(85, 100) > growth+Q(1, 16)
    assert Q(85, 100)+Q(1, 4) > 1
    assert 128*d < Q(1, 256) and H+step+128*d < Q(18, 100)
    assert (8*128+1+32)*d < Q(1, 10**12)
    assert 2*step+560*R*H < 10*step
    assert Q(25, 16)+1+Q(49, 16) < 16
    full = d*128*Q(14, 9)+320*step
    char = d*1025+30*step
    report("Y at cut", full, full < Q(1, 2**45))
    report("characteristic", char, char < Q(1, 2**42))
    assert char+full/4 < Q(1, 10**12)

    # Smallest signed contributions for all four site and setting combinations.
    base = Q(99997, 100000)
    assert dmax*(100+3/low) < 1-base
    assert base/16 > Q(6, 100) and low*base/16 > Q(27, 1000)
    assert (11*base-9)/320 > Q(6, 1000)
    assert (11*low*base-9*high)/320 > Q(28, 10000)

    for margin, derivative, limit in ((600, 270, 50), (60, 28, 1000)):
        assert Q(1, 2*limit)+H*Q(2, 10**5)+Q(1, 10**12) < Q(margin, 10000)
        assert (Q(48, 100*limit)+H*Q(2004, 10**7)
                + Q(1, 10**12) < Q(derivative, 10000))
    return chi


def encode(row):
    result = 0
    for x in reversed(row):
        assert abs(x) <= 2*GRID
        result = (result << BITS)+x
    return result


def extract(value, size):
    for _ in range(size):
        x = value & MASK
        if x > MASK//2:
            x -= MASK+1
        yield x
        value = (value-x) >> BITS
    assert value == 0


def packing():
    assert 21**2*9*449**2*(2*GRID)**3 < 2**513 < 2**(BITS-1)
    for r in ([2*GRID, -2*GRID, 5], [0, -1, -2*GRID, 2*GRID]):
        out = [0]*(3*len(r)-2)
        for i, j, k in product(range(len(r)), repeat=3):
            out[i+j+k] += r[i]*r[j]*r[-1-k]
        assert list(extract(encode(r)**2*encode(r[::-1]), len(out))) == out


def reconstruction(rows, case, q, pc, pb, chi):
    b = Q(9+2*case, 20)

    def round_grid(x):
        y = (x+Q(1, 2))//1
        assert 2*y-1 <= 2*x < 2*y+1
        return y

    first = [round_grid(((1-b)*c+b*chi*p)/16) for c, p in zip(pc, pb)]
    second = [round_grid(b*chi*p/16) for p in pb]

    full = {(0, 0): q, (0, 1): ZERO, (0, 2): ZERO,
            (1, 0): first, (1, 1): second, (1, 2): ZERO}
    lines = iter(rows)
    for j, k in KEYS:
        if j >= 2:
            part = []
            for m in INDICES:
                a, n, r, f, x = next(lines)
                assert (a, n, r, f) == (case, j, k, m)
                part.append(x)
            full[j, k] = part
    assert next(lines, None) is None
    h = Q(sum(abs(x) for (j, k), layer in full.items() if j for x in layer), GRID)
    report((case, "H"), h, h < Q(17, 100))
    for sign in (1, -1):
        total = 0
        for j in range(2, 21):
            row = full[j, 0]
            total += j*abs(sum(row[::2])+sign*sum(row[1::2]))
        size = Q(total, GRID)
        report((case, "higher terms", sign), size, size < Q(1, 50 if sign == 1 else 1000))
    return full


def check_residual(full, slow, gap, case):
    def differentiate(rows):
        return {(j, k): [(j*slow+k*gap)*x+(k+1)*gap*y
                         for x, y in zip(rows[j, k], rows.get((j, k+1), ZERO))]
                for j, k in KEYS}

    first = differentiate(full)
    second = differentiate(first)
    p = [encode(full[key]) for key in KEYS]
    adj = [encode(full[key][::-1]) for key in KEYS]
    squared = {}
    for i, (j, k) in enumerate(KEYS):
        for r in range(i+1):
            l, h = KEYS[r]
            if k+h <= 2:
                pair = j+l, k+h
                squared[pair] = squared.get(pair, 0)+(1 if r == i else 2)*p[i]*p[r]

    total = 0
    for j, k in product(range(2, 61), range(3)):
        cube = sum(f*squared.get((j-n, k-m), 0) for (n, m), f in zip(KEYS, adj)
                   if n <= j and m <= k)
        for i, value in enumerate(extract(cube, 1345)):
            m = i-672
            if abs(m) <= 224 and j <= 20:
                t = m+224
                value += second[j, k][t]+(GRID//2)*first[j, k][t]
                value += (m*m-64)*full[j, k][t]*(GRID**2//64)
            total += abs(value)
    actual = Q(total, GRID**3)
    report((case, "residual"), actual, actual < Q(1, 10**17))


def handoff(full, table, case, slow, gap):
    assert [row[:2] for row in table] == [(case, m) for m in range(-192, 193)]
    saved = {m: (x, y) for _, m, x, y in table}
    if max(max(abs(x), abs(y)) for x, y in saved.values()) > 2*CUT:
        BAD.append((case, "launch size"))
    df = dx = dg = Q(0)
    for i, m in enumerate(INDICES):
        f, slope, w = 0, 0, 0
        for j in range(20, -1, -1):
            slope += f
            f += full[j, 0][i]
            w += full[j, 1][i]
        value, speed = Q(f, GRID), Q(slow*slope+gap*w, GRID**2)
        x, y = saved.get(m, (0, 0))
        if m in saved:
            assert 2*x-1 <= 2*CUT*value < 2*x+1
            assert 2*y-1 <= CUT*speed/4 < 2*y+1
        change = abs(value-Q(x, CUT))
        df += change
        dx += change*abs(m)/8
        dg += abs(speed-Q(8*y, CUT))

    for name, x in zip(("field", "slope", "speed"), (df, dx, dg)):
        report((case, name), x, x <= Q(1, 10**18))
    q = Q(sum(full[0, 0]), GRID)
    eps = Q(2, 10**12)
    for site in (0, 1):
        f = Q(sum(x*(1-2*((site*m) % 2)) for m, (x, y) in saved.items()), CUT)
        g = Q(sum(y*(1-2*((site*m) % 2)) for m, (x, y) in saved.items()), CUT//8)
        report((case, site, "center"), f)
        report((case, site, "velocity"), g)
        if site:
            s = 1-2*case
            v, u = s*(f-q), s*g
            report((case, "difference"), f-q, Q(4, 1000) < v-eps and v+eps < Q(9, 1000))
            if not Q(2, 1000) < u-eps < u+eps < Q(5, 1000):
                BAD.append((case, "second speed"))
        else:
            if not Q(24, 100) < f-eps < f+eps < Q(28, 100):
                BAD.append((case, "first field"))
            if g-eps <= Q(1, 50):
                BAD.append((case, "first speed"))


def main():
    global DETAILS
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    DETAILS = parser.parse_args().details
    q, pc, pb, slow, gap = fields()
    chi = bounds(slow, gap)
    packing()
    shape = read("shape.csv", "case,j,k,m,u", 51186)
    cuts = read("handoff.csv", "case,m,field,step_velocity", 770)

    for case in (0, 1):
        part = shape[case*25593:(case+1)*25593]
        witness = reconstruction(part, case, q, pc, pb, chi)
        check_residual(witness, slow, gap, case)
        handoff(witness, cuts[case*385:(case+1)*385], case, slow, gap)
    print("429 checked both input modes, 51186 shape rows, full residuals and 770 cut rows")
    print("429 misses", BAD)


if __name__ == "__main__":
    main()
