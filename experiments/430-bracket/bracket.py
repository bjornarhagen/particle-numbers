"""Continue two certified waves and test their windings at times 20 and 24."""
import csv
import hashlib
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
if not (HERE/"oneleft.py").is_file():
    sys.path.insert(0, str(HERE.parent/"395-oneleft"))
import series
import oneleft


GRID = 2**96
S = 5*GRID
M, K = 192, 256
SCALE = 10**18
DIGEST = "c29054abc59fd1ba6ba707bf9d0a50c3f7adcb9c8ced7dab66b0ed5e8533c1c6"


def starts():
    source = HERE/"handoff.csv"
    if not source.is_file():
        source = HERE.parent/"429-weights"/source.name
    assert hashlib.sha256(source.read_bytes()).hexdigest() == DIGEST
    with source.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == ["case", "m", "field", "step_velocity"]
        for case in range(2):
            field, speed = [], []
            for k in range(-M, M+1):
                i, m, a, b = map(int, next(rows))
                assert (i, m) == (case, k) and max(abs(a), abs(b)) <= 2*S
                field.append(a)
                speed.append(b)
            yield case, field, speed
        assert next(rows, None) is None


def down(x):
    return (SCALE*x)//1


def up(x):
    return -down(-x)


def plus_root(b, q, ceiling=False):
    """Round SCALE*(b+sqrt(q)) using the denominator of b for both terms."""
    d = b.denominator
    target = q*(SCALE*d)**2
    n = isqrt(target//1)
    value = SCALE*b.numerator+n
    if ceiling:
        return -(-(value+(n*n != target))//d)
    return value//d


def sample(field, m, x, y, d):
    """Sum opposite frequencies over S*d**M and keep the rotation at exponent m."""
    den = d**M
    a, b = den, 0
    u, v = den*field[M], 0
    for k in range(1, M+1):
        a, b = (a*x-b*y)//d, (a*y+b*x)//d
        u += a*(field[M+k]+field[M-k])
        v += b*(field[M+k]-field[M-k])
        if k == m:
            c, s = a, b
    return u, v, S*den, u*c+v*s, S*den*den


def geometry(field, m):
    vertices = []
    pn = rn = None
    for r in range(4):
        for j in range(K):
            x, y, d = K*K-j*j, 2*K*j, K*K+j*j
            for _ in range(r):
                x, y = -y, x
            assert x*x+y*y == d*d
            u, v, den, dot, denp = sample(field, m, x, y, d)
            if pn is None or dot*pd < pn*denp:
                pn, pd = dot, denp
            magnitude = u*u+v*v
            if rn is None or magnitude*rd < rn*den*den:
                rn, rd = magnitude, den*den
            vertices.append((u, v))
    w = 0
    for (x, y), (u, v) in zip(vertices, vertices[1:]+vertices[:1]):
        if y <= 0 < v and x*v > y*u:
            w += 1
        if v <= 0 < y and x*v < y*u:
            w -= 1
    return F(pn, pd), F(rn, rd), w


def radius(field, l):
    return F(sum(abs(k-l)*abs(x) for k, x in enumerate(field, -M)), S)


def margins(case, step, field, velocity, error, valid, misses):
    m = 2-case
    y = F(error, GRID)
    _, ref = oneleft.terminal(field, velocity)
    upper = plus_root(ref+4*y*y, 16*y*y*ref, True)
    d0, dm = radius(field, 0), radius(field, m)
    dot, length2, winding = geometry(field, m)
    p = down(dot-dm/K-y)
    lost = 2*d0/K+y
    h = plus_root(-lost, length2)
    if length2 <= lost**2:
        winding = 99
    initial = down(F(sum(field), S)-y)
    target = (29, 10)[case]*10**16
    tests = {
        "valid": valid,
        "small": 1000*error < GRID,
        "projection": p > target,
        "polygon": h > target,
        "sign": initial > 0,
        "turns": winding == m,
        "energy": upper < (185, 104)[case]*10**16,
    }
    misses.extend((case, step, key) for key, ok in tests.items() if not ok)
    print("430", case, step, "valid", valid, "error96", error, "p18", p, "h18", h,
          "turns", winding, "energy18", upper, flush=True)
    return (case, step, m, error, up(d0), up(dm), down(dot), plus_root(F(0), length2),
            p, h, initial, up(ref), upper, winding)


def write(name, header, data):
    with (HERE/name).open("w", encoding="ascii", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    oneleft.constants()
    records, endpoints, cuts, misses = [], [], [], []
    for case, field, speed in starts():
        coarse = refined = 2**51
        first = second = True
        for n in range(1, 193):
            w, cubic, density = series.propose(field, speed)
            assert w[0] == field and w[1] == speed
            row = oneleft.ledger(n, w, cubic, density, coarse, refined)
            records.append((case, *row))
            cap, coarse, refined = row[-3:]
            if first and (cap != 1 or 256*coarse >= GRID):
                first = False
                misses.append((case, n, "coarse"))
            if second and (not cap or 256*refined >= GRID):
                second = False
                misses.append((case, n, "refined"))
            field = list(map(sum, zip(*w)))
            speed = [sum(a*x for a, x in enumerate(col)) for col in zip(*w)]
            if n in (160, 192):
                velocity = [8*v for v in speed]
                endpoints.extend((case, n, k, x, u)
                                 for k, (x, u) in enumerate(zip(field, velocity), -M))
                bounds = ([coarse] if first else [])+([refined] if second else [])
                error = min(bounds or [coarse, refined])
                cuts.append(margins(case, n, field, velocity, error, bool(bounds), misses))
            if n % 32 == 0:
                print("430 case", case, "step", n, flush=True)

    assert len(records) == 384 and len(endpoints) == 1540 and len(cuts) == 4
    write("steps.csv", "case n b v e0 e1 e2 j cap coarse96 refined96", records)
    write("endpoint.csv", "case n k field velocity", endpoints)
    write("margins.csv", "case n m y96 d0 dm proj length p h start ref upper winding", cuts)
    print("430 misses", misses)


if __name__ == "__main__":
    main()
