"""Audit step bounds and both winding tests. Use --details to certify every step."""
import argparse
import csv
import hashlib
import importlib.util
from fractions import Fraction as Q
from math import lcm
from pathlib import Path


DIR = Path(__file__).resolve().parent
OLD = DIR.parent/"395-oneleft"
S = 5 << 96
UNIT = Q(1, 1 << 96)
U = 10**18
CASES = (0, 1)
MODES = range(-192, 193)
CUTS = [(i, n) for i in CASES for n in (160, 192)]
FAILURES = []


def module(name, original):
    path = DIR/(name+".py")
    if not path.is_file():
        path = OLD/original
    spec = importlib.util.spec_from_file_location(name, path)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def read(path, columns, keys):
    data = {}
    with path.open("r", encoding="ascii", newline="") as f:
        lines = csv.reader(f)
        assert next(lines) == columns.split()
        for key in keys:
            row = tuple(map(int, next(lines)))
            assert len(row) == len(columns.split()) and row[:len(key)] == key
            data[key] = row[len(key):]
        assert next(lines, None) is None
    return data


def starting_table():
    path = DIR/"handoff.csv"
    if not path.exists():
        path = DIR.parent/"429-weights"/"handoff.csv"
    digest = "c29054abc59fd1ba6ba707bf9d0a50c3f7adcb9c8ced7dab66b0ed5e8533c1c6"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    rows = read(path, "case m field step_velocity", ((i, k) for i in CASES for k in MODES))
    assert all(-2*S <= x <= 2*S for row in rows.values() for x in row)
    return rows


def check_bounds(steps):
    period = lcm(*range(1, 19))
    cap_list = (Q(13, 8), Q(7, 4), Q(2))
    factors = (Q(9, 8), Q(6, 5), Q(4, 3))
    cuts = {}
    for i in CASES:
        previous = [Q(1, 2**45)]*2
        good = [True, True]
        for n in range(1, 193):
            record = steps[i, n]
            assert min(record) >= 0
            b, v, e0, e1, e2, j, cap, y, z = record
            fits = [S*c >= v and (S*c-v)**2 >= b for c in cap_list]
            assert cap == (fits.index(True)+1 if any(fits) else 0)
            top = e1+64*e2
            costs = (e0+top, Q(j, period)+Q(top, 18))
            for r, entry in enumerate((y, z)):
                growth = factors[cap-1] if r else factors[0]
                increment = Q(costs[r], 64*S**3)
                assert (entry-1)*UNIT < growth*(previous[r]+increment) <= entry*UNIT
                previous[r] = entry*UNIT
                radius_ok = bool(cap) if r else cap == 1
                if good[r] and (not radius_ok or entry*UNIT >= Q(1, 256)):
                    FAILURES.append((i, n, ("coarse", "refined")[r]))
                    good[r] = False
            if (i, n) in CUTS:
                options = [e for e, flag in zip((y, z), good) if flag]
                cuts[i, n] = min(options or [y, z])
                if not options:
                    FAILURES.append((i, n, "unresolved"))
                if cuts[i, n]*UNIT >= Q(1, 1000):
                    FAILURES.append((i, n, "cut error"))
    return cuts


def horner(field, x, y, d):
    """Numerator of W at Z=(x+iy)/d over S*d**192."""
    u, v, q = field[192], 0, 1
    for k in range(191, -193, -1):
        q *= d
        u, v = u*x-v*y+q*field[k], v*x+u*y
    # Undo Z**192. Each step also removes one denominator power since
    # all exponents left then have magnitude at most the reduced degree.
    for _ in range(192):
        u, v = u*x+v*y, v*x-u*y
        u, rem = divmod(u, d*d)
        assert rem == 0
        v, rem = divmod(v, d*d)
        assert rem == 0
    return u, v


def inspect_curve(field, m):
    vertices = []
    projection, least = None, None
    for quadrant in range(4):
        for j in range(256):
            a, b = 65536-j*j, 512*j
            x, y = ((a, b), (-b, a), (-a, -b), (b, -a))[quadrant]
            d = 65536+j*j
            u, v = horner(field, x, y, d)
            den = S*d**192
            vertices.append((v, -u))  # rotate by -i for the crossing test
            r, s = u, v
            for _ in range(m):
                r, s = r*x+s*y, s*x-r*y
            candidate = r, den*(d**m)
            if projection is None or r*projection[1] < projection[0]*candidate[1]:
                projection = candidate
            size = u*u+v*v, den*den
            if least is None or size[0]*least[1] < least[0]*size[1]:
                least = size

    assert len(vertices) == 1024
    count = 0
    for idx, (u, v) in enumerate(vertices):
        a, b = vertices[idx-1]
        side = int(v > 0)-int(b > 0)
        if (a*v-b*u)*side > 0:
            count += side
    return Q(*projection), Q(*least), count


def energy(field, velocity):
    linear = sum((k*field[k])**2 + (8*velocity[k])**2 for k in MODES)
    corr = [sum(field[k]*field[k+h] for k in range(-192, 193-h)) for h in range(385)]
    potential = (corr[0]-S*S)**2+2*sum(t*t for t in corr[1:])
    return Q(11*(S*S*linear+32*potential), 28*S**4)


def floor_test(entry, value):
    assert entry <= U*value < entry+1


def root_floor(entry, q, loss):
    left = Q(entry, U)+loss
    right = Q(entry+1, U)+loss
    assert left <= 0 or left**2 <= q
    assert right > 0 and q < right**2


def check_cut(key, bound, rows, margins):
    case, n = key
    m, y, d, e, sample, length, p, h, start, ref, upper, winding = margins[key]
    assert m == 2-case and y == bound
    epsilon = y*UNIT
    field = {k: rows[case, n, k][0] for k in MODES}
    velocity = {k: rows[case, n, k][1] for k in MODES}
    D, Dm = (Q(sum(abs((k-l)*field[k]) for k in MODES), S) for l in (0, m))
    floor_test(-d, -D)
    floor_test(-e, -Dm)
    dot, size, count = inspect_curve(field, m)
    floor_test(sample, dot)
    floor_test(p, dot-epsilon-Dm/256)
    floor_test(start, Q(sum(field.values()), S)-epsilon)
    loss = epsilon+D/128
    root_floor(length, size, 0)
    root_floor(h, size, loss)
    assert winding == (count if size > loss**2 else 99)

    base = energy(field, velocity)
    floor_test(-ref, -base)
    extra = Q(upper, U)-base-4*epsilon**2
    assert extra >= 0 and extra**2 >= 16*epsilon**2*base
    smaller = extra-Q(1, U)
    assert smaller < 0 or smaller**2 < 16*epsilon**2*base
    target = Q(29 if case == 0 else 10, 100)*U
    ceiling = Q(185 if case == 0 else 104, 100)*U
    checks = (p > target, h > target, start > 0, winding == m, upper < ceiling)
    for passed, label in zip(checks, ("projection", "polygon", "sign", "winding", "energy")):
        if not passed:
            FAILURES.append((case, n, label))
    print("430 checked cut", key, "Y96", bound, "p18", p, "h18", h, "winding", winding,
          "upper18", upper, flush=True)


def detailed(check, launch, steps, endpoints):
    proposal = module("series", "series.py")
    check.check_short()
    for case in CASES:
        data = [launch[case, k] for k in MODES]
        for n in range(1, 193):
            a, b = zip(*data)
            w, cubic, density = proposal.propose(list(a), list(b))
            assert list(zip(w[0], w[1])) == data
            check.check_series((n, *steps[case, n]), w, cubic, density)
            data = []
            for col in zip(*w):
                value, speed = col[-1], 0
                for coef in reversed(col[:-1]):
                    value, speed = coef+value, value+speed
                data.append((value, speed))
            if (case, n) in CUTS:
                assert [(x, 8*v) for x, v in data] == [endpoints[case, n, k] for k in MODES]
            if n % 32 == 0:
                print("430 series replay", case, n, flush=True)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    options = cli.parse_args()
    check = module("check395", "check.py")
    check.check_constants()
    launch = starting_table()
    steps = read(DIR/"steps.csv", "case n b v e0 e1 e2 j cap coarse96 refined96",
                 ((i, n) for i in CASES for n in range(1, 193)))
    endpoints = read(DIR/"endpoint.csv", "case n k field velocity",
                     ((i, n, k) for i, n in CUTS for k in MODES))
    margins = read(DIR/"margins.csv", "case n m y96 d0 dm proj length p h start ref upper winding",
                   CUTS)
    bounds = check_bounds(steps)
    for key in CUTS:
        check_cut(key, bounds[key], endpoints, margins)
    if options.details:
        detailed(check, launch, steps, endpoints)
        print("430 replayed 384 polynomials, all joins and 1540 saved frequency pairs")
    else:
        print("430 checked bounds using stored residuals and cut values. Use --details for replay.")
    print("430 misses", FAILURES)


if __name__ == "__main__":
    main()
