"""Continue the half-weight wave with separate complete and finite error budgets."""
import csv
import hashlib
import sys
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
if not (HERE/"bracket.py").is_file():
    sys.path.insert(0, str(HERE.parent/"430-bracket"))
import bracket


series, old = bracket.series, bracket.oneleft
M, GRID, Z, K = 192, 2**96, 2**48, 64
S = 5*GRID
N = 352
CUTS = (160, 192, 224, 256, 288, 320, 352)
MODES = tuple(range(-M, M+1))
A0, D0, L0 = F(".46645413"), F(".00000017206649"), F("2.77258872")
MU = F(9, 8)
LIP = MU**2+F(17, 16)
HASH = "5e100c9c5d05c1e6203a8e5d657c8fa3f76dbc1d20a2b794c1b84c1282fd5fe4"
MISSES = []


def test(label, ok):
    if not ok:
        MISSES.append(label)


def up(value, factor=GRID):
    return -(-value*factor//1)


def start():
    src = HERE/"handoff.csv"
    if not src.is_file():
        src = HERE.parent/"440-midpoint"/src.name
    data = src.read_bytes()
    assert hashlib.sha256(data).hexdigest() == HASH
    lines = csv.reader(data.decode("ascii").splitlines())
    assert next(lines) == ["case", "m", "field", "step_velocity"]
    field, speed = [], []
    for k in MODES:
        case, m, x, y = map(int, next(lines))
        assert not case and m == k and max(abs(x), abs(y)) <= 2*S
        field.append(x)
        speed.append(y)
    assert next(lines, None) is None
    return field, speed


def constants():
    series.check_packing()
    assert (old.M, old.P, old.S, bracket.S, bracket.K) == (M, 18, S, S, 256)
    l, h = F(".46645"), F(".46646")
    assert 2*l-h == F(".46644")
    assert 70*2 < 9*16
    assert (8*F(".17"))**2*(F("10.25")**2+28**2+MU**2) < 42**2
    assert F(".17")+F("9e-22")+55*F("1.3e-20") < F(".171")
    assert 6*F(".172")+3*F(".172")**2 < F("1.13")
    assert F("1.13") < F("1.6")*(l+F(1, 4))
    assert 11 < 24*(2*l-h)
    log = 8*sum(F(1, j*3**j) for j in range(1, 49, 2))
    upper = log+F(9, 49*3**49)
    assert L0-F("1e-8") < log < upper < L0+F("1e-8")
    assert F("5.94")*h < log and upper < F("5.95")*l
    assert 4*F(".699") > upper and 114*(2*l-h) > 76*F(".699")
    assert l*120 > 79*F(".7")
    extra = F(297, 2**72)+24*(F(43, 2**76)+F(1, 2**68))
    assert extra < F("2e-19") and F("7.79e-19")+extra < F("1e-18")

    b, c = F("1.1e-6"), F("1.73e-7")
    assert 0 < D0 < c and 6*c < b and 7*F(".48") < 5*log/4
    assert L0 < 3 and L0-1-7*A0 > -2 and log-1-7*h > -2
    assert F(".48")*b*b+c*b+F("2e-14")+22*c*F("1e-8") < F("9e-13")
    err1 = 2*F("3.5")**36/factorial(36)
    err2 = 2*F(".06")**17/factorial(17)
    assert 7*A0 < F("3.5") and A0/8 < F(".06")
    assert 2*D0*(err1+err2) < F("1e-13")
    assert D0*(L0-1-F("3.75")*A0) > 32*F("1.01e-10")
    assert D0*(L0-1-4*A0) < -32*F("1.01e-10")
    assert sum(F("2.7")**i/factorial(i) for i in range(7)) > 14
    assert F("5.9")*l > F("2.7") and 2*b+F("1.3e-9") < F(".19")
    assert F(".9")*F("1.72e-7")*min(F("1.94"), 14*F(".04")) > 32*F("1.3e-9")
    assert 1/(48*MU**2)+1/MU < 1
    assert 3*(2+F(1, 32))**2-F(17, 16) < 12
    assert (1+1/(4*MU))**2/2+F(1, 2)+F(25, 4)/MU**2 < 9


def samples():
    # Exact rotations first. Floor only the final real part on the Z grid.
    table = []
    for quadrant in range(4):
        for j in range(K):
            a, b, d = K*K-j*j, 2*K*j, K*K+j*j
            for _ in range(quadrant):
                a, b = -b, a
            assert a*a+b*b == d*d
            x, y, den, line = 1, 0, 1, []
            for _ in range(2*M):
                x, y = a*x-b*y, b*x+a*y
                den *= d
                line.append(Z*x//den)
            table.append(line)
    return table


def radius(density, v, table):
    power = density[2*M+1:]
    assert density == density[::-1] and len(power) == 2*M
    b = sum(map(abs, density))
    d2 = 2*sum(m*m*abs(x) for m, x in enumerate(power, 1))
    bias = Z*density[2*M]+2*sum(max(t, 0) for t in power)
    peak = bias+2*max(sum(x*y for x, y in zip(power, line)) for line in table)
    assert 0 <= peak <= (Z+1)*b and 0 <= d2 <= (2*M)**2*b
    bound = min(Z*b, peak+(Z//(2*K*K))*d2)
    root = isqrt(bound//Z)
    cap = root+(Z*root*root < bound)+v
    return b, d2, peak, cap


def fit(n, w):
    left = A0*F(n-1, 8)
    factor = D0*sum(left**i/factorial(i) for i in range(36))/32
    approx = [F(0)]*18
    for j in range(17):
        term = factor*(A0/8)**j/factorial(j)
        approx[j] += (L0-1-left)*term
        approx[j+1] -= A0*term/8
    loss = F(0)
    for j, target in enumerate(approx, 1):
        center = sum(x*(1-2*(m % 2)) for m, x in zip(MODES, w[j]))
        loss += abs(F(8*j*center, S)-target)
    return up(loss, 10**24)


def step(n, w, cube, density, table, errors, valid, k):
    assert len(w) == 19 and all(len(r) == 2*M+1 for r in w)
    assert all(abs(x) <= 2*S for r in w for x in r)
    assert len(cube) == 17 and all(len(r) == 6*M+1 for r in cube)
    e0, e1, e2, j, v = old.residual(w, cube)
    b, d2, peak, cap = radius(density, v, table)
    f = (F(j, old.LCM)+F(e1+64*e2, 18))/(64*S**3)
    lip = max(LIP, 3*(min(F(cap, S), 2)+F(1, 32))**2-LIP)
    x = (lip/(2*MU)-F(1, 4))/8
    assert 0 < x < 1
    growth = 1+x+x*x/(2*(1-x/3))
    for case in range(2):
        errors[case] = up(growth*(F(errors[case], GRID)+f))
        if valid[case] and (cap > 2*S or 32*errors[case] >= GRID):
            valid[case] = False
            test(("propagation", case, n), False)
    if n <= 56:
        y = F(errors[0], GRID)
        u = F(e0+e1+64*e2, 64*S**3)
        k = up(F(k, GRID)+(12*y+u)/8)
        loss = fit(n, w)
        transfer = up(F(k, GRID)+y/4, 10**24)
        slack = 10**14-10**12-loss-transfer
        test(("velocity", n), valid[0] and slack > 0)
    else:
        k = loss = transfer = slack = 0
    return (n, b, v, e0, e1, e2, j, d2, peak, cap, *errors, k, loss, transfer, slack)


def margins(n, field, velocity, errors, valid, accepted):
    down = bracket.down
    d0 = bracket.radius(field, 0)
    geom = {m: (bracket.radius(field, m), *bracket.geometry(field, m)) for m in (1, 2)}
    start = F(sum(field), S)
    end = F(sum(field[::2])-sum(field[1::2]), S)
    _, ref = old.terminal(field, velocity)
    for case, ticks in enumerate(errors):
        y = F(ticks, GRID)
        upper = bracket.plus_root(ref+9*y*y, 36*ref*y*y, True)
        left, low, high = down(start-y), down(end-y), bracket.up(end+y)
        if n == 160:
            test(("positive", case), valid[case] and low > 0)
        if n == N:
            test(("negative", case), valid[case] and high < 0)
        for m in (1, 2):
            dm, dot, size, count = geom[m]
            p = down(dot-dm/256-y)
            h = bracket.plus_root(-2*d0/256-y, size)
            winding = count if valid[case] and h > 0 else 99
            ok = valid[case] and upper < (104 if m == 1 else 185)*10**16
            need = (10 if m == 1 else 29)*10**16
            projection = int(ok and p > need)
            polygon = int(ok and h > need and winding == m and left > 0)
            if projection or polygon:
                accepted[case].append((n, m))
            if n == N and m == 1:
                test(("projection", case), projection)
                test(("polygon", case), polygon)
            print("443 cut", n, "case", case, "target", m, "valid", valid[case],
                  "E18", upper, "p18", p, "h18", h, "winding", winding,
                  "tests", projection, polygon, flush=True)
            yield (n, case, m, int(valid[case]), ticks, bracket.up(d0), bracket.up(dm),
                   down(dot), bracket.plus_root(F(0), size), p, h, left, low, high,
                   bracket.up(ref), upper, winding, projection, polygon)


def save(name, fields, rows, count):
    assert len(rows) == count
    with (HERE/name).open("w", newline="", encoding="ascii") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(fields.split())
        for row in rows:
            assert len(row) == len(fields.split()) and all(type(x) is int for x in row)
            out.writerow(row)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    constants()
    field, speed = start()
    errors = [up(F("7.79e-19")), up(F("1e-18"))]
    valid = [True, True]
    k = up(F("1e-17"))
    accepted = [[], []]
    table = samples()
    steps, endpoints, checks = [], [], []
    for n in range(1, N+1):
        w, cube, density = series.propose(field, speed)
        assert w[0] == field and w[1] == speed
        row = step(n, w, cube, density, table, errors, valid, k)
        steps.append(row)
        k = row[12]
        field = list(map(sum, zip(*w)))
        speed = [sum(i*x for i, x in enumerate(column)) for column in zip(*w)]
        del w, cube, density
        if n in CUTS:
            velocity = [8*v for v in speed]
            endpoints.extend((n, m, a, b) for m, a, b in zip(MODES, field, velocity))
            checks.extend(margins(n, field, velocity, errors, valid, accepted))
        if n % 32 == 0:
            print("443 step", n, "errors96", *errors, flush=True)

    for case, entries in enumerate(accepted):
        test(("final size", case), valid[case] and 100*errors[case] < GRID)
        print("443 case", case, "first (step, winding)", entries[0] if entries else "unresolved")
    assert len({m for entries in accepted for _, m in entries}) <= 1
    save("steps.csv", "n b v e0 e1 e2 j d2 peak cap complete96 finite96 "
         "k96 fit24 transfer24 slack24", steps, N)
    save("endpoint.csv", "n k field velocity", endpoints, 2695)
    save("margins.csv", "n case m valid y96 d0 dm proj length p h start low high "
         "ref upper winding projection polygon", checks, 28)
    print("443 minimum early slack24", min(row[-1] for row in steps[:56]))
    print("443 misses", MISSES)


if __name__ == "__main__":
    main()
