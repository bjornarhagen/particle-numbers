"""Stress the characteristic cells for 171. Run with python run.py 349."""
import csv
import os
from decimal import Decimal as D, ROUND_HALF_EVEN, ROUND_FLOOR, localcontext
from pathlib import Path
import signal
import subprocess

HERE = Path(__file__).resolve().parent
S = 1 << 116
CASES = tuple((m, d) for m in (1, 2) for d in (12, 16, 24))
LAYER = "m degree n nodes updates change E T U H B0 B1 B2 ie it logY logFuture mass4"
PROBE = "m degree n j s r real imag"


def mask():
    path = HERE / "masks.csv"
    if not path.exists():
        path = HERE.parent / "160-binary" / "masks.csv"
    with path.open(newline="") as f:
        bits, = [r["forward"] for r in csv.DictReader(f)
                 if (r["case"], r["N"]) == ("156", "72")]
    assert len(bits) == 72 and bits.count("1") == 16 and set(bits) == {"1", "0"}
    return bits


def pi_value():
    def arctan(q):
        x = D(1)/q
        step = -x*x
        total = D(0)
        for j in range(100):
            total += x/(2*j+1)
            x *= step
        return total
    return 16*arctan(5) - 4*arctan(239)


def fixed(x):
    return int((x*S).to_integral_value(rounding=ROUND_HALF_EVEN))


def basis(p):
    # Half angles and cosine addition. Keep both endpoints exact.
    base = p
    while base not in (2, 3):
        base //= 2
    u = D(0) if base == 2 else D("0.5")
    while base < p:
        u = ((1+u)/2).sqrt()
        base *= 2
    c = [D(1), u]
    for k in range(2, p):
        c.append(2*u*c[-1]-c[-2])
    c.append(D(-1))
    x = [(1-v)/2 for v in c]
    half = [D("0.5")]+[D(1)]*(p-1)+[D("0.5")]

    def cheb(i, k):
        b = (i*k) % (2*p)
        return (-1)**k*c[min(b, 2*p-b)]

    def primitive(i, k):
        if k == 0:
            return x[i]
        if k == 1:
            return x[i]*(x[i]-1)
        a, b = k+1, k-1
        return ((cheb(i, a)-(-1)**a)/a - (cheb(i, b)-(-1)**b)/b)/4

    n = range(p+1)
    C = [[2*half[k]*half[i]*cheb(i, k)/p for i in n] for k in n]
    H = [[primitive(i, k) for k in range(2*p+2)] for i in n]
    J = [[sum(H[i][k]*C[k][j] for k in n) for j in n] for i in n]
    assert not any(J[0])
    D1 = []
    for i in n:
        row = [(-1)**(i+j)*half[j]/(half[i]*(x[i]-x[j])) if i != j else D(0)
               for j in n]
        row[i] = -sum(row)
        D1.append([a/(2*p*p) for a in row])
    return x, C, H, J, D1


def initial(pulse, part, h, x, C):
    # part=-1 is an unmarked interval, 0..3 a marked one.
    def area(z):
        a = 2*min(z, 1-z)
        left = a**4*(D("2.5")-3*a+a*a)/2
        return left if z <= D("0.5") else D("0.5")-left

    velocity, integral = [], []
    for t in x:
        v, f = D(-3), -3*t
        if part >= 0:
            z0 = D((pulse*part) % 4)/4
            z = z0 + pulse*t/4
            a = 2*min(z, 1-z)
            v += 27*a**3*(10-15*a+6*a*a)
            f += 108*(area(z)-area(z0))/pulse
        velocity.append(h*v)
        integral.append(h*f/2)
    return integral, [sum(a*b for a, b in zip(row, velocity)) for row in C]


def prepare(h):
    d, c = h/8, h*h/4
    lines = []

    def put(row):
        lines.append(" ".join(str(fixed(x)) for x in row))

    put((h, d, c))
    lines.append(mask())
    setup = {}
    for p in (12, 16, 24, 32, 48):
        x, C, H, J, D1 = basis(p)
        setup[p] = x, C
        lines.append(str(p))
        put(x)
        fall = [(-d*t).exp() for t in x]
        rise = [(d*t).exp() for t in x]
        put(fall)
        put(rise)
        K = [[a*fall[i]*rise[j] for j, a in enumerate(row)] for i, row in enumerate(J)]
        for matrix in C, D1, J, K, H:
            for row in matrix:
                put(row)
    for m, degree in CASES:
        lines.append(f"{m} {degree}")
        for part in range(-1, 4):
            p = degree if part < 0 else 2*degree
            for vector in initial(m, part, h, *setup[p]):
                put(vector)
    lines.append("349")
    return "\n".join(lines)+"\n"


def compile_and_stream(data):
    """Own only the reserved name in the caller's scratch build."""
    cwd = Path.cwd()
    if (HERE.parent.name == "experiments" and
            (HERE.parent.parent/"experiments_util.py").exists() and
            cwd in (HERE, HERE.parent, HERE.parent.parent)):
        raise RuntimeError("Run from a separate build directory, e.g. with python run.py 349")
    binary = cwd / "particle-numbers-349-diamonds-solver"

    def interrupted(signum, frame):
        raise SystemExit(128+signum)

    handlers = {s: signal.signal(s, interrupted) for s in (signal.SIGINT, signal.SIGTERM)}
    try:
        fd = os.open(binary, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o700)
        try:
            os.close(fd)
            command = [os.environ.get("CXX", "c++"), "-std=c++17", "-pipe", "-O3",
                       "-ffp-contract=off", str(HERE/"stress.cpp"), "-o", str(binary)]
            subprocess.run(command, check=True)
            return subprocess.run([str(binary)], input=data, text=True, check=True,
                                  stdout=subprocess.PIPE).stdout
        finally:
            binary.unlink(missing_ok=True)
    finally:
        for s, handler in handlers.items():
            signal.signal(s, handler)


def log2(x):
    if x == 0:
        return -999
    y = int((x.ln()/D(2).ln()).to_integral_value(rounding=ROUND_FLOOR))
    assert D(2)**y <= x < D(2)**(y+1)
    return y


def score(rows, pi, misses):
    m, degree = rows[0][:2]
    assert len(rows) == 37 and (m, degree) in CASES
    assert all(r[:3] == [m, degree, n] and len(r) == 15 for n, r in enumerate(rows))
    h = pi/36
    c = h*h/4
    E = [D(r[6])/S/c for r in rows]
    T = [D(r[7])/S for r in rows]
    radius = [(D(r[8])/S).sqrt()+pi*pi/8*r[9]/S for r in rows]
    mass = []
    k = 6
    for i in reversed(range(36)):
        rad = max(radius[i:i+2])
        while D(17+k*k)/8 < 3*(rad*rad + D(1)/64):
            k += 1
        mass.append(k)
    mass.reverse()
    B0, B1, B2 = [D(x)/S for x in rows[0][10:13]]
    y = (B1+B2)/h + (D(mass[0]+1)/4)*B0
    costs = [e+t for e, t in zip(E, T)]
    logs = [log2(y)]
    for n, k in enumerate(mass):
        mu = D(k)/4
        rate = (D(17)/16 + mu*mu)/(2*mu) - D(1)/4
        y = (rate*h/2).exp() * (y + h/2*max(costs[n:n+2]))
        logs.append(log2(y))
    future = 24 - pi/2
    projected = future.exp() * (y + future*max(costs))
    high = max(radius)
    for n, row in enumerate(rows):
        row.extend((logs[n], log2(projected), mass[n] if n < 36 else 0))

    def bet(name, ok):
        if not ok:
            misses.append((m, degree, name))

    bet("updates", max(r[5] for r in rows) <= 1 << 14)
    bet("radius", high < 4)
    bet("dominant", any(t > e for e, t in zip(E, T)) if degree < 24 else E[-1] > T[-1])
    bet("projected", (high <= 6 and projected*4096 < 1) ==
        (degree == 24 or (degree == 16 and m == 1)))
    if degree == 24:
        bet("tight", high <= 6 and projected*40000 < 1)
    return max(costs), max(r[4] for r in rows), projected


def tables(announce=False):
    with localcontext() as ctx:
        ctx.prec = 103
        pi = pi_value()
        output = compile_and_stream(prepare(pi/36))
        groups = {key: [] for key in CASES}
        probes, layers, misses = [], [], []
        for line in output.splitlines():
            kind, *fields = line.split()
            row = list(map(int, fields))
            if kind == "P":
                assert len(row) == 8
                probes.append(row)
            else:
                assert kind == "L"
                groups[tuple(row[:2])].append(row)
        stats = {}
        for key, rows in groups.items():
            stats[key] = score(rows, pi, misses)
            layers.extend(rows)
            if announce:
                cost, count, projected = stats[key]
                print(key, f"F {cost:.5E} updates {count} future {projected:.5E}")
        for m in (1, 2):
            for a, b in ((12, 16), (16, 24)):
                if stats[m, b][0] >= stats[m, a][0]:
                    misses.append((m, a, b, "decrease"))
        for d in (12, 16, 24):
            for i, name in enumerate(("larger defect", "more updates")):
                if stats[2, d][i] <= stats[1, d][i]:
                    misses.append((d, name))
        if announce:
            print("349 misses", misses)
        return layers, probes


def save(name, header, rows):
    with (HERE/name).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    layer_data, cell_data = tables(announce=True)
    save("layers.csv", LAYER, layer_data)
    save("probes.csv", PROBE, cell_data)
