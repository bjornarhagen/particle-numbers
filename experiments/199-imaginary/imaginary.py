"""Integral test for purely imaginary scheduling. Run python run.py 199."""
import csv
from fractions import Fraction as F
from math import ceil, comb, factorial
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
SRC = HERE/"perturb189.py"
BASE = runpy.run_path(str(SRC if SRC.exists() else HERE.parent/"189-perturb"/"perturb.py"))
S, Q = 2**80, 2**128
ANGLE, PRED = 2**56, 2**48
LOW = F("4.8707084490")
GAP = F("2e-10")
E = F("1.3e-13")
BANDS = (0, 4)
RULES = (1, 16)


def table(name):
    file = HERE/(name+".csv")
    if not file.is_file():
        file = HERE.parent/("183-slips" if name == "nodes" else "156-persist")/file.name
    csv.field_size_limit(1 << 20)
    with file.open(newline="") as stream:
        return list(csv.DictReader(stream))


def save(name, headings, data):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(headings.split())
        out.writerows(data)


def inputs():
    proof, = [x for x in table("attempts") if x["id"] == "2" and x["input"] == "exact"]
    assert proof["step"] == "208" and proof["status"] == "permanent"
    steps = [r for r in table("steps") if r["id"] == "2"]
    assert [int(r["step"]) for r in steps] == list(range(1, 209))
    nodes = {r["test"]: r for r in table("nodes")}
    assert all(v["passed"] == "1" for v in nodes.values())
    def bracket(key):
        return F(nodes[key]["lower"]), F(nodes[key]["upper"])

    assert F(5, 4)**21/factorial(21)+F(1, 2**55) < F(1, 2**54)
    assert 128*F(1, 2**52) <= F(1, 2**42)
    return steps[:78], bracket("slope"), bracket("curvature")


def start(freq):
    v = [0]*161
    v[80+freq] += S//32
    v[80-freq] += S//32
    return [0]*161, v


def solve(records):
    state = {f: start(f) for f in BANDS}
    y, mass, residual = (dict.fromkeys(BANDS, F(0)) for _ in range(3))
    log = []
    history = []
    for j, rec in enumerate(records, 1):
        w = BASE["wave"](rec)
        square, power = BASE["pairs"](w)
        present = {}
        for f in BANDS:
            z, raw = BASE["build"](state[f], -1, square, power)
            present[f] = z
            total = sum(sum(map(abs, row)) for row in z)
            m, cost = F(total, S), F(raw, BASE["DEN"])
            y[f] = BASE["step"](y[f], BASE["growth"](rec), cost+42*E*m/16)
            mass[f] = max(mass[f], m)
            residual[f] += cost
            whole = y[f]*Q
            assert whole.denominator == 1
            code = " ".join(str(v) for row in z for v in row)
            log.append((j, f, raw, total, int(whole), code))
            state[f] = ([sum(col) for col in zip(*z)],
                        [sum(i*c for i, c in enumerate(col)) for col in zip(*z)])
        history.append((w, present))
        if j % 10 == 0:
            print("199 tangent step", j, flush=True)
    save("tangent", "step freq integral total Y128 coefficients", log)
    err = {}
    for f in BANDS:
        position = 5*y[f]
        slope = 4*(149*position+42*E*mass[f])+26*residual[f]
        err[f] = position, slope
    return history, err


def moments(data, dx):
    k = len(data[0])//2

    def deriv(t, x):
        total = 0
        for j in range(t, len(data)):
            order = factorial(j)//factorial(j-t)
            total += order*sum(abs(v)*abs(l)**(x+dx) for l, v in enumerate(data[j], -k))
        return F(total*16**t, S*4**(x+dx))

    m = deriv(0, 0)
    mt, mx = deriv(1, 0), deriv(0, 1)
    d2 = sum(comb(2, j)*deriv(j, 2-j) for j in range(3))
    return m, mt+mx, d2, mx, mt


def trig(theta):
    assert 0 <= theta < F(5, 4)
    sums = [F(0), F(0)]
    for j in range(21):
        sums[j % 2] += (-1)**(j//2)*theta**j/factorial(j)
    c, s = (v*ANGLE//1 for v in sums)
    re, im = [ANGLE], [0]
    for _ in range(128):
        x, y = re[-1], im[-1]
        re.append((c*x-s*y)//ANGLE)
        im.append((c*y+s*x)//ANGLE)
    return re, im


def values(data, powers, trig_pair, prefactor):
    c, s = trig_pair
    k = len(data[0])//2
    re = im = dre = dim = 0
    numer, denom = powers
    for l, column in enumerate(zip(*data), -k):
        value = sum(x*y for x, y in zip(column, numer, strict=True))
        a = c[abs(l)]*value
        b = s[abs(l)]*(value if l >= 0 else -value)
        re += a
        im += b
        dre -= l*b
        dim += l*a
    div = S*denom*ANGLE
    if prefactor:
        re, im, dre, dim = -im, re, -dim, dre
    return (re*PRED//div, im*PRED//div), (dre*PRED//(4*div), dim*PRED//(4*div))


def time_basis(s):
    return [s.numerator**j*s.denominator**(16-j) for j in range(17)], s.denominator**16


def enclosure(a, b, ea, eb, width, tail):
    def cost(m, gamma):
        return gamma+GAP*m[3]+F(1, 2**42)*m[0]+F(1, 2**47)
    x, y = cost(a, ea), cost(b, eb)
    bound = width*(x*b[0]+y*a[0]+x*y)
    bound += width**3*(a[2]*b[0]+2*a[1]*b[1]+a[0]*b[2])/24
    if tail:
        bound += GAP*(a[0]+ea)*(b[0]+eb)
    return bound


def product(u, v):
    return u[0]*v[1]+u[1]*v[0]


def quadrature(history, err):
    records = []
    sums = {(f, m): [F(0)]*4 for f in BANDS for m in RULES}
    for tick, (w, z) in enumerate(history, 1):
        mw, mx = (moments(w, j) for j in (0, 1))
        mz = {f: moments(z[f], 0) for f in BANDS}
        base = F(tick-1, 16)
        span = min(LOW-base, F(1, 16))
        for m in RULES:
            width = span/m
            integral = dict.fromkeys(BANDS, 0)
            spatial = 0
            for j in range(m):
                t = base+(2*j+1)*width/2
                unit = trig((LOW-t)/4)
                basis = time_basis(16*(t-base))
                u, ux = values(w, basis, unit, False)
                spatial += product(u, ux)
                for f in BANDS:
                    val, _ = values(z[f], basis, unit, True)
                    integral[f] += product(u, val)

            def budget(b, gamma):
                cost = enclosure(mw, b, E, gamma, width, False)
                last = enclosure(mw, b, E, gamma, width, tick == 78)
                return (m-1)*cost+last

            for f in BANDS:
                row = (width*integral[f]/PRED**2, budget(mz[f], err[f][0]),
                       width*spatial/PRED**2, budget(mx, F("1e-10")))
                records.append((tick, f, m, *row))
                sums[f, m] = [x+y for x, y in zip(sums[f, m], row, strict=True)]
        if tick % 10 == 0:
            print("199 integral step", tick, flush=True)
    save("quadrature", "step freq slabs signal error spatial spatial_error", records)
    return sums


def around(x, err):
    return x-err, x+err


def mul(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def scale(a, k):
    return mul(a, (k, k))


def points(z, err, s):
    sigma = 16*LOW-77
    val = sum(sigma**j*sum(row) for j, row in enumerate(z))/S
    deriv = -sum(sigma**j*sum(l*v for l, v in enumerate(row, -80))
                 for j, row in enumerate(z))/(4*S)
    im = around(val, err[0]+GAP*moments(z, 0)[4])
    dx = around(deriv, err[1]+GAP*moments(z, 1)[4])
    assert s[0] > 0
    displacement = mul(im, (-1/s[0], -1/s[1]))
    return im, dx, displacement


def compare(sums, point, curvature):
    slopes, controls = [], []
    for m in RULES:
        for moving in (0, 1):
            derivatives = {}
            for f in BANDS:
                im, dx, displacement = point[f]
                shift = scale(displacement, moving)
                response = add(dx, mul(curvature, shift))
                u, du, v, dv = sums[f, m]
                integral = scale(add(around(u, du), mul(shift, around(v, dv))), -4)
                derivatives[f] = response, integral
                for kind, value in (("imag", im), ("space", dx), ("X", shift),
                                    ("B", response), ("I", integral)):
                    slopes.append((f, m, moving, kind, *value))
            a, c = derivatives[0]
            b, d = derivatives[4]
            lower, upper = add(mul(a, d), scale(mul(b, c), -1))
            passed = lower > F("1.5") and upper < F("3.5")
            controls.append((m, moving, lower, upper, int(lower > 0 or upper < 0), int(passed)))
    save("slopes", "freq slabs moving test lower upper", slopes)
    save("controls", "slabs moving lower upper nonzero forecast", controls)


def run():
    records, s, curvature = inputs()
    history, err = solve(records)
    point = {f: points(history[-1][1][f], err[f], s) for f in BANDS}
    compare(quadrature(history, err), point, curvature)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
