"""250. Bound the changes of the event and moving-ray coefficients."""
import csv
from fractions import Fraction as Q
from math import factorial, lcm, ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID, UNIT, PHASE = 2**80, 2**128, 2**96
D = Q(round(Q("4.8707084490933115")*2**40), 2**40)
RADIUS = Q(5, 10**13)
END = 16*D-77
DEN = 256*GRID**3*lcm(*range(1, 50))


def source(tag, folder):
    csv.field_size_limit(1 << 20)
    path = HERE/(tag+".csv")
    if not path.exists():
        path = HERE.parent/folder/path.name
    with path.open(newline="") as f:
        yield from csv.DictReader(f)


def write(name, fields, values):
    with (HERE/(name+".csv")).open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(fields.split())
        for row in values:
            assert len(row) == len(fields.split())
            out.writerow(row)


def up_error(value):
    return Q(ceil(value*UNIT), UNIT)


def bounds(pair):
    return int(floor(GRID*pair.lo)), int(ceil(GRID*pair.hi))


def interval(center, error):
    return Box(center-error, center+error)


class Box:
    def __init__(self, left, right=None):
        self.lo = Q(left)
        self.hi = self.lo if right is None else Q(right)
        assert self.lo <= self.hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        combo = [i*j for i in (self.lo, self.hi) for j in (y.lo, y.hi)]
        return Box(min(combo), max(combo))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        assert y.lo*y.hi > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __abs__(self):
        return Box(max(self.lo, -self.hi, 0), max(self.hi, -self.lo))



def data():
    waves = (r for r in source("steps", "156-persist") if r["id"] == "2")
    sine = (r for r in source("tangent", "189-perturb") if r["input"] == "sin")
    starts = []
    for k in (128, 80):
        a, b = [0]*(2*k+1), [0]*(2*k+1)
        if k == 128:
            a[k] = GRID
            b[k+1] = GRID//16
            b[k+2] = GRID//32
            b[k-2] = -b[k+2]
        else:
            b[k+1] = GRID//32
        b[k-1] = -b[k+1]
        starts.append([a, b])
    for j in range(1, 79):
        records = next(waves), next(sine)
        rows = []
        for i, (entry, size) in enumerate(zip(records, (257, 161))):
            assert int(entry["step"]) == j
            a = list(map(int, entry["coefficients"].split()))
            assert len(a) == 17*size
            b = [a[k:k+size] for k in range(0, len(a), size)]
            assert b[:2] == starts[i]
            rows.append(b)
            starts[i] = [list(map(sum, zip(*b))),
                         [sum(m*v for m, v in enumerate(col)) for col in zip(*b)]]
        yield j, *records, *rows


def moment(field, x, t=0, signed=False):
    offset = len(field[0])//2
    total = 0
    for j in range(t, 17):
        terms = [c*n**x for n, c in enumerate(field[j], -offset)]
        part = (-1)**(x//2)*sum(terms)*END**(j-t) if signed else sum(map(abs, terms))
        total += part*(factorial(j)//factorial(j-t))*16**t
    return Q(total, GRID*4**x)


def advance(state, record, tangent, w, p):
    y, d1, d2, d3, yp, q1, q2 = state
    i, ip = [Q(int(z["integral"]), DEN) for z in (record, tangent)]
    u, v = [Q(int(record[key]), GRID**2) for key in ("upper", "lower")]
    assert 0 <= v <= u <= 6
    eta = max(0, (max(Q(53, 16)-v+Q(1, 64), 3*(u+Q(1, 64))-Q(53, 16))/3)-Q(1, 4))
    assert eta < 128
    g = Q(128+eta, 128-eta)**4
    y = up_error(g*(y+i))
    assert int(record["Y128"]) == y*UNIT and 4096*y < 1
    e = 5*y
    d1 = up_error(d1+27*e/16+28*i)
    d2 = up_error(d2+(27*d1+18*e*w[1])/16+28*96*i)
    k = 27*d2+18*e*w[2]+18*d1*(2*w[1]+d1)+6*e*w[1]**2
    d3 = up_error(d3+k/16+28*96**2*i)
    m = 18*e*p[0]
    n = 18*e*p[1]+(18*d1+6*e*w[1])*p[0]
    yp = up_error(g*(yp+ip+m/16))
    ep = 5*yp
    q1 = up_error(q1+(27*ep+m)/16+28*ip)
    q2 = up_error(q2+(27*q1+18*(w[1]+d1)*ep+n)/16+28*96*ip)
    return (y, d1, d2, d3, yp, q1, q2), g


class Polynomial:
    def __init__(self, values, denom=1, error=Q(0)):
        self.a, self.d, self.r = values, denom, error
        self.norm = Q(sum(map(abs, values)), denom)

    def __add__(self, other):
        scale = lcm(self.d, other.d)
        out = [0]*max(len(self.a), len(other.a))
        for obj in (self, other):
            k = scale//obj.d
            for i, x in enumerate(obj.a):
                out[i] += k*x
        return Polynomial(out, scale, self.r+other.r)

    def __rmul__(self, n):
        return Polynomial([n*v for v in self.a], self.d, abs(n)*self.r)

    def __mul__(self, other):
        out = [0]*(len(self.a)+len(other.a)-1)
        for i, a in enumerate(self.a):
            for j, b in enumerate(other.a):
                out[i+j] += a*b
        error = self.norm*other.r+other.norm*self.r+self.r*other.r
        return Polynomial(out, self.d*other.d, error)

    def primitive(self, start, error):
        mul = lcm(*range(1, len(self.a)+1))
        denom = 16*mul*self.d
        c = start*denom
        assert c.denominator == 1
        result = [int(c)]+[v*(mul//j) for j, v in enumerate(self.a, 1)]
        return Polynomial(result, denom, error+self.r/16)

    def area(self, end):
        value = 0
        for j in range(len(self.a), 0, -1):
            value = (value+Q(self.a[j-1], j))*end
        return value/(self.d*16)


def basis(theta):
    assert 0 < theta <= Q(5, 4)
    c = s = 0
    for k in range(33):
        x = (-1)**(k//2)*theta**k/factorial(k)
        if k % 2:
            s += x
        else:
            c += x
    c, s = floor(PHASE*c), floor(PHASE*s)
    z, w = PHASE, 0
    phases = [(z, w)]
    for _ in range(128):
        z, w = (z*c-w*s)//PHASE, (z*s+w*c)//PHASE
        phases.append((z, w))
    return phases+[(z, -w) for z, w in phases[:0:-1]]


def radial(field, phases, order, allowance):
    out = [[0]*41 for _ in range(2)]
    n = len(field[0])//2
    factor = factorial(24)*64**24
    den = factor*PHASE*4**order
    mass, tail = 0, 0
    for ell, values in enumerate(zip(*field), -n):
        if not any(values):
            continue
        size = sum(map(abs, values))*abs(ell)**order
        mass += size
        tail += size*abs(ell)**25
        x, y = phases[ell]
        for _ in range(order):
            x, y = -ell*y, ell*x
        v = factor
        for j in range(25):
            for target, part in zip(out, (x*v, y*v)):
                for k, value in enumerate(values):
                    target[k+j] += value*part
            x, y = ell*y, -ell*x
            if j < 24:
                v //= 64*(j+1)
    rem = Q(tail, factorial(25)*64**25)+Q(8*mass, 2**84)
    allowance += Q(41, GRID)+rem/(GRID*4**order)
    return [Polynomial([v//den for v in row], GRID, allowance) for row in out]


def exponential(t):
    return sum((-t/4)**k/factorial(k) for k in range(33))


def ray(j, w, p, wm, pm, state, centers, radii):
    y, d1, d2, _, yp, q1, _ = state
    start = Q(j-1, 16)
    phase = basis((D-start)/4)
    a, b = radial(w, phase, 0, 5*y+RADIUS*wm[1])
    x, y = radial(w, phase, 1, d1+RADIUS*wm[2])
    xx, yy = radial(w, phase, 2, d2+RADIUS*wm[3])
    r, s = radial(p, phase, 0, 5*yp+RADIUS*pm[1])
    rx, sx = radial(p, phase, 1, q1+RADIUS*pm[2])
    e = exponential(start)
    m = Polynomial([floor(e*GRID*(-1)**k/(64**k*factorial(k)))
                    for k in range(17)], GRID, Q(20, GRID))
    a2, b2 = a*a, b*b
    top = Polynomial([17], 16)
    R = top+(-3)*a2+(-1)*b2
    J = (-2)*(a*b)
    Q0 = top+(-1)*a2+(-3)*b2
    jbar = J.primitive(centers["P"], radii["P"])
    qbar = Q0.primitive(centers["D"], radii["D"])
    terms = {
        "P": J, "D": Q0, "M": m*a, "Z": (-4)*(a*y+b*x),
        "L": R*jbar+J*qbar, "F": m*(a*qbar+b*jbar),
        "Pc": (-2)*(a*s+b*r), "Px": (-2)*(x*b+y*a),
        "Mc": m*r, "Mx": m*x,
        "Zc": (-4)*(r*y+s*x+a*sx+b*rx),
        "Zx": (-4)*(2*(x*y)+a*yy+b*xx),
    }
    for key, term in terms.items():
        centers[key] += term.area(END if j == 78 else 1)
        radii[key] += term.r/16
        if j == 78:
            radii[key] += RADIUS*term.norm


def run():
    records, checks, ledgers, paths = [], [], [], []

    def save(key, pair):
        lower, upper = bounds(pair)
        records.append((key, lower, upper))
        return Box(Q(lower, GRID), Q(upper, GRID))

    def test(key, margin, weak=False):
        passed = margin >= 0 if weak else margin > 0
        checks.append((key, *bounds(Box(margin)), int(passed)))

    def band(key, pair, lo, hi):
        test(key, min(pair.lo-Q(lo), Q(hi)-pair.hi))

    def overlap(key, a, b):
        test(key, min(a.hi, b.hi)-max(a.lo, b.lo), True)

    assert Q(5, 4)**33/factorial(33) < Q(1, GRID)
    assert RADIUS*16 < END < 1-RADIUS*16
    assert Q("4.8707084492")-D < Q("2e-10") and D-Q("4.8707084490") < Q("2e-10")
    assert Q(5, 4)**33/factorial(33)+Q(2, PHASE) < Q(4, PHASE)
    assert 128*6*(1+Q(4, PHASE))**128/PHASE < Q(1, 2**84)
    assert Q(5, 4)**33/factorial(33)+2*Q(1, 64)**17/factorial(17) < Q(3, GRID)
    names = "P D M Z L F Pc Px Mc Mx Zc Zx".split()
    centers = dict.fromkeys(names, Q(0))
    radii = centers.copy()
    state = (Q(0),)*7
    for j, field, tangent, w, p in data():
        wm = [moment(w, m) for m in range(4)]
        pm = [moment(p, m) for m in range(3)]
        state, growth = advance(state, field, tangent, wm, pm)
        ledgers.append([j, growth, *wm, *pm, *(int(UNIT*v) for v in state)])
        ray(j, w, p, wm, pm, state, centers, radii)
        for key in names:
            paths.append((j, key, *bounds(interval(centers[key], radii[key]))))
    values = {k: save(k, interval(centers[k], radii[k])) for k in names}
    y, d1, d2, d3, yp, q1, q2 = state
    wave, direction = (5*y, d1, d2, d3), (5*yp, q1, q2)

    def axis(key, arr, x=0, t=0, r=RADIUS):
        err = wave if arr is w else direction
        amount = (err[x+1]+err[x]/4 if t else err[x])+r*moment(arr, x, t+1)
        return save(key, interval(moment(arr, x, t, True), amount))

    old = axis("v_old", w, t=1, r=Q("2e-10"))
    assert old.hi < 0
    center = axis("R", w, r=0)
    offset = save("shift", -center/old)
    test("time", RADIUS-abs(offset).hi)
    assert abs(offset).hi < RADIUS
    save("T", D+offset)
    v = axis("v", w, t=1)
    s, k = axis("s", w, 1), axis("k", w, 2)
    st, kt = axis("st", w, 1, 1), axis("kt", w, 2, 1)
    chi = axis("chi", p)
    sc, kc = axis("sc", p, 1), axis("kc", p, 2)
    rate = save("Tdot", -chi/v)
    band("Tdot", rate, "-2.22", "-2.20")
    test("precision", Q("1e-9")-(rate.hi-rate.lo))
    damp = save("d", interval(exponential(D), Q(1, GRID)+RADIUS/4))
    P, Dq, M, Z, L, F = (values[k] for k in names[:6])
    assert s.lo > 0 and v.hi < 0
    kappa, nu = save("kappa", k/s), save("nu", Z/s)
    K = save("K", (2*P*s-4*k)/damp)
    b1, i1 = save("b1", damp*(P/2-kappa)), save("i1", -2*M-nu*damp)
    b2 = save("b2", damp*(kappa*Dq/2-L/4))
    i2 = save("i2", F-1+nu*damp*Dq/2)
    test("b1", b1.lo)
    assert b1.lo > 0
    overlap("b1_identity", b1, K*damp*damp/(4*s))
    G = save("G", i1/b1)
    delta = save("delta", (i2-G*b2)/b1)
    band("K", K, "5.30", "5.32")
    band("G", G, "-7.05", "-7.00")
    band("delta", delta, "6.50", "6.67")
    test("width", Q(".05")-delta.hi+delta.lo)
    overlap("Px", values["Px"], Z/2)
    test("reverse", abs(values["Px"]+Z/2).lo)

    def changes(tag, time, ray_rate):
        def note(label, pair):
            return save(label+"dot"+tag, pair)

        ds = note("s", sc+time*st)
        dk = note("k", kc+time*kt)
        dd = note("d", -time*damp/4)
        dp, dm, dz = [note(key, values[key+"c"]+ray_rate*values[key+"x"])
                      for key in ("P", "M", "Z")]
        ka = note("kappa", (dk-kappa*ds)/s)
        ny = note("nu", (dz-nu*ds)/s)
        dK = note("K", (2*dp*s+2*P*ds-4*dk-K*dd)/damp)
        db = note("b1", dd*(P/2-kappa)+damp*(dp/2-ka))
        di = note("i1", -2*dm-ny*damp-nu*dd)
        dG = note("G", (di-G*db)/b1)
        return dK, dG

    actual = changes("", rate, rate)
    fixed = changes("_fixed", Box(0), Box(0))
    static = changes("_ray", rate, Box(0))
    band("Kdot", actual[0], "3.2", "3.7")
    band("Gdot", actual[1], "18", "19.2")

    def separation(a, b):
        return abs(a-b).lo-abs(a).hi/10

    test("fixed", max(separation(a, b) for a, b in zip(actual, fixed)))
    test("ray", separation(actual[1], static[1]))
    write("steps250", "step growth W0 W1 W2 W3 P0 P1 P2 Y d1 d2 d3 Yp q1 q2", ledgers)
    write("rays", "step name lo80 hi80", paths)
    write("bounds", "name lo80 hi80", records)
    write("controls", "name lo80 hi80 passed", checks)
    print("250 misses:", [k for k, _, _, ok in checks if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
