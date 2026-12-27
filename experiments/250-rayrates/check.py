"""250. Independent replay of the energy estimates, angle powers and ray moments."""
import argparse
import csv
from fractions import Fraction as F
from math import comb, factorial, lcm, floor, ceil
from pathlib import Path

HERE = Path(__file__).resolve().parent
S, BIG, PH = 1 << 80, 1 << 128, 1 << 96
R = F(1, 2*10**12)
T = F((48707084490933115*2**40+5*10**15)//10**16, 2**40)
STOP = T*16-77
I_DEN = (1 << 248)*lcm(*range(1, 50))


def records(tag, path=None):
    p = HERE/(tag+".csv")
    if not p.is_file():
        p = HERE.parent/path/p.name
    csv.field_size_limit(1 << 20)
    with p.open(newline="") as f:
        yield from csv.DictReader(f)


def keyed(tag, *cols):
    d = {}
    for r in records(tag):
        key = tuple(r[k] for k in cols)
        assert key not in d
        d[key] = r
    return d


def compare(row, pair):
    a, b = (int(row[k]) for k in ("lo80", "hi80"))
    assert a <= b and a == S*pair[0]//1 and b == -(-S*pair[1]//1), row["name"]
    return F(a, S), F(b, S)


def plus(*args):
    return tuple(sum(q) for q in zip(*args))


def scale(n, v):
    return (n*v[1], n*v[0]) if n < 0 else (n*v[0], n*v[1])


def times(*args):
    lower, upper = F(1), F(1)
    for pair in args:
        ends = [x*y for x in (lower, upper) for y in pair]
        lower, upper = min(ends), max(ends)
    return lower, upper


def divide(x, y):
    assert y[0]*y[1] > 0
    values = [t/u for t in x for u in y]
    return min(values), max(values)


def around(x, e=0):
    return x-e, x+e


def coefficient(field, space, dt=0, at=None):
    factor = F(16**dt*factorial(dt), 4**space*S)
    total = 0
    for n in range(16, dt-1, -1):
        row = field[n]
        coeff = [z*k**space for k, z in enumerate(row, -(len(row)//2))]
        moment = sum(map(abs, coeff)) if at is None else (-1)**(space//2)*sum(coeff)
        total = total*(at if at is not None else 1)+comb(n, dt)*moment
    return factor*total


def read_field(row, k, prior):
    numbers = list(map(int, row["coefficients"].split()))
    width = 2*k+1
    assert len(numbers) == 17*width
    result = [numbers[i:i+width] for i in range(0, len(numbers), width)]
    for n in range(-k, k+1):
        if prior is None:
            a = S if k == 128 and n == 0 else 0
            b = S//(16*n) if k == 128 and abs(n) in (1, 2) else 0
            if k == 80 and abs(n) == 1:
                b = n*S//32
        else:
            a = b = 0
            for prev in reversed(prior):
                b += a
                a += prev[k+n]
        assert (result[0][k+n], result[1][k+n]) == (a, b)
    return result


def update(step, state, w, p, a, b):
    W, P = [coefficient(w, k) for k in range(4)], [coefficient(p, k) for k in range(3)]
    assert W+P == [F(step[x]) for x in "W0 W1 W2 W3 P0 P1 P2".split()]
    assert int(b["total"]) == S*P[0]
    lo, hi = int(a["lower"]), int(a["upper"])
    assert 0 <= lo <= hi <= 6*S*S
    rate = max(0, 165*S*S-64*lo, 192*hi-257*S*S)
    cap = 8*16*192*S**2
    assert rate < cap
    g = F(cap+rate, cap-rate)**4
    assert g == F(step["growth"])
    iw, ip = (F(int(r["integral"]), I_DEN) for r in (a, b))
    assert min(iw, ip) >= 0
    def add(key, v, multiplier=1):
        x = multiplier*(state[key]+v)
        state[key] = F(-(-BIG*x//1), BIG)
        assert state[key]*BIG == int(step[key])
        return state[key]

    e = 5*add("Y", iw, g)
    assert int(a["Y128"])*5 == BIG*e and 4096*e < 5
    def characteristic(name, order, forcing, rem):
        return add(name, forcing/16+28*rem*96**order)

    d = characteristic("d1", 0, 27*e, iw)
    d2 = characteristic("d2", 1, 27*d+18*W[1]*e, iw)
    high = 18*e*W[2]+18*((W[1]+d)**2-W[1]**2)+6*e*W[1]**2
    characteristic("d3", 2, 27*d2+high, iw)
    forcing = 18*e*P[0]
    dy = 5*add("Yp", ip+forcing/16, g)
    p1 = characteristic("q1", 0, 27*dy+forcing, ip)
    derivative = 18*((W[1]+d)*dy+d*P[0]+e*P[1])+6*e*W[1]*P[0]
    characteristic("q2", 1, 27*p1+derivative, ip)


def rotate(angle):
    a, b = F(1), F(0)
    for k in range(32, 0, -1):
        a, b = 1-angle*b/k, angle*a/k
    c, t = int(PH*a//1), int(PH*b//1)
    v = [(PH, 0)]
    for _ in range(128):
        x, y = v[-1]
        v.append(((x*c-y*t) >> 96, (x*t+y*c) >> 96))
    return v


def convolve(a, b):
    def whole(values):
        d = lcm(*(x.denominator for x in values))
        return [x.numerator*(d//x.denominator) for x in values], d
    c, u = whole(a)
    e, v = whole(b)
    limit = sum(map(abs, c))*sum(map(abs, e))
    bits = 2+limit.bit_length()
    base = 2**bits
    length = len(c)+len(e)-1
    def encode(values):
        x = 0
        for value in reversed(values):
            x = base*x+value
        return x
    prod = encode(c)*encode(e)
    out = []
    for j in range(length):
        value = (prod+base//2)%base-base//2
        assert abs(value) <= limit and abs(value)*2 < base
        out.append(F(value, u*v))
        prod = (prod-value)//base
    assert prod == 0
    return out


class Series:
    def __init__(self, data, gap):
        self.v, self.err = data, gap
        self.b = sum(map(abs, data))

    def __mul__(self, z):
        if isinstance(z, int):
            return Series([z*q for q in self.v], abs(z)*self.err)
        return Series(convolve(self.v, z.v),
                      (self.b+self.err)*(z.b+z.err)-self.b*z.b)

    __rmul__ = __mul__

    def __add__(self, z):
        vals = [F(0)]*max(len(self.v), len(z.v))
        for w in self, z:
            for i, c in enumerate(w.v):
                vals[i] += c
        return Series(vals, self.err+z.err)

    def __sub__(self, z):
        return self+(-1)*z

    def anti(self, carry):
        return Series([carry[0]]+[q/(16*j) for j, q in enumerate(self.v, 1)],
                      carry[1]+self.err/16)

    def integral(self, y=1):
        return sum(q*y**j/(16*j) for j, q in enumerate(self.v, 1))


def phases(field, basis, errors):
    # Group opposite spatial modes before summing each time coefficient.
    # A spatial derivative contributes i*l/4 and y^j contributes (-i*l/64)^j/j!.
    k = len(field[0])//2
    terms = []
    for row in field:
        sums = [[row[k]*PH, 0]]+[[0, 0] for _ in range(26)]
        for l in range(1, k+1):
            even = row[k+l]+row[k-l]
            odd = row[k+l]-row[k-l]
            a, b = basis[l]
            power = 1
            for m, val in enumerate(sums):
                val[0] += power*a*(odd if m%2 else even)
                val[1] += power*b*(even if m%2 else odd)
                power *= l
        terms.append(sums)
    result = []
    for m, gap in enumerate(errors):
        budget = (Q41+coefficient(field, m)/2**81+
                  coefficient(field, m+25)/(16**25*factorial(25))+
                  gap+R*coefficient(field, m+1))
        a, b = [], []
        for n in range(41):
            x = y = F(0)
            for j in range(max(0, n-16), min(24, n)+1):
                c, s = terms[n-j][m+j]
                for _ in range((m-j)%4):
                    c, s = -s, c
                d = PH*4**m*64**j*factorial(j)
                x += F(c, d)
                y += F(s, d)
            a.append(F(x//1, S))
            b.append(F(y//1, S))
        result.extend([Series(a, budget), Series(b, budget)])
    return result


Q41 = F(41, S)


def exp32(z):
    acc = F(1)
    for k in reversed(range(1, 33)):
        acc = 1+z*acc/k
    return acc


def one_ray(step, w, p, state, old):
    t = (step-1)*F(1, 16)
    basis = rotate((T-t)/4)
    a, b, x, y, xx, yy = phases(w, basis, (5*state["Y"], state["d1"], state["d2"]))
    g, h, u, v = phases(p, basis, (5*state["Yp"], state["q1"]))
    z = exp32(-t/4)*S
    exp = []
    for n in range(17):
        exp.append(F(z//1, S))
        z /= -64*(n+1)
    m = Series(exp, F(20, S))
    one = Series([F(17, 16)], F(0))
    op = one-a*a-3*(b*b)
    other = one-3*(a*a)-b*b
    current = -2*(a*b)
    jc, qc = current.anti(old["P"]), op.anti(old["D"])
    def imag(first, second):
        return first[0]*second[1]+second[0]*first[1]
    wave, deriv = (a, b), (x, y)
    tangent = (g, h)
    return {
        "P": current, "D": op, "M": a*m, "Z": -4*imag(wave, deriv),
        "L": jc*other+qc*current, "F": (qc*a+jc*b)*m,
        "Pc": -2*imag(wave, tangent), "Px": -2*imag(wave, deriv),
        "Mc": g*m, "Mx": x*m,
        "Zc": -4*(imag(deriv, tangent)+imag(wave, (u, v))),
        "Zx": -4*(imag(deriv, deriv)+imag(wave, (xx, yy))),
    }


def traverse(details):
    tables, checks = records("steps250"), keyed("rays", "step", "name")
    fields = [r for r in records("steps", "156-persist") if int(r["id"]) == 2]
    tangent = [r for r in records("tangent", "189-perturb") if r["input"] == "sin"]
    old = dict.fromkeys("P D M Z L F Pc Px Mc Mx Zc Zx".split(), (F(0), F(0)))
    state = dict.fromkeys("Y d1 d2 d3 Yp q1 q2".split(), F(0))
    w = p = None
    for j in range(1, 79):
        entry, a, b = next(tables), fields[j-1], tangent[j-1]
        assert all(int(r["step"]) == j for r in (entry, a, b))
        w, p = read_field(a, 128, w), read_field(b, 80, p)
        update(entry, state, w, p, a, b)
        ray = one_ray(j, w, p, state, old)
        for key, series in ray.items():
            prev, d = old[key]
            value = prev+series.integral(STOP if j == 78 else 1)
            budget = d+series.err/16+(R*series.b if j == 78 else 0)
            old[key] = value, budget
            compare(checks.pop((str(j), key)), around(value, budget))
        if j%16 == 0 and details:
            print("250 checked step", j, flush=True)
    assert not checks and next(tables, None) is None
    return state, w, p, old


def verify(details):
    # Check the inherited elementary bounds as well as the new degree choices.
    assert abs(T-F(48707084490933115, 10**16)) <= F(1, 2**41)
    assert 16*R < STOP < 1-16*R
    assert 0 < T < 5 and 28**2 > 769 and 384 == 4*96
    assert (1+F(2, 254))**256 < 8
    err = F(5, 4)**33/factorial(33)
    assert err < F(1, S) and err+F(2, PH) < F(4, PH)
    assert F(6*128, PH)*(1+F(4, PH))**128 < F(1, 2**84)
    assert err+2*F(1, 64)**17/factorial(17)+F(17, S) < F(20, S)
    state, w, p, radii = traverse(details)
    report = keyed("bounds", "name")
    checks = keyed("controls", "name")
    missed = []

    def take(name, pair):
        return compare(report.pop((name,)), pair)

    def control(name, value, equal=False):
        r = checks.pop((name,))
        compare(r, around(value))
        flag = value >= 0 if equal else value > 0
        assert int(r["passed"]) == flag
        if not flag:
            missed.append(name)

    def window(name, pair, a, b):
        control(name, min(pair[0]-F(a), F(b)-pair[1]))

    delta = [5*state["Y"], state["d1"], state["d2"], state["d3"]]
    linear = [5*state["Yp"], state["q1"], state["q2"]]

    def jet(key, is_tangent, order, time=0, limit=R):
        coeff = p if is_tangent else w
        vec = linear if is_tangent else delta
        budget = vec[order] if not time else vec[order+1]+vec[order]/4
        err = limit*coefficient(coeff, order, time+1)
        return take(key, around(coefficient(coeff, order, time, STOP), budget+err))

    e = F(1, 5*10**9)
    assert T-e < F("4.8707084490") < F("4.8707084492") < T+e
    velocity0 = jet("v_old", False, 0, 1, e)
    assert velocity0[1] < 0
    right = jet("R", False, 0, limit=0)
    move = take("shift", scale(-1, divide(right, velocity0)))
    control("time", R-max(map(abs, move)))
    assert max(map(abs, move)) < R
    take("T", plus(around(T), move))
    velocity = jet("v", False, 0, 1)
    s, k = jet("s", False, 1), jet("k", False, 2)
    st, kt = jet("st", False, 1, 1), jet("kt", False, 2, 1)
    sc, kc = jet("sc", True, 1), jet("kc", True, 2)
    assert velocity[1] < 0 < s[0]
    change = take("Tdot", divide(scale(-1, jet("chi", True, 0)), velocity))
    window("Tdot", change, "-2.22", "-2.20")
    control("precision", F(1, 10**9)+change[0]-change[1])
    damp = take("d", around(exp32(-T/4), R/4+F(1, S)))
    ray = {name: take(name, around(*pair)) for name, pair in radii.items()}
    P, D, M, Z = [ray[x] for x in "PDMZ"]
    kap = take("kappa", divide(k, s))
    nu = take("nu", divide(Z, s))
    cost = take("K", divide(plus(scale(-4, k), scale(2, times(s, P))), damp))
    h = plus(scale(F(1, 2), P), scale(-1, kap))
    b = take("b1", times(h, damp))
    i = take("i1", plus(scale(-1, times(damp, nu)), scale(-2, M)))
    b2 = take("b2", times(damp, plus(scale(F(-1, 4), ray["L"]),
                                      scale(F(1, 2), times(D, kap)))))
    i2 = take("i2", plus(ray["F"], around(F(-1)), scale(F(1, 2), times(nu, damp, D))))
    control("b1", b[0])
    assert b[0] > 0
    G = take("G", divide(i, b))
    coeff = take("delta", divide(plus(i2, scale(-1, times(b2, G))), b))
    window("K", cost, "5.30", "5.32")
    window("G", G, "-7.05", "-7.00")
    window("delta", coeff, "6.50", "6.67")
    control("width", F(1, 20)+coeff[0]-coeff[1])

    def overlap(x, y):
        return min(x[1], y[1])-max(x[0], y[0])

    def separation(x, y):
        return max(0, y[0]-x[1], x[0]-y[1])

    control("b1_identity", overlap(b, divide(times(cost, damp, damp), scale(4, s))), True)
    control("Px", overlap(ray["Px"], scale(F(1, 2), Z)), True)
    control("reverse", separation(ray["Px"], scale(F(-1, 2), Z)))

    outputs = []
    for suffix in ("", "_fixed", "_ray"):
        def note(key, pair):
            return take(key+"dot"+suffix, pair)

        def ratio(xdot, ratio_value, denominator, derivative):
            return divide(plus(xdot, scale(-1, times(ratio_value, derivative))), denominator)

        speed = around(F(0)) if suffix == "_fixed" else change
        edge = around(F(0)) if suffix else change
        changes = {z: note(z, plus(ray[z+"c"], times(edge, ray[z+"x"]))) for z in "PMZ"}
        k1 = note("k", plus(kc, times(kt, speed)))
        s1 = note("s", plus(sc, times(st, speed)))
        m1 = note("d", scale(F(-1, 4), times(speed, damp)))
        k2 = note("kappa", ratio(k1, kap, s, s1))
        n2 = note("nu", ratio(changes["Z"], nu, s, s1))
        product = plus(times(P, s1), times(changes["P"], s))
        kdot = note("K", ratio(plus(scale(-4, k1), scale(2, product)), cost, damp, m1))
        ib = plus(scale(F(1, 2), changes["P"]), scale(-1, k2))
        db = note("b1", plus(times(h, m1), times(damp, ib)))
        di = note("i1", scale(-1, plus(scale(2, changes["M"]), times(damp, n2), times(nu, m1))))
        gdot = note("G", ratio(di, G, b, db))
        outputs.append((kdot, gdot))
    main, static, cut = outputs
    window("Kdot", main[0], "3.2", "3.7")
    window("Gdot", main[1], "18", "19.2")
    def margin(a, x):
        return separation(a, x)-max(map(abs, a))/10

    control("fixed", max(margin(*terms) for terms in zip(main, static)))
    control("ray", margin(main[1], cut[1]))
    assert not report and not checks
    if details:
        print("250 verified 78 steps and 936 ray integrals. Misses:", missed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
