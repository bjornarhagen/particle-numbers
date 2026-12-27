"""Check 246. Use --replay to include every Fourier and time coefficient."""
import argparse
import csv
from fractions import Fraction as R
from itertools import product
from math import ceil, comb, factorial, floor, isqrt, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
S, UNIT = 1 << 80, 1 << 128
BASE = R((11722992*2**40+5000000)//10000000, 2**40)
CENTER = R(439213549, 100000000)
H, RADIUS, DELTA = R(1, 16), R(1, 2**20), R(1, 2**26)
DEN = 256*S**3*lcm(*range(1, 50))


def table(file, fields):
    with (HERE/(file+".csv")).open(newline="") as f:
        rows = csv.DictReader(f)
        assert rows.fieldnames == fields.split()
        for row in rows:
            assert None not in row and None not in row.values()
            yield row


def load(folder, file, alias):
    path = HERE/(alias+".py")
    if not path.exists():
        path = HERE.parent/folder/(file+".py")
    return run_path(str(path))


def join(data):
    # Simultaneous Horner evaluation of value and first derivative at 1.
    value, slope = [], []
    for column in zip(*data, strict=True):
        x = dx = 0
        for number in reversed(column):
            dx += x
            x += number
        value.append(x)
        slope.append(dx)
    return value, slope


def replay():
    wave = load("156-persist", "persist", "persist")
    tangent = load("189-perturb", "perturb", "perturb")
    primal = load("156-persist", "check", "replay156")
    linear = load("189-perturb", "check", "replay189")
    assert linear["DENOM"] == DEN
    sine = {-1: -2, 1: 2, -2: -BASE, 2: BASE}
    w = [0]*257
    w[128] = S
    b = [int(sine.get(l, 0)*(S//32)) for l in range(-128, 129)]
    dp = [{-2: -S//32, 2: S//32}.get(l, 0) for l in range(-80, 81)]
    dz = [S//32 if abs(l) == 1 else 0 for l in range(-80, 81)]
    start = [(w, b), ([0]*161, dp), ([0]*161, dz)]
    for step in range(1, 72):
        state = [[a.copy(), v.copy()] for a, v in start]
        field = wave["build"](128, 16, 16, S, *state[0])[0]
        pair = tangent["pairs"](field)
        p = tangent["build"](state[1], 1, *pair)[0]
        z = tangent["build"](state[2], -1, *pair)[0]
        for data, first, size in zip((field, p, z), start, (257, 161, 161)):
            assert len(data) == 17 and all(len(r) == size for r in data)
            assert data[:2] == list(first) and all(type(x) is int for r in data for x in r)
        # Independent multiplications, including time and spatial tails, also
        # check the residual inequalities characterizing each rounded input.
        evidence = (*primal["full_bounds"](field, 128, 16, 16, S),
                    linear["residual"](field, p, False),
                    linear["residual"](field, z, True))
        if step % 10 == 0:
            print("246 residuals verified through step", step, flush=True)
        yield (field, p, z), evidence
        start = [join(data) for data in (field, p, z)]


def derivative(data, time, space, bound):
    # Accumulate spatial moments first. For signed evaluation restore i**space
    # and take the nonzero component, including the suppressed i in z.
    local = CENTER/H-70
    amplitude = 0
    for j in range(16, time-1, -1):
        row = data[j]
        k = len(row)//2
        products = [v*(l-k)**space for l, v in enumerate(row)]
        moment = sum(map(abs, products)) if bound else sum(products)
        multiplier = comb(j, time)*factorial(time)
        amplitude = amplitude*(1 if bound else local)+multiplier*moment
    if not bound and space in (2, 3):
        amplitude = -amplitude
    return R(amplitude)/(S*4**space*H**time)


def nonlinear(w, p, d, order):
    result = 0
    for i in range(order+1):
        for j in range(order-i+1):
            k = order-i-j
            count = comb(order, i)*comb(order-i, j)
            result += count*(3*w[i]+d*p[i])*p[j]*p[k]
    return d*d*result


def above(a):
    return R(-(-a*UNIT//1), UNIT)


def check_steps(full):
    assert abs(BASE-R("1.1722992")) < R(1, 2**41)
    assert 70*H < CENTER-RADIUS < CENTER+RADIUS < 71*H
    assert 1+R(1, 16)+R(9, 4) == R(53, 16)
    assert R(4, 9)+8*R(22, 7)*R(2, 3) < 25
    assert R(6*6, 4096) < R(1, 64) and R(5, 2)+R(6, 4096) < 3
    assert 28**2 > 6*128+1 and 3*128 == 4*96
    cols = "step upper lower Iw Ip Iz W0 W1 W2 P0 P1 P2 Z0"
    names = "Y0 d10 d20 d30 Y d1 d2 d3 Yp Yz dp".split()
    steps = table("steps", cols+" "+" ".join(names))
    errors = dict.fromkeys(names, R(0))
    candidates = replay() if full else None
    final = None
    for j in range(1, 72):
        line = next(steps)
        assert int(line["step"]) == j
        inputs = [int(line[key]) for key in ("upper", "lower", "Iw", "Ip", "Iz")]
        moments = [R(line[key]) for key in ("W0", "W1", "W2", "P0", "P1", "P2", "Z0")]
        assert min(inputs+moments) >= 0
        if full:
            final, evidence = next(candidates)
            assert tuple(inputs) == evidence, j
            assert moments == [derivative(data, 0, order, True)
                               for data, count in zip(final, (3, 3, 1))
                               for order in range(count)], j
        w, p, z = moments[:3], moments[3:6], moments[6]
        u, v = (R(x, S*S) for x in inputs[:2])
        assert 0 <= v <= u <= 6 and DELTA*p[0] <= R(1, 4096)
        iw, ip, iz = (R(x, DEN) for x in inputs[2:])
        shift = 1+R(9, 4)+R(1, 16)
        lip = max(shift-(v-R(1, 64)), 3*(u+R(1, 64))-shift)
        arg = max(R(0), lip/3-R(1, 4))*H/8
        assert 0 <= arg < 1
        growth = ((1+arg)/(1-arg))**4
        for d, suffix in [(R(0), "0"), (DELTA, "")]:
            remainder = [nonlinear(w, p, d, m) for m in range(3)]
            cost = iw+d*ip
            key = "Y"+suffix
            errors[key] = above(growth*(errors[key]+cost+H*remainder[0]))
            assert errors[key]*4096 < 1
            e = 5*errors[key]
            x, xx = w[1]+d*p[1], w[2]+d*p[2]
            spatial = [e]
            lower = [0]
            for m in range(3):
                key = "d"+str(m+1)+suffix
                forcing = lower[m]+27*spatial[m]+remainder[m]
                value = above(errors[key]+H*forcing+28*96**m*cost)
                spatial.append(value)
                errors[key] = value
                if m == 0:
                    lower.extend([18*e*x, 18*e*xx+6*e*x*x+18*value*(2*x+value)])
        for key, mag, residual in (("Yp", p[0], ip), ("Yz", z, iz)):
            extra = 18*(5*errors["Y"]+DELTA*p[0])*mag
            errors[key] = above(growth*(errors[key]+residual+H*extra))
            if key == "Yp":
                rhs = H*(27*5*errors[key]+extra)+28*residual
                errors["dp"] = above(errors["dp"]+rhs)
        for key in names:
            assert int(line[key]) == UNIT*errors[key], (j, key)
    assert next(steps, None) is None
    return errors, final


def add(*terms):
    return tuple(sum(values) for values in zip(*terms))


def negative(pair):
    return -pair[1], -pair[0]


def times(*terms):
    result = (R(1), R(1))
    for term in terms:
        values = [a*b for a, b in product(result, term)]
        result = min(values), max(values)
    return result


def divide(top, bottom):
    assert bottom[0]*bottom[1] > 0
    values = [a/b for a, b in product(top, bottom)]
    return min(values), max(values)


def point(x):
    return R(x), R(x)


def radical(pair):
    a, b = (v*S**2 for v in pair)
    assert a >= 0
    lo = isqrt(a.numerator//a.denominator)
    hi = isqrt(ceil(b)-1)+1 if b else 0
    assert lo*lo <= a <= b <= hi*hi
    return R(lo, S), R(hi, S)


def verify(recompute, details):
    error, data = check_steps(recompute)
    saved = {}
    for row in table("bounds", "name lo80 hi80 target_lo target_hi passed"):
        key = row["name"]
        assert key not in saved
        saved[key] = row
    missed = []

    def test(name, interval, lo="", hi=""):
        row = saved.pop(name)
        a, b = int(row["lo80"]), int(row["hi80"])
        assert a <= b
        if interval is None:
            assert not recompute and name.startswith("ref_")
        else:
            assert (a, b) == (floor(S*interval[0]), ceil(S*interval[1])), name
        result = R(a, S), R(b, S)
        assert (lo, hi) == (row["target_lo"], row["target_hi"])
        if lo or hi:
            ok = not ((lo and R(lo) >= result[0]) or (hi and R(hi) <= result[1]))
            assert row["passed"] == str(int(ok)), name
            if not ok:
                missed.append(name)
        else:
            assert row["passed"] == ""
        if details:
            print("246", name, *map(float, result), row["passed"], flush=True)
        return result

    def axial(name, component, t, x, radius, lo="", hi=""):
        ref = None
        if recompute:
            value = derivative(data[component], t, x, False)
            change = R(0)
            if name not in ("R0", "Ix0", "R"):
                change += RADIUS*derivative(data[component], t+1, x, True)
            if component == 0 and name not in ("R0", "Ix0"):
                change += DELTA*derivative(data[1], t, x, True)
            ref = value-change, value+change
        pair = test("ref_"+name, ref)
        return test(name, add(pair, (-radius, radius)), lo, hi)

    r0 = axial("R0", 0, 0, 0, 5*error["Y0"])
    ix0 = axial("Ix0", 0, 0, 1, error["d10"])
    r = axial("R", 0, 0, 0, 5*error["Y"])
    v = axial("v", 0, 1, 0, error["d1"]+5*error["Y"]/4, "-.386", "-.382")
    rxx = axial("Rxx", 0, 0, 2, error["d2"])
    ixt = axial("Ixt", 0, 1, 1, error["d2"]+error["d1"]/4)
    ixxx = axial("Ixxx", 0, 0, 3, error["d3"])
    rb = axial("Rb", 1, 0, 0, 5*error["Yp"])
    ixb = axial("Ixb", 1, 0, 1, error["dp"])
    d = axial("D", 2, 0, 0, 5*error["Yz"], "-.055", "-.053")
    early = test("time_left", add(r, times(point(-RADIUS), v)), "0")
    late = test("time_right", add(r, times(point(RADIUS), v)), "", "0")
    assert v[1] < 0 and early[0] > 0 and late[1] < 0
    slope = test("Tprime", divide(negative(rb), v), "-2.4", "-2.3")
    adjustment = test("slope_time_term", times(slope, ixt))
    a = test("A", negative(add(ixb, adjustment)), ".54", ".57")
    h = test("H", divide(rxx, times(v, point(-2))), "-.626", "-.595")
    pure = test("cubic_fixed", divide(ixxx, point(6)))
    mixed = test("cubic_time_term", times(ixt, h))
    b = test("B", add(pure, mixed), ".0148", ".0156")
    delay = test("T0_shift", negative(divide(r0, v)))
    seed = test("s0", add(ix0, times(ixt, delay)))
    low = test("s_left", add(seed, times(a, point(DELTA))), "0")
    high = test("s_right", add(seed, times(a, point(-DELTA))), "", "0")
    assert a[0] > 0 and low[0] > 0 and high[1] < 0
    offset = test("beta", divide(seed, a))
    star = test("b_star", add(offset, point(BASE)), "1.17229919", "1.17229921")
    time = test("T_star", add(point(CENTER), delay, times(slope, offset)),
                "4.39213543", "4.39213555")
    assert BASE-DELTA < star[0] <= star[1] < BASE+DELTA
    assert CENTER-RADIUS < time[0] <= time[1] < CENTER+RADIUS
    test("b_width", point(star[1]-star[0]), "", "1e-10")
    test("T_width", point(time[1]-time[0]), "", "1e-10")
    assert h[1] < 0 < b[0] and d[1] < 0
    x = test("X", radical(divide(a, b)), "5.95", "6.16")
    test("G", negative(times(x, x, h)), "21.5", "23.4")
    factor = times(d, point(-3), radical(point(3)))
    test("C", divide(times(a, x, point(2)), factor), "23", "25")
    test("L", divide(times(h, d, x, point(2)), a), ".68", ".75")
    test("slope_bias", divide(adjustment, a), ".03", ".06")
    test("cubic_share", divide(mixed, b), ".41", ".44")
    assert pure[0] > 0 and ixb[1] < 0
    control = test("X_fixed", radical(divide(negative(ixb), pure)))
    test("X_ratio", divide(control, x), "1.30")
    assert not saved, saved.keys()
    print("246", "full replay" if recompute else "conditional on polynomial summaries",
          "71 steps, 1 local transition, missed forecasts", missed, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    flags = argparse.ArgumentParser()
    flags.add_argument("--replay", action="store_true")
    flags.add_argument("--details", action="store_true")
    options = flags.parse_args()
    verify(options.replay, options.details)
