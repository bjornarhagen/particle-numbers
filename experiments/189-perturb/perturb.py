"""One perturbed zero, with signed time and position response. Use python run.py 189."""
import csv
from fractions import Fraction as F
from math import ceil, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
S, FULL, P, RATE = 2**80, 128, 16, 16
K = 80
TAIL = 2*FULL+K
UNIT = 2**128
MULTIPLE = lcm(*range(1, 3*P+2))
DEN = 16*S**3*RATE*MULTIPLE
START = F("4.8707084490")
DIRECTIONS = (("sin", 1), ("cos", -1))
TEST_POWERS = [32, 36, 40, 44]


def write(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        dest = csv.writer(stream, lineterminator="\n")
        dest.writerow(header.split())
        dest.writerows(rows)


def read(name):
    path = HERE/(name+".csv")
    if not path.is_file():
        base = "156-persist" if name in ("steps", "attempts") else "183-slips"
        path = HERE.parent/base/path.name
    csv.field_size_limit(2**20)
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def prepare():
    attempts = [r for r in read("attempts") if r["id"] == "2"]
    exact, = [x for x in attempts if x["input"] == "exact"]
    assert [exact[k] for k in "K degree rate bits step status".split()] == [
        "128", "16", "16", "80", "208", "permanent"]
    history = [r for r in read("steps") if r["id"] == "2"]
    assert list(map(lambda r: int(r["step"]), history)) == list(range(1, 209))
    assert history[-1]["Y128"] == exact["Y128"]
    charts = read("boxes")
    assert len(charts) == 416 and all(int(r["unresolved"]) == 0 for r in charts)
    margins = []
    for j in range(1, 209):
        x = [r for r in charts if int(r["step"]) == j]
        assert sorted(int(r["chart"]) for r in x) == [0, 1]
        margins.append(min(F(int(r["margin80"]), S) for r in x))
    nodes = {r["test"]: r for r in read("nodes")}
    assert all(int(r["passed"]) for r in nodes.values())
    return history, margins, nodes


def wave(row):
    data = list(map(int, row["coefficients"].split()))
    width = 2*FULL+1
    assert len(data) == width*(P+1)
    return [data[i:i+width] for i in range(0, len(data), width)]


def growth(row):
    upper, lower = int(row["upper"]), int(row["lower"])
    assert 0 <= lower <= upper <= 36*S**2
    change = max(0, 165*S**2-64*lower, 192*upper-257*S**2)
    limit = 1536*RATE*S**2
    assert change < limit
    return F(limit+change, limit-change)**4


def step(y, multiplier, source):
    return F(ceil(UNIT*multiplier*(y+source)), UNIT)


def norms(a):
    m20 = m11 = m02 = 0
    for j, row in enumerate(a):
        for l, v in enumerate(row, -FULL):
            m20 += j*(j-1)*abs(v)
            m11 += j*abs(l*v)
            m02 += l*l*abs(v)
    return F(m20, S), F(m11, S), F(m02, S)


def stability(history, margins, nodes, p):
    delta = F(1, 2**p)
    y, errors = delta, []
    for row in history:
        y = step(y, growth(row), F(int(row["integral"]), DEN))
        if 4096*y >= 1:
            break
        errors.append(5*y)
    uniform = len(errors) == 208 and max(errors) < min(margins)
    boxes = len(errors) == 208 and all(v < cap for cap, v in zip(margins, errors, strict=True))
    if len(errors) < 78:
        return (p, len(errors), y, 0, 0, *([""]*11), 0), errors, None

    data = wave(history[77])
    m20, m11, m02 = norms(data)
    e = errors[77]
    d = delta+4*149*e+28*F("2.6e-14")+e/4
    v, s = -F(nodes["strip_time_max"]["upper"]), F(nodes["strip_angle_min"]["lower"])/4
    assert v > 0 and s > 0
    a, b = v-m11/8-d, s-d
    c, f = m02/512+d, m11/8+d
    real = min(F(sum(data[0]), S), F(-sum(map(sum, data)), S))-e-m02/(2*128**2)
    imag = 4*s/129-e
    x = e/s
    t = (e+F("1.3e-13")+m02*x*x/32)/v

    r0 = max(abs(F(nodes[name][col])-target)
             for name, target in [("velocity", F("-.377314")), ("slope", F(".120194"))]
             for col in ["lower", "upper"])
    r = r0+2*(d+F("1e-10"))+256*m20*t+4*m11*(x+t)+m02*x/16
    passed = boxes and min(real, imag, a, b, a*b-c*f) > 0
    record = (p, len(errors), y, int(uniform), int(boxes),
              e, d, a, b, c, f, real, imag, x, t, r, int(passed))
    return record, errors, r


# Space convolution by signed integer packing. Time coefficients stay separate.
CAP = 1024*S
SIZE = 3*((P+1)*(2*FULL+1))**2*CAP**3
WIDTH = (SIZE.bit_length()+8)//8
OFFSET = 2**(8*WIDTH-1)
BIAS = int.from_bytes(OFFSET.to_bytes(WIDTH, "little")*(2*TAIL+1), "little")
assert OFFSET > SIZE


def pack(row):
    assert max(map(abs, row)) <= CAP
    return sum(v << (8*WIDTH*i) for i, v in enumerate(row))


def unpack(code):
    bits = (code+BIAS).to_bytes((2*TAIL+1)*WIDTH, "little")
    return [int.from_bytes(bits[j:j+WIDTH], "little")-OFFSET
            for j in range(0, len(bits), WIDTH)]


def pairs(data):
    w = [pack(row) for row in data]
    back = [pack(row[::-1]) for row in data]
    square, power = [], []
    for j in range(2*P+1):
        indices = range(max(0, j-P), min(P, j)+1)
        square.append(sum(w[l]*w[j-l] for l in indices))
        power.append(sum(w[l]*back[j-l] for l in indices))
    return square, power


def initial(sign):
    u = [0]*(2*K+1)
    v = u.copy()
    v[K+1] = S//32
    v[K-1] = -sign*v[K+1]
    return u, v


def build(inputs, sign, square, power):
    rows = []
    front, back = [], []

    def push(c):
        rows.append(c)
        front.append(pack(c))
        back.append(sign*pack(c[::-1]))

    for row in inputs:
        push(row)
    integral = 0
    for j in range(3*P+1):
        triple = sum(2*power[j-i]*front[i]+square[j-i]*back[i]
                     for i in range(max(0, j-2*P), min(j, P)+1))
        error = [16*v for v in unpack(triple)]
        if j <= P:
            new = []
            factor = 16*RATE**2*(j+2)*(j+1)*S**2
            for i, value in enumerate(rows[j]):
                index = i+TAIL-K
                linear = ((i-K)**2-16)*value
                if j < P:
                    linear += 8*RATE*(j+1)*rows[j+1][i]
                error[index] += S**2*linear
                if j+2 <= P:
                    c = (factor//2-error[index])//factor
                    new.append(c)
                    error[index] += factor*c
            if new:
                push(new)
        sq = sum(v*v for v in error)
        root = 1+isqrt(sq-1) if sq else 0
        integral += root*(MULTIPLE//(j+1))
    return rows, integral


def response(rows):
    center = RATE*START-77
    value = sum(sum(row)*center**j for j, row in enumerate(rows))
    dt = RATE*sum(j*sum(map(abs, row)) for j, row in enumerate(rows))
    return value/S, F(dt, S)


def tangent(history):
    measures = []
    start = {name: initial(sign) for name, sign in DIRECTIONS}
    final = {}
    for j, row in enumerate(history[:78], 1):
        square, power = pairs(wave(row))
        for name, sign in DIRECTIONS:
            data, integral = build(start[name], sign, square, power)
            total = sum(sum(map(abs, r)) for r in data)
            code = " ".join(str(v) for r in data for v in r)
            measures.append((j, name, integral, total, code))
            u = [sum(col) for col in zip(*data)]
            v = [sum(i*x for i, x in enumerate(col)) for col in zip(*data)]
            start[name] = u, v
            if j == 78:
                final[name] = response(data)
        if j % 10 == 0:
            print("189 tangent step", j, flush=True)
    return measures, final


def invert(p, profile, measures, final, history):
    status, errors, r = profile
    if not status[-1] or 9*r >= 1:
        return [(p, name, *([""]*8), 0) for name, _ in DIRECTIONS], []
    y = dict.fromkeys(final, F(0))
    for tick, name, integral, total, _ in measures:
        source = F(integral, DEN)+42*errors[tick-1]*F(total, S*RATE)
        y[name] = step(y[name], growth(history[tick-1]), source)
    shifts, controls = [], []
    centers, bounds = {}, {}
    for name, nominal, forecast in [("sin", F("-.377314"), F("-2.212")),
                                    ("cos", F(".120194"), F("-.345"))]:
        val, dt = final[name]
        e = 5*y[name]+F("2e-10")*dt
        center = -val/nominal
        bound = 9*(e+r*abs(center))/(1-9*r)
        centers[name], bounds[name] = center, bound
        deviation = bound+abs(center-forecast)
        shifts.append((p, name, val, dt, y[name], e, r, center, bound, deviation,
                       int(deviation < F(".01"))))
    for a, b in ((1, 0), (0, 1), (0, -1), (F(1, 2), F(1, 2)), (F(1, 2), -F(1, 2))):
        time, space = a*centers["sin"], b*centers["cos"]
        err = abs(a)*bounds["sin"]+abs(b)*bounds["cos"]
        exact_space = 0 if b == 0 else err
        sign = (not a or time+err < 0) and (not b or b*space+abs(b)*err < 0)
        controls.append((p, a, b, time-err, time+err, space-exact_space, space+exact_space, int(sign)))
    return shifts, controls


def run():
    history, margins, nodes = prepare()
    profiles = {p: stability(history, margins, nodes, p) for p in range(28, 45)}
    write("stability", "power steps Y uniform boxes E D A B C F real imag X T r passed",
          (trial[0] for trial in profiles.values()))
    measurements, final = tangent(history)
    write("tangent", "step input integral total coefficients", measurements)
    shifts, controls = [], []
    for p in TEST_POWERS:
        rows, cases = invert(p, profiles[p], measurements, final, history)
        shifts.extend(rows)
        controls.extend(cases)
    write("shifts", "power input value derivative Y error r center radius deviation passed", shifts)
    write("controls", "power a b t_min t_max x_min x_max signs", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
