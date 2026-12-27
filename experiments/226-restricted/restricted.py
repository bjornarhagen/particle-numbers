"""226. Compare peak costs when the launch RMS is concentrated in selected modes."""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import ceil, factorial, floor, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
Q, T = 1 << 80, 1 << 41
L = lcm(*range(1, 146))
SPECIAL = ((3, 5), (6, 11))
TARGETS = (3, 5, 6, 11, 20)
PREFIXES = (2, 4, 8, 16, 32, 64)
E = F(71, 100)


def read(name):
    path = HERE/(name+".csv")
    if not path.exists():
        folder = "225-halforder" if name == "modes" else "221-adjoint"
        path = HERE.parent/folder/("bounds.csv" if name == "adjoint" else path.name)
    with path.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


def lower(x):
    return F(floor(x*Q), Q)


def upper(x):
    return F(ceil(x*Q), Q)


def outward(x):
    return ("", "") if x is None else (lower(x[0]), upper(x[1]) if x[1] is not None else "")


def root(x):
    assert x >= 0
    lo = isqrt(floor(x*Q**2))
    return F(lo, Q), F(lo+int(lo**2 < x*Q**2), Q)


def band(x, e):
    return x-e, x+e


def maximum(x):
    return max(map(abs, x))


def minimum(x):
    return F(0) if x[0] <= 0 <= x[1] else min(map(abs, x))


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def mul(a, b):
    vals = [x*y for x in a for y in b]
    return min(vals), max(vals)


def divide(a, b):
    assert minimum(b) > 0
    return mul(a, (1/b[1], 1/b[0]))


def trace_modes():
    # Mom[j,k] = L ∫ z^j (left*T+width*T*z)^k dz on [0,1].
    # The common denominator of trace integrals at degree k is
    # 2*Q*L*T^(k+1). Keep each row of moments only once.
    data = [[0]*129 for _ in range(2)]
    absolute = [0, 0]
    right = -2*floor(F("4.8707084491")*2**40)
    for cell in sorted(read("traces"), key=lambda r: F(r["left"])):
        a = T*F(cell["left"])
        b = T*F(cell["width"])
        assert a == right and b.denominator == 1 and b > 0
        a, b = int(a), int(b)
        right = a+b
        lines = [list(map(int, cell[k].split())) for k in ("X", "Y")]
        assert all(len(line) == 17 for line in lines)
        moment = [L//i for i in range(1, 146)]
        for v, line in enumerate(lines):
            absolute[v] += b*sum(abs(x)*y for x, y in zip(line, moment))
        for k in range(129):
            if k % 2 == 0:
                for v, line in enumerate(lines):
                    data[v][k] += b*sum(x*y for x, y in zip(line, moment))
            moment = [a*x+b*y for x, y in zip(moment, moment[1:])]
    assert right == 2*floor(F("4.8707084491")*2**40)
    result = {}
    base = 2*Q*L*T
    for n in TARGETS:
        common = base*factorial(128)*(4*T)**128
        err = F(25**129, factorial(129))+F("3e-11")*(1+F(5*n, 4))
        for v in ([0, 1] if n == 20 else [1]):
            total = sum((-1)**(k//2)*n**k*data[v][k]*(4*T)**(128-k)*
                        (factorial(128)//factorial(k)) for k in range(0, 129, 2))
            value = lower(F(total, common))
            result[v, n] = value, F(1, Q)+err*F(absolute[v], base)
    return result


def frequency_data():
    src = {r["item"]: (F(r["lower"]), F(r["upper"])) for r in read("adjoint")}
    fb = src["norm_B"]
    fi = src["norm_I"]
    s = src["S0"]
    assert src["B_4"][0] > 0 and src["I_4"][1] < -s[1]
    star = (-root(fi[1]**2-s[0]**2)[1]/fb[0], -root(fi[0]**2-s[1]**2)[0]/fb[1])
    values = []
    for row in read("modes"):
        n = int(row["n"])
        assert n == len(values)
        b, i, db, di = (F(row[tag]) for tag in ("B", "I", "eB", "eI"))
        h, dh = i+4*b, di+4*db
        q = E if n else F(1)
        brange = band(b, db+q*src["eps_B"][1])
        hrange = band(h, dh+q*src["eps_H_shared"][1])
        response = cost = gamma = None
        if minimum(brange) > 0:
            gamma = add(divide(hrange, brange), (-4, -4))
            diff = add(gamma, (-star[1], -star[0]))
            response = (root(s[0]**2+(fb[0]*minimum(diff))**2)[0],
                        root(s[1]**2+(fb[1]*maximum(diff))**2)[1])
            cost = divide(src["numerator"], response)
        values.append((b, h, db, dh, brange, hrange, gamma, response, cost))
    assert len(values) == 65 and 2*E**2 > 1
    return src, star, values


def sharpen(src, harmonics, a, b):
    kr = divide(src["k"], src["s"])
    nr = divide(src["Z"], src["s"])
    hr = add(nr, mul((4, 4), kr))
    y, dy = zip(*(harmonics[1, n] for n in (a, b)))
    norm_y = sum(root(2*(x*x+z*z))[1] for x, z in (y, dy))+src["eps_Y"][1]
    norm_x = min(src["nominal_X"][1], norm_y/minimum(kr)+src["eps_X"][1])
    err = (src["eps_U"][1]+4*src["eps_Y"][1]+maximum(hr)*src["eps_X"][1]+
           (hr[1]-hr[0])*norm_x/2)
    assert err <= src["eps_H_shared"][1]
    return err


def pair_estimate(src, rows, group, eps):
    arrays = [rows[j] for j in group]
    weights = [2 if j else 1 for j in group]

    def dot(t, u):
        return sum(m*r[t]*r[u] for m, r in zip(weights, arrays))

    bb, bh, hh = dot(0, 0), dot(0, 1), dot(1, 1)
    rb = root(dot(2, 2))[1]+src["eps_B"][1]
    rh = root(dot(3, 3))[1]+eps
    if bb <= rb*rb:
        return None, None
    beta = -bh/bb
    scale = root(hh+beta*bh)
    amount = rh+abs(beta)*rb
    response = max(F(0), scale[0]*(1-rb*rb/bb)-amount), scale[1]+amount
    k = src["numerator"]
    cost = (k[0]/response[1], k[1]/response[0] if response[0] > 0 else None)
    return response, cost


def calculate():
    src, star, modes = frequency_data()
    signal = trace_modes()
    tests = []
    bands = []
    pairs = []
    common = src["eps_H_shared"][1]

    def check(name, interval, success):
        tests.append((name, *outward(interval), int(success) if success is not None else ""))

    def margin(name, gap):
        check(name, (gap, gap), gap > 0)

    def inside(name, x, low, high):
        check(name, x, None if x is None or x[1] is None else x[0] > F(low) and x[1] < F(high))

    check("gamma_star", star, star[1] < 0)
    for i, row in enumerate(modes):
        bands.append(("single", i, *(v for x in row[4:] for v in outward(x))))
    margin("all_slopes", min(minimum(r[4]) for r in modes))
    for j, name in enumerate(("B", "H"), 4):
        x = add(modes[1][j], modes[2][j])
        check("translation_"+name, x, not minimum(x))
    for j in (1, 2):
        inside("split_"+str(j), modes[j][-1], ".70", ".81")
    if modes[1][-1] and modes[2][-1]:
        a, b = modes[1][-1], modes[2][-1]
        margin("same_ratio", min(a[1], b[1])-max(a[0], b[0]))
    inside("cheap_20", modes[20][-1], ".01", ".04")
    if modes[4][-1]:
        margin("single_4", modes[4][-1][0]-F("1.05"))
    rest = [r[-1][0] for j, r in enumerate(modes) if r[-1] and j != 20]
    if rest:
        margin("resolved_singles", min(rest)-F(".04"))
    x = band(signal[0, 20][0], signal[0, 20][1]+E*src["eps_X"][1])
    y = band(signal[1, 20][0], signal[1, 20][1]+E*src["eps_Y"][1])
    kk = divide(src["k"], src["s"])
    shift = mul((-kk[1], -kk[0]), x)
    check("X_20", x, x[1] < 0)
    check("Y_20", y, y[0] > F(".03"))
    check("shift_20", shift, shift[1] < F("-.03"))
    net = add(y, shift)
    alt = modes[20][4]
    margin("overlap_20", min(alt[1], net[1])-max(alt[0], net[0]))
    margin("small_20", F(".15")*min(minimum(y), minimum(shift))-maximum(alt))

    previous = None
    for n in PREFIXES:
        response, cost = pair_estimate(src, modes, range(n+1), common)
        bands.append(("prefix", n, *([""]*6), *outward(response), *outward(cost)))
        check("prefix_"+str(n), cost, cost is not None and cost[1] is not None)
        if previous and cost and cost[1] is not None:
            margin("better_"+str(n), previous[0]-cost[1])
        previous = cost
    if previous and previous[1] is not None:
        margin("within_six_percent", F("1.06")*src["C0"][0]-previous[1])

    regular, tight = {}, {}
    for key in combinations(range(65), 2):
        a, b = key
        cases = [(0, common, regular)]
        if key in SPECIAL:
            cases.append((1, sharpen(src, signal, a, b), tight))
        for flag, eps, table in cases:
            response, cost = pair_estimate(src, modes, key, eps)
            table[key] = cost
            pairs.append((a, b, flag, *outward(response), *outward(cost)))
            if key == (1, 2):
                check("singular", response, response is not None and response[0] == 0)
    for key in SPECIAL:
        inside("leaders_"+str(key[0]), tight[key], "2.5", "2.8")
    for tag, sample in (("initial", regular), ("tight", tight)):
        x, y = (sample[k] for k in SPECIAL)
        if x and y and y[1] is not None:
            gap = x[0]-y[1]
            check(tag+"_gap", (gap, gap), None if tag == "initial" else gap > 0)
    rest = [r[0] for k, r in regular.items() if k not in SPECIAL and r]
    if rest:
        gap = min(rest)-F("2.70")
        check("others", (gap, gap), len(rest) == 2078 and gap > 0)
    inside("pair_0_4", regular[0, 4], 4, 5)
    inside("pair_1_4", regular[1, 4], 6, 7)
    write("bands", "type n B_low B_high H_low H_high gamma_low gamma_high "
          "S_low S_high cost_low cost_high", bands)
    write("pairs", "a b tightened S_low S_high cost_low cost_high", pairs)
    write("controls", "test lower upper passed", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    calculate()
