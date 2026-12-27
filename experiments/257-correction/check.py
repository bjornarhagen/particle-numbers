"""Replay the five polynomial and error equations by independent products."""
import argparse
import csv
from fractions import Fraction as R
from itertools import product
from math import ceil, comb, factorial, floor, isqrt, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
S, Q = 1 << 80, 1 << 128
DEN = 256*S**3*lcm(*range(1, 50))
DT, DB, CLOCK = R(4, 10**11), R(1, 10**11), R(439213548172, 10**11)
INDICES = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1))
ORDER = (5, 3, 2, 1, 0)


def file(name, base, original):
    local = HERE/name
    return local if local.exists() else HERE.parent/base/original


def table(name, header):
    with (HERE/(name+".csv")).open(newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == header.split()
        for row in reader:
            assert None not in row and None not in row.values()
            yield row


def input_b():
    assert 70 < (CLOCK-DT)*16 < (CLOCK+DT)*16 < 71
    with file("bounds246.csv", "246-critical", "bounds.csv").open(newline="") as f:
        source = {r["name"]: (R(int(r["lo80"]), S), R(int(r["hi80"]), S))
                  for r in csv.DictReader(f)}
    low, high = source["b_star"]
    scaled = (low+high)*2**47
    k = scaled//1
    b = R(k+(scaled-k >= R(1, 2)), 2**48)
    assert b-DB <= low < high <= b+DB
    left, right = source["T_star"]
    assert CLOCK-DT <= left < right <= CLOCK+DT
    assert (b*S/32).denominator == 1
    return b


def higher_residuals(fields, pack):
    # All time and Fourier indices multiplied simultaneously, using the
    # 189 stride. Align degree 2 products centered at 288 to index 336.
    peak = max(abs(x) for data in fields for row in data for x in row)
    cap = 9*peak**3*(17*257)**2
    size = (cap.bit_length()+8)//8
    half = 1 << (8*size-1)
    assert half > cap
    w, p, z, d, e = [pack(data, size, False) for data in fields]
    v, q, y, a, b = [pack(data, size, True) for data in fields]
    offset = 1 << (48*size*8)
    square, power = w*w, w*v
    pure = square*a+2*power*d+offset*p*(p*v+2*w*q)
    both = -square*b+2*power*e+2*offset*(p*(z*v-w*y)+w*z*q)

    count = 49*673
    bias = int.from_bytes(half.to_bytes(size, "little")*count, "little")
    for coeff, code in zip(fields[3:], (pure, both)):
        buf = (code+bias).to_bytes(count*size, "little")
        total = R(0)
        for t in range(49):
            square_error = 0
            for k in range(-336, 337):
                start = (673*t+336+k)*size
                r = 16*(int.from_bytes(buf[start:start+size], "little")-half)
                if abs(k) <= 80 and t <= 16:
                    r += S*S*(k*k-16)*coeff[t][k+80]
                    if t <= 15:
                        r += 128*S*S*(t+1)*coeff[t+1][k+80]
                    if t <= 14:
                        factor = 4096*S*S*(t+2)*(t+1)
                        r += factor*coeff[t+2][k+80]
                        assert -factor < 2*r <= factor
                square_error += r*r
            m = isqrt(square_error)
            total += R(m+(m*m < square_error), t+1)
        yield total*lcm(*range(1, 50))


def replay(b):
    generator = run_path(str(HERE/"jets.py"))["coefficients"]
    primal = run_path(str(file("replay156.py", "156-persist", "check.py")))
    tangent = run_path(str(file("replay189.py", "189-perturb", "check.py")))
    assert tangent["DENOM"] == DEN
    start = [([0]*(2*k+1), [0]*(2*k+1)) for k in (128, 80, 80, 80, 80)]
    start[0][0][128] = S
    for sign in (-1, 1):
        start[0][1][128+sign] = sign*S//16
        start[0][1][128+2*sign] = sign*int(b*S/32)
        start[1][1][80+2*sign] = sign*S//32
        start[2][1][80+sign] = S//32
    for step, (fields, _) in enumerate(generator(b), 1):
        assert len(fields) == 5
        for data, expected in zip(fields, start):
            assert len(data) == 17 and data[:2] == list(expected)
            assert all(len(line) == len(expected[0]) for line in data)
            assert all(type(x) is int and abs(x) <= 1024*S for line in data for x in line)
        w, p, z = fields[:3]
        evidence = (*primal["full_bounds"](w, 128, 16, 16, S),
                    tangent["residual"](w, p, False), tangent["residual"](w, z, True),
                    *higher_residuals(fields, tangent["packed"]))
        start = [([sum(col) for col in zip(*data)],
                  [sum(j*x for j, x in enumerate(col)) for col in zip(*data)])
                 for data in fields]
        if step % 10 == 0:
            print("257 residuals through step", step, flush=True)
        yield fields, evidence


def spatial_moment(data, m, t=0, cosine=False, signed=False):
    value = R(0)
    for degree in range(16, t-1, -1):
        line = data[degree]
        n = len(line)//2
        terms = [x*(j-n)**m for j, x in enumerate(line)]
        scalar = sum(terms) if signed else sum(map(abs, terms))
        value = value*(16*CLOCK-70 if signed else 1)+scalar*comb(degree, t)
    value *= R(factorial(t)*16**t, S*4**m)
    if signed and (m+int(cosine)) % 4 >= 2:
        return -value
    return value


def translate(data):
    w, p, z, d, e = data
    return [w+DB*p+DB**2*d, p+2*DB*d, z+DB*e, d, e]


def weighted_triples():
    residual, cubic = [[] for _ in INDICES], [[] for _ in INDICES]
    for triple in product(range(5), repeat=3):
        a = sum(INDICES[j][0] for j in triple)
        b = sum(INDICES[j][1] for j in triple)
        if (a, b) in INDICES:
            cubic[INDICES.index((a, b))].append(triple)
        else:
            for index, (x, y) in enumerate(INDICES):
                if x <= a and y == b:
                    residual[index].append((triple, DB**(a-x)*comb(a, x)))
    return residual, cubic


TAIL, TRIPLES = weighted_triples()


def spatial_terms(triple, m):
    for a in range(m+1):
        for b in range(m-a+1):
            yield (comb(m, a)*comb(m-a, b), (triple[0], a), (triple[1], b),
                   (triple[2], m-a-b))


def propagation(old, evidence, sums):
    top, bottom, *integrals = evidence
    assert 0 <= bottom <= top <= 6*S*S and min(integrals) >= 0
    shift = R(53, 16)
    lip = max(shift-R(bottom, S*S)+R(1, 64), 3*(R(top, S*S)+R(1, 64))-shift)
    growth = max(R(0), lip/3-R(1, 4))
    assert growth < 128
    g = ((128+growth)/(128-growth))**4
    cost = translate([R(v, DEN) for v in integrals])
    assert min(sums.values()) >= 0
    bounds = {}
    for m in range(5):
        for i, x in enumerate(translate([sums[j, m] for j in range(5)])):
            bounds[i, m] = x
    assert bounds[0, 0]-sums[0, 0] <= R(1, 4096)
    current = {}

    def force(i, m):
        total = R(0)
        for abc, weight in TAIL[i]:
            for factor, x, y, z in spatial_terms(abc, m):
                total += weight*factor*sums[x]*sums[y]*sums[z]
        for abc in TRIPLES[i]:
            for factor, x, y, z in spatial_terms(abc, m):
                a, b, c = bounds[x], bounds[y], bounds[z]
                u, v, w = (current.get(k, 0)*(1 if k[1] else 5) for k in (x, y, z))
                total += factor*(u*(b+v)*(c+w)+a*v*(c+w)+a*b*w)
        return total

    def above(x):
        return R(-(-x*Q//1), Q)

    for i, order in enumerate(ORDER):
        current[i, 0] = above(g*(old.get((i, 0), 0)+cost[i]+force(i, 0)/16))
        assert current[0, 0]*4096 < 1
        for m in range(order):
            v = current[i, m]*(1 if m else 5)
            rhs = 17*v/256+28*96**m*cost[i]+force(i, m)/16
            current[i, m+1] = above(old.get((i, m+1), 0)+rhs)
    return current


def history(b, full):
    variables = "wpzde"
    names = {(i, m): (f"d{v}{m}_128" if m else f"Y{v}_128")
             for i, v in enumerate(variables) for m in range(ORDER[i]+1)}
    cols = {(i, m): f"{v}{m}" for i, v in enumerate(variables.upper()) for m in range(5)}
    fields = "upper lower Iw Ip Iz Id Ie".split()
    header = " ".join(["step"]+fields+list(cols.values())+list(names.values()))
    records = table("steps", header)
    polys = replay(b) if full else None
    final, errors = None, {}
    for j in range(1, 72):
        row = next(records)
        assert int(row["step"]) == j
        evidence = tuple(int(row[k]) for k in fields)
        sums = {pair: R(row[col]) for pair, col in cols.items()}
        if full:
            final, recomputed = next(polys)
            assert evidence == recomputed, j
            assert sums == {(i, m): spatial_moment(final[i], m) for i, m in cols}, j
        errors = propagation(errors, evidence, sums)
        for key, name in names.items():
            assert Q*errors[key] == int(row[name]), (j, name)
    assert next(records, None) is None
    if full:
        assert next(polys, None) is None
    return errors, final


def point(q):
    if isinstance(q, tuple):
        return q
    return R(q), R(q)


def add(*args):
    return tuple(sum(col) for col in zip(*(point(x) for x in args)))


def mul(*args):
    out = (R(1), R(1))
    for pair in args:
        values = [x*y for x, y in product(out, point(pair))]
        out = min(values), max(values)
    return out


def divide(num, den):
    lo, hi = point(den)
    assert lo > 0 or hi < 0
    return mul(num, (1/hi, 1/lo))


def root(x):
    a, b = point(x)
    assert 0 < a <= b
    x, y = isqrt(a*S*S//1), isqrt(b*S*S//1)
    return R(x, S), R(y+int(y*y < b*S*S), S)


def verify(full, details):
    b1 = input_b()
    error, data = history(b1, full)
    rows = {}
    for record in table("bounds", "name lo80 hi80 target_lo target_hi passed"):
        assert record["name"] not in rows
        rows[record["name"]] = record
    missed = []

    def check(name, pair, lo="", hi=""):
        record = rows.pop(name)
        a, b = [int(record[k]) for k in ("lo80", "hi80")]
        assert a <= b
        if pair is None:
            assert not full and name.startswith("ref_")
        else:
            assert (a, b) == (floor(pair[0]*S), ceil(pair[1]*S)), name
        assert (lo, hi) == (record["target_lo"], record["target_hi"])
        good = ""
        if lo or hi:
            good = str(int(not ((lo and R(lo)*S >= a) or (hi and R(hi)*S <= b))))
            if good == "0":
                missed.append(name)
        assert record["passed"] == good
        if details:
            print("257", name, a/S, b/S, good, flush=True)
        return R(a, S), R(b, S)

    def field(name, i, m=0, t=0, lo="", hi=""):
        ref = None
        if full:
            signed = spatial_moment(data[i], m, t, i in (2, 4), True)
            weights = [(0, DB, 0, DB*DB, 0), (0, 0, 0, 2*DB, 0),
                       (0, 0, 0, 0, DB), (0,)*5, (0,)*5][i]
            move = DT*spatial_moment(data[i], m, t+1)
            move += sum(w*spatial_moment(row, m, t) for w, row in zip(weights, data) if w)
            ref = signed-move, signed+move
        pair = check("ref_"+name, ref)
        change = error[i, m]*(5 if not m else 1)
        if t:
            change = error[i, m+1]+R(1, 4)*change
        return check(name, mul(add(pair, (-change, change)), 2 if i == 3 else 1), lo, hi)

    check("b1", point(b1))
    v, ix, r2, i3, r4, i5 = (
        field("v", 0, 0, 1), field("Ixt", 0, 1, 1), field("Rxx", 0, 2),
        field("Ixxx", 0, 3), field("Rxxxx", 0, 4), field("Ixxxxx", 0, 5))
    r2t, i3t = field("Rxxt", 0, 2, 1), field("Ixxxt", 0, 3, 1)
    p, px, pxx, pxxx = (field("Rb", 1), field("Ixb", 1, 1),
                         field("Rxxb", 1, 2), field("Ixxxb", 1, 3))
    pt, pxt = field("Rbt", 1, 0, 1), field("Ixbt", 1, 1, 1)
    D = field("D", 2, 0, 0, "-.0540", "-.0538")
    z_x, z_xx, z_t = field("Rxc", 2, 1), field("Ixxc", 2, 2), field("Ict", 2, 0, 1)
    d, dx, both = field("Rbb", 3), field("Ixbb", 3, 1), field("Ibc", 4)
    assert v[1] < 0 and D[1] < 0
    rtt = check("Rtt", add(r2, divide(v, -2)))
    ixtt = check("Ixtt", add(i3, divide(ix, -2)))
    slope = check("T1", divide(p, mul(-1, v)))
    curve = check("T2", divide(add(d, mul(2, slope, pt), mul(slope, slope, rtt)), mul(-1, v)))
    A = check("A", mul(-1, add(px, mul(ix, slope))), ".556", ".557")
    s2 = check("s2", add(dx, mul(2, pxt, slope), mul(slope, slope, ixtt), mul(curve, ix)))
    H = check("H", divide(r2, mul(-2, v)))
    v1 = check("v1", add(pt, mul(rtt, slope)))
    H1 = check("H1", divide(add(pxx, mul(r2t, slope), mul(2, H, v1)), mul(-2, v)))
    B = check("B", add(divide(i3, 6), mul(H, ix)), ".01515", ".01518")
    D1 = check("D1", add(both, mul(z_t, slope)))
    B1 = check("B1", add(divide(add(pxxx, mul(i3t, slope)), 6),
                         mul(H1, ix), mul(H, add(pxt, mul(ixtt, slope)))))
    K = check("K", divide(add(r4, mul(12, H, r2t), mul(12, H, H, rtt)), mul(-24, v)))
    M = check("M", divide(z_x, mul(-1, v)))
    E = check("E", divide(add(i5, mul(20, H, i3t), mul(120, K, ix),
                              mul(60, H, H, ixtt)), 120))
    F = check("F", add(divide(z_xx, 2), mul(H, z_t), mul(M, ix)))
    V = check("V", add(mul(H, rtt), divide(r2t, 2)))
    assert A[0] > 0 and H[1] < 0 and B[0] > 0
    X = check("X", root(divide(A, B)), "6.057", "6.059")
    G = check("G", mul(-1, H, X, X), "22.42", "22.43")
    C = check("C", divide(mul(-2, A, X), mul(3, root(3), D)), "24.07", "24.08")
    terms = [check("k_s", divide(mul(-3, s2), mul(4, A)), "-1.9", "-1.7"),
             check("k_B", divide(B1, mul(-2, B)), "-13.7", "-13.5"),
             check("k_E", divide(mul(E, A), mul(-6, B, B)), "-18.3", "-18.1"),
             check("k_D", divide(D1, mul(-1, D)), "-7.6", "-7.3"),
             check("k_F", divide(mul(F, A), mul(-3, B, D)), "12.1", "12.4")]
    kappa = check("kappa", add(*terms), "-29", "-28")
    check("without_E", add(*terms[:2], *terms[3:]), "-10.8", "-10.4")
    check("without_F", add(*terms[:-1]), "-41.3", "-40.8")

    coeff = [divide(s2, mul(2, A)), divide(B1, B), divide(mul(E, A), mul(B, B)),
             divide(mul(D1, C), mul(A, X)), divide(mul(F, X, C), A)]
    exponents = [1, 3, 5, 0, 2]

    def scaled(y, rho, derivative=False):
        return add(*(mul(value, n if derivative else 1,
                         rho if i >= 3 else 1, *([y]*(n-int(derivative))))
                     for i, (value, n) in enumerate(zip(coeff, exponents))
                     if n or not derivative))

    # Also substitute in the unsimplified formula at the double root.
    k = divide(2, mul(3, root(3)))
    raw = divide(scaled(divide(-1, root(3)), 1), k)
    assert max(raw[0], kappa[0]) <= min(raw[1], kappa[1])
    eta = check("eta", divide(scaled(1, 0), -2), "-70", "-68")
    gamma = check("gamma", add(mul(2, eta),
                               divide(add(mul(X, X, H1), mul(X, X, X, X, K)),
                                      mul(-1, G))), "-148", "-145")
    check("share", divide(mul(2, eta), gamma), ".93", ".95")
    y, rho = (R(118565896, 10**8), R(118565898, 10**8)), R(5, 4)
    checks = [check(name, add(t**3-t, mul(-rho, k)), lo, hi)
              for t, name, lo, hi in [(y[0], "P_left", "", "0"), (y[1], "P_right", "0", "")]]
    if checks[0][1] < 0 < checks[1][0]:
        py = add(mul(3, y, y), -1)
        assert py[0] > 0
        pos = check("position", divide(scaled(y, rho), mul(-1, py)), "-102", "-100")
        height = add(mul(X, X, H1, y, y), mul(X, X, X, X, K, y, y, y, y),
                     mul(X, M, C, rho, y))
        check("time", add(mul(2, pos, y), divide(height, mul(-1, G))), "-241", "-238")
        speed = divide(add(v1, mul(V, X, X, y, y)), v)
        check("determinant", add(mul(6, pos, y), scaled(y, rho, True),
                                 mul(py, speed)), "507", "514")
    assert not rows, rows.keys()
    print("257", "full replay" if full else "conditional on polynomial summaries",
          "71 steps, 5 parameter fields, misses", missed, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    verify(options.replay, options.details)
