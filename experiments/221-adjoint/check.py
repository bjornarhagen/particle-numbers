"""Independent piecewise-polynomial replay for the dual Green identities."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import comb, factorial, floor, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT, ROT, MOM = 1 << 80, 1 << 96, 1 << 88
T0 = R((48707084491 << 40)//10**10, 1 << 40)
HALF = (T0-R(77, 16))/2
NODES = [R(0)]+[HALF+R(j, 16) for j in range(78)]+[T0]
H = [b-a for a, b in zip(NODES, NODES[1:])]
D = R(29591675057, 10**11)
TOL = R(3, 10**11)
PI = R(314159, 100000), R(31416, 10000)
DEGREES = [[i+33*(n-i) for i in range(n+1)] for n in range(33)]
POSITIONS = [sum(DEGREES[:n+1], []) for n in range(33)]
RAD = 1 << 37
K, MC = 216, 1089
BIAS = sum(1 << ((j+1)*K-1) for j in range(MC))


def read(table, folder=None):
    source = HERE/(table+".csv")
    if not source.exists() and folder is not None:
        source = HERE.parent/folder/source.name
    with source.open(newline="") as stream:
        yield from csv.DictReader(stream)


def keyed(table, *keys):
    result = {}
    for entry in read(table):
        key = tuple(int(entry[k]) for k in keys)
        assert key not in result
        result[key] = {k: R(v) for k, v in entry.items() if k not in keys}
    return result


def setup():
    assert len(H) == 79 and H == H[::-1] and min(H) > 0 and max(H) == R(1, 16)
    assert T0*TOL > R(11, 10**11)
    assert R(48707084490, 10**10) < T0 < R(48707084492, 10**10)
    assert max(T0-R(48707084490, 10**10), R(48707084492, 10**10)-T0) < R(11, 10**11)
    assert R(149, 512) < R(3, 10)
    base = R(26, 10**15)
    assert (5*base+(R(1, 10**10)+5*base/4+28*base)/16)*R(20, 7) < R(2, 10**11)
    e = R(5, 4)**33/factorial(33)
    assert e+R(2, ROT) < R(4, ROT)
    assert 128*R(6, ROT)*(1+R(4, ROT))**128 < R(1, 2**84)
    for x, b in [(R(2), 8), (R(5, 4), 4), (R(1, 64), 2)]:
        assert (1+x/(256-x))**256 < b
    assert R(15, 4*10**11)+2*e+2*R(1, 64)**17/factorial(17)+R(17, UNIT) < R(5, 10**11)
    pi = [sum(R((-1)**j, 2*j+1)*(R(16, 5**(2*j+1))-R(4, 239**(2*j+1)))
              for j in range(n)) for n in (14, 15)]
    assert PI[0] < pi[0] < pi[1] < PI[1]


def refs():
    records, costs, bound = [], [], 0
    for r in read("steps", "156-persist"):
        if r["id"] != "2":
            continue
        assert int(r["step"]) == 1+len(records)
        arr = list(map(int, r["coefficients"].split()))
        assert len(arr) == 4369
        rows = [arr[j:j+257] for j in range(0, len(arr), 257)]
        nr = [sum(map(abs, col)) for col in zip(*rows)]
        bound = max(bound, sum(abs(i)*c for i, c in enumerate(nr, -128))+
                    64*sum(k*sum(map(abs, row)) for k, row in enumerate(rows)))
        costs.append(R(578, MOM)+R(306, UNIT)+R(sum(nr), UNIT << 81)+
                     R(sum(c*abs(k)**17 for k, c in enumerate(nr, -128)),
                       UNIT*(1 << 102)*factorial(17)))
        records.append(rows)
        if len(records) == 78:
            break
    assert len(records) == 78
    allowance = R(2, 10**11)+R(15, 10**11)*(R(bound, 4*UNIT)+R(2, 10**10))
    return records, [a+allowance for a in costs]


@lru_cache(maxsize=None)
def powers(x):
    x /= 4
    c, s = R(1), R(0)
    for j in range(32, 0, -1):
        c, s = 1-s*x/j, c*x/j
    a, b = floor(c*ROT), floor(s*ROT)
    out = [(ROT, 0)]
    for _ in range(128):
        y, z = out[-1]
        out.append(((a*y-b*z) >> 96, (b*y+a*z) >> 96))
    return out


POWERS = [[k**n for k in range(1, 129)] for n in range(17)]


def coefficients(row, angles):
    # Sum positive and negative harmonics together, then apply i^j.
    even = [(0, 0)]
    odd = [(0, 0)]
    for k in range(1, 129):
        e = row[128+k]+row[128-k]
        o = row[128+k]-row[128-k]
        a, b = angles[k]
        even.append((a*e, b*o))
        odd.append((a*o, b*e))
    result = []
    for j, weight in enumerate(POWERS):
        u, v = (row[128]*ROT if not j else 0), 0
        for m, (x, y) in zip(weight, (even if j % 2 == 0 else odd)[1:]):
            u += m*x
            v += m*y
        u, v = [(u, v), (-v, u), (-u, -v), (v, -u)][j % 4]
        divisor = factorial(j) << (88+6*j)
        result.append((u//divisor, v//divisor))
    return result


def multiply_affine(poly, degree, c, a, b):
    change = [0]*MC
    for p in POSITIONS[degree]:
        y = poly[p]
        change[p] += c*y
        change[p+1] += a*y
        change[p+33] += b*y
    return change


def horner(moments, part, offset, h, l):
    # Homogeneous denominators grow by one factor of RAD at each step.
    c, x, y = [int(u*RAD) for u in (offset, 16*h, 16*l)]
    assert (R(c, RAD), R(x, RAD), R(y, RAD)) == (offset, 16*h, 16*l)
    whole = None
    for j in reversed(range(17)):
        line = [0]*MC
        line[0] = moments[16][j][part]
        for n in reversed(range(16)):
            line = multiply_affine(line, 15-n, c, -x, -y)
            line[0] += moments[n][j][part] << (37*(16-n))
        if whole is None:
            whole = line
        else:
            whole = multiply_affine(whole, 31-j, 0, -x, y)
            for p in POSITIONS[16]:
                whole[p] += line[p] << (37*(16-j))
    bits = 88+37*32
    truncation = sum(abs(whole[p]) for k in range(17, 33) for p in DEGREES[k])
    out = [0]*MC
    for p in POSITIONS[16]:
        out[p] = whole[p] >> (bits-80)
    return out, R(truncation, 1 << bits)


def unpack(z):
    data = (z+BIAS).to_bytes(27*MC, "little")
    return [int.from_bytes(data[p:p+27], "little")-(1 << 215)
            for p in range(0, len(data), 27)]


def jacobian(x, y):
    # Polynomial squares packed at stride 33, digits with sign centered at zero.
    assert 4*(sum(map(abs, x))+sum(map(abs, y)))**2 < 1 << 215
    a, b = (sum(row[i] << (i*K) for i in POSITIONS[16]) for row in (x, y))
    c = unpack((a+b)*(a-b))
    s = unpack(a*a+b*b)
    v = unpack(-2*a*b)
    op = [(0, 0, 0)]*MC
    for p in POSITIONS[32]:
        alpha = (17*UNIT**2//16 if not p else 0)-2*s[p]
        op[p] = alpha-c[p], v[p], alpha+c[p]
    return op


def pick(x):
    out = floor(x+R(1, 2))
    assert -1 <= 2*(x-out) < 1
    return out


def boundary(j, field, op, e, previous):
    width = H[j]
    nominal = NODES[j]-T0
    shift = R(1)
    for n in range(32, 0, -1):
        shift = 1+nominal*shift/(4*n)
    exponential = []
    for n in range(17):
        exponential.append(floor(shift*UNIT))
        shift *= width/(4*n+4)
    y = [(D*a/(2*UNIT**2), D*b/(2*UNIT**2)) for a, b, _ in op[::33]]
    u = [[0, 0] for _ in range(33)]
    for m, val in enumerate(exponential):
        for n in range(17):
            for part in (0, 1):
                u[m+n][part] -= 2*val*field[1-part][33*n]
    u = [(R(a, UNIT**2), R(b, UNIT**2)) for a, b in u]
    starts = [[tuple(map(sum, zip(*line)))] for line in previous]
    starts[0].extend([(0, 0)]*16)
    errors = []
    for idx, (coeff, est) in enumerate(((y, 21*e+R(745, 2*10**11)), (u, 2*e+R(112, 10**11))), 1):
        for n in range(1, 17):
            starts[idx].append(tuple(pick(c*UNIT*width/n) for c in coeff[n-1]))
        errors.append(width*(est+sum(abs(a)+abs(b) for a, b in coeff[16:]))+
                      sum(R(i, UNIT) for i in range(1, 17)))
    val = sum(q[1]*2*width/((n+1)*D) for n, q in enumerate(y))
    return starts, errors, (val, width*(42*e+149*TOL))


COMBOS = [POSITIONS[14-k] if k <= 14 else [] for k in range(17)]


def solve(a_axis, b_axis, size, op, matrix_norm, e, diagonal):
    assert a_axis[0] == b_axis[0]
    u, v = [0]*MC, [0]*MC
    mass = [0]*17
    right = [[0, 0] for _ in range(17)]
    upper = [[0, 0] for _ in range(17)]
    trace = [0]*17
    numerator = size.numerator
    den = size.denominator*UNIT**2
    roundoff = 0
    for degree, indices in enumerate(DEGREES[:17]):
        for pos in indices:
            j, i = divmod(pos, 33)
            if i == 0:
                x, y = b_axis[j]
            elif j == 0:
                x, y = a_axis[i]
            else:
                d = den*i*j
                x, y = ((z*numerator+d//2)//d for z in (u[pos], v[pos]))
                assert -d <= 2*(u[pos]*numerator-d*x) < d
                assert -d <= 2*(v[pos]*numerator-d*y) < d
                roundoff += i*j
            for k in COMBOS[degree]:
                r, s, t = op[k]
                p = pos+k+34
                u[p] += x*r+y*s
                v[p] += y*t+x*s
            mass[degree] += abs(x)+abs(y)
            upper[i][0] += x
            upper[i][1] += y
            right[j][0] += x
            right[j][1] += y
            if diagonal:
                for l in range(i+1):
                    trace[j+l] += (-1)**l*y*comb(i, l)
    tail = sum(c*sum(mass[max(0, 15-n):]) for n, c in enumerate(matrix_norm))
    err = R(roundoff, UNIT)+size*R(tail, UNIT**3)
    err += size*(42*e+R(1043, 10**11))*R(sum(mass), UNIT)
    return list(map(tuple, upper)), list(map(tuple, right)), trace, err


def replay(details):
    nodes, allowance = refs()
    records = keyed("panels", "i", "j")
    traces = {}
    for r in read("traces"):
        key = int(r["i"]), int(r["j"])
        assert key not in traces
        traces[key] = (R(r["left"]), R(r["width"]),
                       [list(map(int, r[k].split())) for k in "XYU"])
    growth = {int(r["step"]): R(r["growth"]) for r in read("cone", "217-variational")
              if R(r["mass"]) == R(3, 2)}
    assert len(growth) == 78
    errors = [20*growth[78]*(R(2, 10**11)+R(1, UNIT)), R(0), R(0)]
    prev = [[(0, pick(D*UNIT))], [(0, 0)], [(0, 0)]]
    sides = {}
    first = []
    segments = []
    low = high = 0
    for i in range(79):
        for j in range(79-i):
            key = i, j
            ledger = records.pop(key)
            x0 = NODES[j]-NODES[i]
            t0 = T0-NODES[j]-NODES[i]
            h, l = H[i], H[j]
            tick = int(ledger["tick"])
            assert tick == ledger["tick"] and tick-1 < 16*t0*(1+TOL) <= tick
            factor = 20*growth[tick]
            n = 77 if i+j == 0 else int(16*(t0-(l if i else h)))
            sigma = 16*t0-n
            assert 0 <= n <= 77 and sigma <= 1 and sigma-16*(h+l) >= -1
            power = powers(x0)
            moments = [coefficients(row, power) for row in nodes[n]]
            x, tx = horner(moments, 0, sigma, h, l)
            y, ty = horner(moments, 1, sigma, h, l)
            e = ledger["E"]
            assert (e*UNIT).denominator == 1 and e < R(1, 100)
            assert e-R(1, UNIT) < allowance[n]+tx+ty <= e, (i, j, e)
            op = jacobian(x, y)
            totals = [sum(abs(op[p][0])+2*abs(op[p][1])+abs(op[p][2]) for p in group)
                      for group in DEGREES]
            bnd = [0, 0]
            ray = (0, 0)
            if i == 0:
                prev, bnd, ray = boundary(j, (x, y), op, e, prev)
                side = prev
                first.append([[(-a, b) for a, b in line] for line in side])
                for r in (1, 2):
                    errors[r] += 2*factor*bnd[r-1]
                low += ray[0]-ray[1]
                high += ray[0]+ray[1]
            else:
                side = sides.pop(j)
            assert ledger["right_Y"] == bnd[0] and ledger["right_U"] == bnd[1]
            assert ledger["ray"] == ray[0] and ledger["ray_error"] == ray[1]
            if j == 0:
                top = first[i]
            diagonal = i+j == 78
            output = [solve(top[r], side[r], h*l, op, totals, e, diagonal) for r in range(3)]
            for r, kind in enumerate("XYU"):
                assert ledger[kind] == output[r][3], (i, j, kind)
                errors[r] += output[r][3]*factor
            if not diagonal:
                top = [q[0] for q in output]
                sides[j] = [q[1] for q in output]
            else:
                left, width, saved = traces.pop(key)
                assert h == l and width == 2*l and left == x0-l
                assert [q[2] for q in output] == saved
                segments.append((left, width, saved))
        if details and i % 8 == 0:
            print("221 verified cell row", i, flush=True)
    assert not (records or traces or sides)
    t = -T0
    for x, width, _ in segments[::-1]:
        assert x == t
        t += width
    assert t == T0
    return errors, (low, high), segments


def bounds(table, folder, **filters):
    row, = [r for r in read(table, folder) if
            all(str(v) == r[k] for k, v in filters.items())]
    lo, hi = R(row["lower"]), R(row["upper"])
    assert lo <= hi
    return lo, hi


def norm_squared_to_bounds(out):
    assert out > 0
    a = R(314159, 50000)*(1-TOL)*out
    b = R(31416, 5000)*(1+TOL)*out
    x = isqrt(floor(a*2**128))
    y = isqrt(floor(b*2**128))
    return R(x, 2**64), R(y+(y*y < b*2**128), 2**64)


def interval_mul(x, y):
    vals = [a*b for a, b in product(x, y)]
    return min(vals), max(vals)


def add_error(bounds, amount):
    return bounds[0]-amount, bounds[1]+amount


def paired(segment_list, kappa, nu):
    # Change basis on each segment before taking any inner products.
    den = lcm(kappa.denominator, nu.denominator)
    u, v = int(den*kappa), int(den*nu)
    unit = den*UNIT
    pairs = ["XX", "BB", "BI", "BH", "HH", "II"]
    sums = {label: R(0) for label in pairs}
    signal = {label: [R(0)]*3 for label in "BI"}
    factor = lcm(*range(1, 34))
    weights = [factor//j for j in range(1, 34)]
    for start, length, (x, y, a) in segment_list:
        b = [den*r-u*t for r, t in zip(y, x)]
        i = [den*r-v*t for r, t in zip(a, x)]
        pieces = dict(X=[den*r for r in x], B=b, I=i, H=[4*r+t for r, t in zip(b, i)])
        for row in pairs:
            first, second = (pieces[j] for j in row)
            acc = sum(r*sum(w*s for s, w in zip(second, weights[j:]))
                      for j, r in enumerate(first))
            sums[row] += length*R(acc, factor*unit**2)
        # Cosine polynomial at start+length z by affine Horner composition.
        wave = [R(1, factorial(48))]
        for n in reversed(range(48)):
            wave = [first*start+second*length for first, second
                    in zip(wave+[0], [0]+wave)]
            if n % 2 == 0:
                wave[0] += R((-1)**(n//2), factorial(n))
        for key in "BI":
            terms = pieces[key]
            span = length/(2*unit)
            signal[key][0] += span*sum(R(c, n+1) for n, c in enumerate(terms))
            signal[key][2] += span*sum(map(abs, terms))
            signal[key][1] += span*sum(value*sum(R(t, i+j+1) for i, t in enumerate(terms))
                                        for j, value in enumerate(wave))
    return sums, signal


def verify(details):
    setup()
    costs, p, segments = replay(details)
    items = {}
    checks = {}
    for row in read("bounds"):
        assert row["item"] not in items
        items[row["item"]] = R(row["lower"]), R(row["upper"])
    for row in read("controls"):
        assert row["test"] not in checks
        checks[row["test"]] = row

    def note(key, pair):
        if not isinstance(pair, tuple):
            pair = (pair, pair)
        assert items.pop(key) == pair, key
        if details and key in ("P", "norm_B", "norm_I", "S0", "C0", "allowance_I",
                                "allowance_H", "allowance_shared"):
            print(key, tuple(map(float, pair)))

    def compare(key, x, y, more=True):
        row = checks.pop(key)
        assert R(row["x"]) == x and R(row["y"]) == y
        assert int(row["predicted_gt"]) == more
        assert int(row["observed_gt"]) == (x > y)
        status = x > y if more else x < y
        assert int(row["passed"]) == status
        if not status and details:
            print("221 missed", key)

    note("P", p)
    assert p[1] < 0
    k, s = [bounds("nodes", "183-slips", test=test) for test in ("curvature", "slope")]
    d = bounds("constants", "196-cap", item="d")
    assert max(abs(r-D) for r in d) < R(2, 10**11)
    assert d[0] > 0 and s[0] > 0 and k[1] < 0
    converted = [r for r in read("quadrature", "199-imaginary") if
                 r["freq"] == "0" and int(r["slabs"]) == 16]
    assert sorted(int(r["step"]) for r in converted) == list(range(1, 79))
    z = tuple(4*sum(sign*R(r["spatial_error"])-R(r["spatial"]) for r in converted)
              for sign in (-1, 1))
    for key, val in zip(["k", "s", "d", "Z"], [k, s, d, z], strict=True):
        note(key, val)
    inv = 1/s[1], 1/s[0]
    a, b = interval_mul(k, inv), interval_mul(z, inv)
    c = a[0]*4+b[0], a[1]*4+b[1]
    ka, nu = sum(a)/2, sum(b)/2
    note("kappa", ka)
    note("nu", nu)
    matrix, measurements = paired(segments, ka, nu)
    dx, dy, du = costs
    upper = norm_squared_to_bounds(matrix["XX"])
    note("nominal_X", upper)

    def extra(interval, center):
        return max(abs(r)*dx+abs(r-center)*upper[1] for r in interval)
    eb = dy+extra(a, ka)
    ei = du+extra(b, nu)
    separate = ei+4*eb
    joint = du+4*dy+extra(c, nu+4*ka)
    names = ["X", "Y", "U", "B", "I", "H", "H_shared"]
    for key, value in zip(names, [dx, dy, du, eb, ei, separate, joint], strict=True):
        note("eps_"+key, value)
    dn = add_error(norm_squared_to_bounds(matrix["BB"]), eb)
    un = add_error(norm_squared_to_bounds(matrix["II"]), ei)
    assert dn[0] > 0
    note("norm_B", dn)
    note("norm_I", un)
    cases = []
    for tag, mode, err in [("I", "I", ei), ("H", "H", separate), ("shared", "H", joint)]:
        z2 = matrix[mode*2]
        mixed = matrix["B"+mode]
        den = matrix["BB"]
        sq = (den*z2-mixed**2)/den
        upper = norm_squared_to_bounds(z2)[1]
        penalty = ((dn[0]+eb)*err+eb*upper)/dn[0]
        note("allowance_"+tag, penalty)
        cases.append((sq, penalty))
    assert cases[0][0] == cases[1][0] == cases[2][0]
    compare("original_prediction", cases[0][1], cases[1][1])
    compare("shared_vs_H", cases[1][1], cases[2][1])
    compare("shared_vs_I", cases[0][1], cases[2][1])
    around = norm_squared_to_bounds(cases[0][0])
    note("nominal_S0", around)
    result = add_error(around, min(e for _, e in cases))
    note("S0", result)
    coef = [(2*q*r-4*c)/e for q, r, c, e in product(p, s, k, d)]
    assert min(coef) > 0
    note("numerator", (min(coef), max(coef)))
    if result[0] > 0:
        interval = min(coef)/result[1], max(coef)/result[0]
        note("C0", interval)
        compare("cost_low", interval[0], R(26, 25))
        compare("cost_high", interval[1], R(57, 50), False)
    compare("S_low", result[0], R(47, 10))
    compare("S_high", result[1], R(51, 10), False)
    compare("unrestricted", un[0], 4*result[1])
    for key, err in [("B", eb), ("I", ei)]:
        constant, harmonic, abs_bound = measurements[key]
        err += abs_bound*(R(18, 10**11)+R(5**49, factorial(49)))
        for label, center in [(0, constant), (4, harmonic)]:
            name = key+"_"+str(label)
            note(name, (center-err, center+err))
            low, high = bounds("slopes", "199-imaginary", moving=1, slabs=16,
                               freq=label, test=key)
            radius = (high-low)/2+err
            offset = (high+low)/2
            compare("overlap_"+name, radius, abs(center-offset))
            compare("reverse_"+name, abs(center+offset), radius)
    assert not items and not checks
    print("221 full characteristic cells, edge traces and functional norms verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
