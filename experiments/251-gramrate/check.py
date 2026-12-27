"""251. Reconstruct every cell via the 221 independent Horner transformation."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, comb, floor, ceil, lcm, isqrt
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parent
S = 1 << 80
D = F((48707084490933115*2**40+5*10**15)//10**16, 1 << 40)
R = F(1, 2*10**12)
WIDTH = (D-F(77, 16))/2
GRID = [F(0)]+[WIDTH+F(k, 16) for k in range(78)]+[D]
H = [b-a for a, b in zip(GRID, GRID[1:])]
TAGS = "X Y U Xd Yd Ud".split()
SCRIPT = ROOT/"replay221.py"
REF = run_path(str(SCRIPT if SCRIPT.exists() else ROOT.parent/"221-adjoint"/"check.py"))
DEG, POS = REF["DEGREES"], REF["POSITIONS"]
assert H == H[::-1] and REF["UNIT"] == S and REF["RAD"] == 1 << 37
assert min(H) > 0 and max(H) == F(1, 16)


def rows(name, fallback=""):
    csv.field_size_limit(2**20)
    path = ROOT/(name+".csv")
    if not path.exists():
        path = ROOT.parent/fallback
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            assert None not in r and None not in r.values()
            yield r


def dictionary(source, *keys):
    data = {}
    for row in source:
        k = tuple(row[name] for name in keys)
        assert k not in data
        data[k] = row
    return data


def lower(x):
    return F(x*S//1, S)


def upper(x):
    return -lower(-x)


def quantize(x):
    n = int((2*x+1)//2)
    assert -1 <= 2*(x-n) < 1
    return n


def center(i):
    return sum(i)/2


def quad(t):
    return t, t


def add(*terms):
    return tuple(sum(group) for group in zip(*terms))


def mul(*terms):
    lo = hi = F(1)
    for interval in terms:
        if not isinstance(interval, tuple):
            interval = quad(interval)
        values = [x*z for z in interval for x in (lo, hi)]
        lo, hi = min(values), max(values)
    return lo, hi


def div(x, y):
    assert y[0]*y[1] > 0
    return mul(x, (1/y[1], 1/y[0]))


def sup(y):
    return max(map(abs, y))


def away(x):
    return max(F(0), x[0], -x[1])


def root(y):
    assert y[0] >= 0
    a = isqrt(y[0]*S*S//1)
    b = isqrt(ceil(y[1]*S*S)-1)+1 if y[1] else 0
    assert a*a <= y[0]*S*S <= y[1]*S*S <= b*b
    return F(a, S), F(b, S)


def endpoints(row):
    return F(int(row["lo80"]), S), F(int(row["hi80"]), S)


INPUT = {r["name"]: endpoints(r) for r in rows("scalar", "250-rayrates/bounds.csv")}
RHO, RATE = [mul(F(1, 1)/D, INPUT[k]) for k in ("T", "Tdot")]
q = center(RATE)
d, dd = [INPUT[k] for k in ("d", "ddot")]
E, ED = center(d), center(dd)
PI = F(314159, 10**5), F(31416, 10**4)
assert sup(add(INPUT["T"], quad(-D))) <= R


def build_refs():
    for x, cap in ((F(21, 64), 2), (F(5, 4), 4), (F(2), 8)):
        assert (256/(256-x))**256 < cap
    rem = F(5, 4)**33/factorial(33)
    assert rem+F(2, 2**96) < F(4, 2**96)
    assert 128*F(6, 2**96)*(1+F(4, 2**96))**128 < F(1, 2**84)
    assert rem+F(2, 64**17*factorial(17))+F(17, S) < F(20, S)
    waves = (r for r in rows("steps", "156-persist/steps.csv") if int(r["id"]) == 2)
    sine = (r for r in rows("tangent", "189-perturb/tangent.csv") if r["input"] == "sin")
    refs, touched, rates = [], [], []
    big = [0]*7
    for r in rows("steps250", "250-rayrates/steps250.csv"):
        one, two = next(waves), next(sine)
        assert int(one["step"]) == int(two["step"]) == int(r["step"]) == 1+len(refs)
        def unpack(entry, k):
            flat = list(map(int, entry["coefficients"].split()))
            assert len(flat) == 17*k
            pad = [0]*((257-k)//2)
            return [pad+flat[j:j+k]+pad for j in range(0, len(flat), k)]
        a, b = unpack(one, 257), unpack(two, 161)
        tx = [[16*j*x for x in a[j]] for j in range(1, 17)]+[[0]*257]
        xx = [[m*x for m, x in enumerate(line, -128)] for line in a]
        refs.append([a, tx, xx, b])
        y, first, second, z, dx = [F(int(r[k]), 1 << 128)
                                   for k in ("Y", "d1", "d2", "Yp", "q1")]
        def size(field, order):
            return F(sum(abs(x*m**order) for row in field for m, x in enumerate(row, -128)),
                     S*4**order)
        dt = F(sum(j*sum(map(abs, line)) for j, line in enumerate(b))*16, S)
        claimed = [size(tx, 0)+first+5*y/4, size(a, 1)+first, size(a, 2)+second,
                   size(tx, 1)+second+first/4, size(b, 0)+5*z,
                   dt+dx+5*z/4, size(b, 1)+dx]
        big = [max(v, ceil(x)) for v, x in zip(big, claimed)]
        touched.append([y, first, z, size(b, 0), int(one["integral"]), int(two["integral"])])
        rates.append(F(r["growth"]))
    assert len(refs) == len(rates) == 78
    ut, ux, uxx, utx, p, pt, px = big
    y, dx, z, p0, iw, ip = map(max, zip(*touched))
    assert 6*(5*y+ut*R)+27*sup(add(quad(-1), mul(RHO, RHO))) < F(1, 64)
    den = S**3*256*lcm(*range(1, 50))
    eb = 10*(y+F(iw, den))
    assert eb*4096 < 5
    pb = 10*(z+F(ip, den)+F(9, 8)*eb*p0)
    deriv = 2*dx+F(27, 8)*eb+F(56*iw, den)
    shift = [eb+R*(ut+ux), deriv+eb/4+R*(uxx+F(ut, 2)+24+utx),
             4*(deriv+R*(utx+uxx)), pb+R*(pt+px)]

    def error(data):
        sums = [sum(map(abs, col)) for col in zip(*data)]
        power = sum(abs(k)**17*term for k, term in enumerate(sums, -128))
        return F(power, S*64**17*factorial(17))+F(sum(sums), S<<81)+F(578, 2**88)+F(306, S)
    gaps = [[r+error(w) for r, w in zip(shift, row)] for row in refs]
    mx = p+sup(RATE)*(5*ut+6*ux)
    growth = 18*RHO[1]*(3*sup(RATE)+RHO[1]*mx)
    product = F(1)
    stack = F(0)
    scale = []
    for v in rates:
        assert v >= 1
        product = F(-(-v*product*2**128//1), 2**128)
        stack = upper(stack+v)
        scale.append([20*product*RHO[1], 20*product*(sup(RATE)+stack*growth*RHO[1]/24)])
    return refs, gaps, big, mx+1, scale


def transformed(fields, gaps, h, l, t, x, sigma, movement):
    phasor = REF["powers"](x)
    parts = []
    errs = []
    for field, e in zip(fields, gaps):
        moments = [REF["coefficients"](coeff, phasor) for coeff in field]
        a, u = REF["horner"](moments, 0, sigma, h, l)
        b, v = REF["horner"](moments, 1, sigma, h, l)
        parts.append((a, b))
        errs.append(upper(e+u+v))
    state, dt, dx, chi = parts
    gaps = errs[3]+D*(abs(q)*(errs[1]+errs[2]/4)+sup(add(RATE, quad(-q)))*movement)
    change = []
    base = q.denominator << 43
    for k in (0, 1):
        a1, a2, a3 = [int(q*f*base) for f in (t, -h, -l)]
        c1, c2, c3 = [int(q*f*base/4) for f in (x, -h, l)]
        d1 = REF["multiply_affine"](dt[k], 16, a1, a2, a3)
        d2 = REF["multiply_affine"](dx[1-k], 16, c1, c2, c3)
        values = [i+(-1)**(k+1)*j for i, j in zip(d1, d2)]
        gaps += F(sum(abs(values[p]) for p in DEG[17]), base*S)
        col = [0]*1089
        for p in POS[16]:
            col[p] = chi[k][p]+values[p]//base
        change.append(col)
    return state, change, errs[0], upper(gaps+F(306, S))


def operator(state, change, e, ev, peak):
    assert e < F(1, 100) and ev < 1
    op = REF["jacobian"](*state)
    aux = REF["jacobian"](*change)
    both = REF["jacobian"](*[[x+y for x, y in zip(a, b)] for a, b in zip(state, change)])
    # Polarize the quadratic part to recover DA(W)[V] independently.
    dot, dm = [(0, 0, 0)]*1089, [(0, 0, 0)]*1089
    coef = 2*q
    for u in POS[32]:
        dot[u] = tuple(both[u][i]-op[u][i]-aux[u][i]+
                       (17*S*S//16 if u == 0 and i != 1 else 0) for i in range(3))
        dm[u] = tuple(op[u][i]*coef.numerator+dot[u][i]*coef.denominator for i in range(3))

    def discrepancy(term, value, order=0):
        delta = sup(add(term, quad(-value)))
        if order:
            return delta*(42*peak)+abs(value)*(42*ev+6*e*peak)
        return 149*delta+abs(value)*42*e

    me = discrepancy(mul(RHO, RHO), 1)
    de = discrepancy(mul(2, RHO, RATE), 2*q)+discrepancy(mul(RHO, RHO), 1, 1)
    y0 = discrepancy(mul(RHO, d), E)/2
    y1 = (discrepancy(add(mul(RHO, dd), mul(RATE, d)), E*q+ED)+
          discrepancy(mul(RHO, d), E, 1))/2
    ee = R/4+F(20, S)
    ef = R/D+ee
    dh = sup(add(RATE, quad(-q)))+abs(q)*(ee+R/4)
    u0 = 6*ef+2*e*(1+ee)
    u1 = 2*(3*dh+peak*ef+(1+ee)*(ev+abs(q)*e))
    return op, dot, dm, me, de, [F(0), y0, u0, F(0), y1, u1]


def edge(width, time, state, changes, op, dot, physical, old):
    expo = F(1)
    for j in range(32, 0, -1):
        expo = 1-time*expo/(4*j)
    moments = []
    for j in range(17):
        moments.append(floor(expo*S))
        expo *= width/(4*j+4)
    vals = [[[F(0), F(0)] for n in range(34)] for k in TAGS]
    for k in (0, 1):
        for n in range(33):
            m, v = op[33*n][k], dot[33*n][k]
            vals[1][n][k] = m*E/(2*S*S)
            vals[4][n][k] = ((q*E+ED)*m+E*v)/(2*S*S)
        # Build W and (1-t/4)W*q+V before multiplying by exponential.
        plain = state[1-k][::33][:17]
        product = changes[1-k][::33][:17]+[0]
        for i, entry in enumerate(plain):
            product[i] += q*(1-time/4)*entry
            product[i+1] += q*width*entry/4
        for dst, column in ((2, plain), (5, product)):
            for j, v in enumerate(column):
                for i, c in enumerate(moments):
                    vals[dst][j+i][k] += F(-2*c*v, S*S)

    output, limits = [], []
    for k in range(6):
        line = [tuple(map(sum, zip(*old[k])))]
        for j in range(1, 17):
            line.append(tuple(quantize(v*S*width/j) for v in vals[k][j-1]))
        output.append(line)
        loss = physical[k]+sum(abs(u)+abs(v) for u, v in vals[k][16:])
        limits.append(width*loss+(F(136, S) if k%3 else 0))
    return output, limits


def advance(top, side, op, dm, bounds, area, k, last, score, first):
    # Scatter each completed term to higher orders rather than evaluate
    # the six matrix convolutions anew at every target coefficient.
    scale = (2*q).denominator
    a, b, c, d = [[0]*1089 for _ in range(4)]
    steps = [[[0, 0] for _ in range(17)] for _ in range(4)]
    norm = [[0]*17 for _ in range(2)]
    paths = [[0]*17 for _ in range(2)]
    rounding = 0
    for level, row in enumerate(DEG[:17]):
        for n in row:
            j, i = divmod(n, 33)
            if not i or not j:
                if not i and not j:
                    assert top[k][0] == side[k][0] and top[k+3][0] == side[k+3][0]
                data, r = (side, j) if not i else (top, i)
                x, y = data[k][r]
                s, t = data[k+3][r]
            else:
                rounding += i*j
                mult = area.numerator
                den = area.denominator*i*j*S*S
                def round_next(accum, factor=1):
                    bottom = den*factor
                    num = mult*accum
                    result = (num+bottom//2)//bottom
                    assert -bottom <= 2*(num-bottom*result) < bottom
                    return result
                x, y = round_next(a[n]), round_next(b[n])
                s, t = round_next(c[n], scale), round_next(d[n], scale)
                if first and n == 34 and k == 0:
                    p, r, w = op[0]
                    cx, cy = top[3][0]
                    ds, dt = round_next(p*cx+r*cy), round_next(r*cx+w*cy)
                    score.append(F(max(abs(s-ds), abs(t-dt)), S))
            if level <= 14:
                for m in POS[14-level]:
                    target = n+m+34
                    p, r, w = op[m]
                    u, v, z = dm[m]
                    a[target] += p*x+r*y
                    b[target] += r*x+w*y
                    c[target] += (p*s+r*t)*scale+u*x+v*y
                    d[target] += (r*s+w*t)*scale+v*x+z*y
            for h, pair in enumerate(((x, y), (s, t))):
                norm[h][level] += abs(pair[0])+abs(pair[1])
                for m in (0, 1):
                    steps[2*h][i][m] += pair[m]
                    steps[2*h+1][j][m] += pair[m]
                if last:
                    for u in range(i+1):
                        paths[h][j+u] += pair[1]*comb(i, u)*(-1)**u

    def allowance(weights, f):
        arr, discrepancy, den = bounds[f]
        result = discrepancy*sum(weights)/S
        for level, entries in enumerate(arr):
            result += F(entries*sum(weights[max(0, 15-level):]), den*S**3)
        return area*result

    for j, line in enumerate(steps):
        steps[j] = list(map(tuple, line))
    correction = F(rounding, S)
    first_error = correction+allowance(norm[0], 0)
    second_error = correction+allowance(norm[1], 0)+allowance(norm[0], 1)
    return [(steps[0], steps[1], paths[0], first_error),
            (steps[2], steps[3], paths[1], second_error)]


def replay(scales, details):
    base, gaps, maxima, limit, peak = scales
    ledger = dictionary(rows("panels"), "i", "j")
    cuts = dictionary(rows("traces"), "i", "j")
    errors, corrections = [F(0)]*6, [F(0)]*3
    zero = [(0, 0)]
    old = [[(0, quantize(E*S))], zero, zero, [(0, quantize(ED*S))], zero, zero]
    err_corner = sup(add(d, quad(-E)))+F(1, S)
    errors[0] = peak[-1][0]*err_corner
    corrections[0] = peak[-1][1]*err_corner
    errors[3] = peak[-1][0]*(sup(add(dd, quad(-ED)))+F(1, S))
    first, levels, omitted, traces = [], {}, [], []
    for i in range(79):
        for j in range(79-i):
            key = (str(i), str(j))
            row = ledger.pop(key)
            time, position = D-GRID[i]-GRID[j], GRID[j]-GRID[i]
            tick = int(row["tick"])
            assert tick-1 < 16*time <= tick
            h, l = H[i], H[j]
            n = 77 if i+j == 0 else int(16*(time-(l if i else h)))
            sigma = 16*time-n
            assert 0 <= n <= 77 and -1 <= sigma-16*(h+l) <= sigma <= 1
            w, z, ew, ez = transformed(base[n], gaps[n], h, l, time, position,
                                        sigma, maxima[0]+maxima[1])
            op, dot, dm, me, de, data = operator(w, z, ew, ez, limit)
            for label, val in zip(("E", "V", "M", "Md"), (ew, ez, me, de)):
                assert int(row[label]) == ceil(S*val), (i, j, label)
            edge_error = [F(0)]*6
            if i == 0:
                old, edge_error = edge(l, time, w, z, op, dot, data, old)
                side = old
                first.append([[(-x, y) for x, y in line] for line in old])
            else:
                side = levels.pop(j)
            if j == 0:
                top = first[i]

            def group(matrix):
                return [sum(abs(matrix[n][0])+abs(matrix[n][2])+2*abs(matrix[n][1])
                            for n in line) for line in DEG]

            control = [(group(op), me, 1), (group(dm), de, (2*q).denominator)]
            last = i+j == 78
            outputs = [advance(top, side, op, dm, control, h*l, k, last, omitted,
                               i+j == 0) for k in range(3)]
            parts = [outputs[k%3][k//3] for k in range(6)]
            for k, tag in enumerate(TAGS):
                assert ceil(S*edge_error[k]) == int(row["edge"+tag]), (i, j, tag)
                assert ceil(S*parts[k][3]) == int(row[tag]), (i, j, tag)
                value = parts[k][3]+2*edge_error[k]
                errors[k] += value*peak[tick-1][0]
                if k < 3:
                    corrections[k] += value*peak[tick-1][1]
            if last:
                saved = cuts.pop(key)
                left = F(saved["left"])
                assert h == l and 2*h == F(saved["width"]) and left+h == position
                rays = [list(map(int, saved[k].split())) for k in TAGS]
                assert rays == [r[2] for r in parts]
                traces.append((left, 2*h, rays))
            else:
                top = [r[0] for r in parts]
                levels[j] = [r[1] for r in parts]
        if i%8 == 0 and details:
            print("251 checked row", i, flush=True)
    assert not (levels or ledger or cuts) and len(omitted) == 1
    edge_x = -D
    for left, width, _ in reversed(traces):
        assert left == edge_x
        edge_x += width
    assert edge_x == D
    return errors, corrections, omitted[0], traces


def verify(details):
    stats = dictionary(rows("bounds"), "name")
    controls = dictionary(rows("controls"), "name")
    missed = []
    def record(tag, value):
        a, b = endpoints(stats.pop((tag,)))
        if not isinstance(value, tuple):
            value = quad(value)
        assert (a, b) == (lower(value[0]), upper(value[1])), tag
        return a, b

    def forecast(tag, margin, weak=False):
        row = controls.pop((tag,))
        assert endpoints(row) == (lower(margin), upper(margin)), tag
        ok = margin >= 0 if weak else margin > 0
        assert int(row["passed"]) == ok
        if not ok:
            missed.append(tag)

    scales = build_refs()
    for tag, value in zip("Ut Ux Uxx Utx P Pt Px".split(), scales[2]):
        record(tag, value)
    eps, impulse, mixed, traces = replay(scales, details)

    # Combine traces before taking products. Integrate by coefficient degree.
    def trace(values):
        return [[sum(F(column[i])*center(val) for column, val in zip(data, values))
                 for i in range(17)] for _, _, data in traces]

    def dot(u, v):
        total = F(0)
        for (_, width, _), a, b in zip(traces, u, v):
            product = [F(0)]*33
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    product[i+j] += x*y
            total += width*sum(v/(j+1) for j, v in enumerate(product))
        return mul(2*total/(S*S), PI)

    norms, err = [], []
    cloud = {}
    for j, key in enumerate(TAGS):
        cost = record("sum"+key, eps[j])[1]
        if j >= 3:
            cost += record("var"+key, impulse[j-3])[1]+sup(RATE)*err[j-3]
        err.append(record("eps"+key, cost/RHO[0])[1])
        rays = [r[2][j] for r in traces]
        norms.append(record("norm"+key, root(dot(rays, rays)))[1])

    z, one = quad(F(0)), quad(F(1))
    g, gd, k, kd, ka, kad, nu, nud, delta = [INPUT[key] for key in
        ("G", "Gdot", "K", "Kdot", "kappa", "kappadot", "nu", "nudot", "delta")]
    v = add(mul(ka, g), mul(-1, nu))
    dv = add(mul(kad, g), mul(ka, gd), mul(-1, nud))
    specs = {
        "B": [mul(-1, ka), one, z, z, z, z],
        "H": [v, mul(-1, g), one, z, z, z],
        "Hd": [dv, mul(-1, gd), z, v, mul(-1, g), one]}
    for name, factors in specs.items():
        data = trace(factors)
        e = sum(sup(c)*h+(c[1]-c[0])*n/2 for c, h, n in zip(factors, err, norms))
        err1 = record("eps"+name, e)[1]
        mag = record("norm"+name, root(dot(data, data)))[1]
        cloud[name] = data, err1, mag

    def inner(tag, i):
        primary, pe, pm = cloud["H"]
        secondary, se, sm = cloud[tag]
        gap = (pe+pm)*(se+sm)-pm*sm
        return record("Z"+str(i), add(dot(primary, secondary), (-gap, gap)))

    xx, xy, xz = [inner(name, i) for i, name in enumerate(("H", "Hd", "B"))]
    assert min(xx[0], xz[0], delta[0], -RATE[1]) > 0
    lg = record("Lg", div(k, root(mul(xx, RHO))))
    amp = record("a", div(mul(4, delta, lg, xz), xx))
    step = div(PI, mul(INPUT["Tdot"], xz, delta))
    exp = div(kd, k)
    switch = div(RATE, mul(2, RHO))
    norm_rate = mul(xx, add(exp, mul(-1, switch)))
    sigma = record("sigma", mul(step, add(norm_rate, mul(-1, xy))))
    omit = record("omitG", mul(step, add(norm_rate, mul(-1, xy), mul(-1, gd, xz))))
    shifted = record("omitG_identity", add(sigma, div(mul(-1, PI, gd), mul(INPUT["Tdot"], delta))))
    record("omitStretch", mul(step, add(mul(exp, xx), mul(-1, xy))))
    shift = record("stretchShift", mul(xx, step, switch))
    record("mixedShift", mixed)
    for label, pair, l, r in (("ordinary", lg, "0.329", "0.333"),
                               ("amplitude", amp, "2.55", "2.75"),
                               ("ratio", sigma, "-3.4", "-2.7")):
        forecast(label, min(F(r)-pair[1], pair[0]-F(l)))
    forecast("criterion", -F(13, 5)-sigma[1])
    forecast("omitG", min(-sigma[1], omit[0]))
    forecast("identity", min(shifted[1], omit[1])-max(shifted[0], omit[0]), True)
    forecast("omitStretch", away(shift)-F(1, 20))
    forecast("mixed", mixed-F(1, 10**6))
    forecast("corner", away(dd))
    assert not stats and not controls
    print("251 checked six backward fields and their Gram derivatives. Misses:", missed)
    if details:
        for label, obj in (("Lg", lg), ("a", amp), ("sigma", sigma), ("omitG", omit)):
            print(label, *map(float, obj))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--details", action="store_true")
    verify(cli.parse_args().details)
