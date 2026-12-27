"""Verify the asymmetric fold. Use --replay for all residuals and graph tests."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from itertools import product
from math import comb, isqrt, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def path(staged, folder, original):
    local = HERE/staged
    return local if local.is_file() else HERE.parent/folder/original


BASE = run_path(str(path("replay248.py", "248-global", "check.py")))
S, Q, MULT = 1 << 80, 1 << 128, lcm(*range(1, 50))
DEN = 256*S**3*MULT
PARAM, CENTER = R(11724212688859552, 10**16), R(5035511007, 1 << 32)
DELTA, MAX = abs(CENTER-PARAM), R(13, 400000)
assert DELTA < R(146, 10**19) and CENTER*S % 32 == 0
EARLY, LATE, LIMIT = R(35, 8), R(141, 32), R(3, 10)
BRACKETS = [(R(".0000323289776174654"), R(".00003237468751146187")),
            (R(".0000323465"), R(".000032354")),
            (R(".000032351"), R(".0000323527")),
            (R(".0000323518"), R(".0000323522"))]
MARGINS = [("", ""), (28, 30), ("28.35", "28.79"), ("28.47", "28.59")]
EDGES = [R(-1, 160), R(-3, 800), R(0), R(3, 400)]
BOX_NAMES = "step chart part visited resolved failed pending t_depth y_depth margin80"
STEP_NAMES = ("step upper lower I0 I1 I2 I3 W0 W1 W2 P0 P1 P2 D0 D1 D2 E0 E1 E2 "
              "N0 N1 N2 Nc Y Yc d1 d2 d3")


def residuals(fields, pack):
    # Pack time as well as space. Each convolution consumes three blocks
    # centered at modes 128 or 80. Align shorter products with powers of
    # the packing base, preserving all 673 modes of every output row.
    limit = 10*max(abs(c) for field in fields for row in field for c in row)**3*(257*17)**2
    width = (limit.bit_length()+8)//8
    half = 1 << (8*width-1)
    assert limit < half
    w, p, d, e = [pack(f, width, False) for f in fields]
    v, q, a, b = [pack(f, width, True) for f in fields]
    align = 1 << (8*width*48)
    # v,q,a,b are conjugates of the stored fields before factors of i.
    square, power, pure = w*w, w*v, p*p
    second = square*a+2*power*d+align*(2*w*(p*q)-pure*v)
    third = 2*power*e-square*b+2*align*(d*(p*v-w*q)+w*(p*a))+align**2*(pure*q)
    count = 49*673
    bias = int.from_bytes(half.to_bytes(width, "little")*count, "little")
    for rows, packed in zip(fields[2:], (second, third)):
        buf = (bias+packed).to_bytes(count*width, "little")
        error = [16*(int.from_bytes(buf[i:i+width], "little")-half)
                 for i in range(0, len(buf), width)]
        for j, row in enumerate(rows):
            for k, coefficient in enumerate(row, -80):
                at = 673*j+k+336
                scaled = S*S*coefficient
                error[at] += (k*k-16)*scaled
                if j:
                    error[at-673] += 128*j*scaled
                if j > 1:
                    error[at-2*673] += 4096*j*(j-1)*scaled
        total = 0
        for j in range(49):
            row = error[673*j:673*(j+1)]
            if j < 15:
                denominator = 4096*S*S*(j+1)*(j+2)
                assert all(-denominator < 2*x <= denominator for x in row[256:417])
            value = sum(z*z for z in row)
            root = isqrt(value)
            total += (root+(root*root < value))*(MULT//(j+1))
        yield total


def expand(poly):
    if len(poly[0]) == 257:
        return poly
    return [[0]*48+row+[0]*48 for row in poly]


def replay():
    base = run_path(str(path("replay156.py", "156-persist", "check.py")))
    tangent = run_path(str(path("replay189.py", "189-perturb", "check.py")))
    assert tangent["DENOM"] == DEN
    rows = [([0]*(2*m+1), [0]*(2*m+1)) for m in (128, 80, 80, 80)]
    rows[0][0][128] = S
    for sign in (-1, 1):
        rows[0][1][128+sign] = sign*S//16
        rows[0][1][128+2*sign] = sign*int(CENTER*S/32)
        rows[1][1][80+sign] = S//32
    generate = run_path(str(HERE/"asymmetric.py"))["coefficients"]
    for j, (fields, _) in enumerate(generate(), 1):
        assert len(fields) == (4 if j < 72 else 2)
        for data, pair in zip(fields, rows):
            assert len(data) == 17 and list(pair) == data[:2]
            assert all(len(line) == len(pair[0]) for line in data)
            assert all(type(c) is int and abs(c) <= 1024*S for line in data for c in line)
        w, p = fields[:2]
        bounds = [*base["full_bounds"](w, 128, 16, 16, S), tangent["residual"](w, p, True)]
        if j <= 71:
            bounds.extend(residuals(fields, tangent["packed"]))
        rows = [([sum(col) for col in zip(*data)],
                 [sum(k*x for k, x in enumerate(col)) for col in zip(*data)])
                for data in fields]
        data = [expand(poly) for poly in fields]
        yield data, bounds, [BASE["sums"](f) for f in data], rows
    assert j == 208
    yield base["terminal"](*rows[0], 128, 16, S, False)


def above(x):
    return R(-(-Q*x//1), Q)


def advance(j, old, record, evidence, moments):
    top, bottom, *res = evidence
    assert min(res) >= 0 and all(min(row) >= 0 for row in moments)
    assert len(moments) == len(res)
    factor = BASE["growth"](top, bottom)
    y, yc, f, g, h = old
    remainder = [R(0)]*4
    for i, k, l in product(range(len(res)), repeat=3):
        degree = i+k+l
        if degree < len(res):
            continue
        prod = moments[i][0]*moments[k][0]*moments[l][0]
        remainder[3] += degree*MAX**(degree-1)*prod
        for m in range(3):
            for r in range(m+1):
                for t in range(m-r+1):
                    value = moments[i][r]*moments[k][t]*moments[l][m-r-t]
                    remainder[m] += MAX**degree*comb(m, r)*comb(m-r, t)*value
    assert remainder == [R(record["N"+k]) for k in "012c"], j
    n, nx, nxx, nc = remainder
    cost = sum(R(x, DEN)*MAX**i for i, x in enumerate(res))
    y = above(factor*(y+cost+n/16))
    eps = 5*y
    x0, x1, x2 = [sum(MAX**i*row[m] for i, row in enumerate(moments)) for m in range(3)]
    threshold = R(1, 384)+moments[0][0]-x0
    assert eps < threshold and 4096*y < 1 and y == R(record["Y"]), j
    if j > 71:
        assert all(not record[k] for k in ("Yc", "d1", "d2", "d3"))
        return y, None, None, None, None
    slope = sum(R((i+1)*x, DEN)*MAX**i for i, x in enumerate(res[1:]))
    xc = sum((i+1)*MAX**i*row[0] for i, row in enumerate(moments[1:]))
    yc = above(factor*(yc+slope+R(1, 16)*(nc+18*eps*xc)))
    f = above(f+28*cost+(n+27*eps)/16)
    g = above(g+28*96*cost+(nx+27*f+18*x1*eps)/16)
    k = 27*g+18*(eps*x2+2*x1*f+f*f)+6*x1*x1*eps
    h = above(h+28*96**2*cost+(nxx+k)/16)
    assert [yc, f, g, h] == [R(record[k]) for k in ("Yc", "d1", "d2", "d3")], j
    return y, yc, f, g, h


# Closed rational intervals. Multiplication treats repeated factors independently.
def box(a):
    return a if isinstance(a, tuple) else (R(a), R(a))


def rounded(a):
    lo, hi = box(a)
    assert lo <= hi
    return R(S*lo//1, S), R(-(-S*hi//1), S)


def add(*args):
    return tuple(map(sum, zip(*map(box, args))))


def neg(a):
    lo, hi = box(a)
    return -hi, -lo


def mul(*args):
    lo, hi = box(args[0])
    for item in args[1:]:
        a, b = box(item)
        results = (lo*a, lo*b, hi*a, hi*b)
        lo, hi = min(results), max(results)
    return lo, hi


def ratio(a, b):
    lo, hi = box(b)
    assert lo*hi > 0
    return mul(a, (1/hi, 1/lo))


def jet_eval(fields, dc=None):
    r, i = fields[0, 0]
    rx, ix = fields[0, 1]
    v, it = fields[1, 0]
    rxx, ixx = fields[0, 2]
    rxt, ixt = fields[1, 1]
    potential = add(1, neg(mul(r, r)), neg(mul(i, i)))
    rtt = add(rxx, mul(v, R(-1, 2)), mul(potential, r))
    itt = add(ixx, mul(it, R(-1, 2)), mul(potential, i))
    t1 = ratio(neg(rx), v)
    t2 = ratio(neg(add(rxx, mul(rxt, 2, t1), mul(rtt, t1, t1))), v)
    if dc is None:
        return (i, add(ix, mul(it, t1)),
                add(ixx, mul(ixt, 2, t1), mul(itt, t1, t1), mul(it, t2)))

    def third(k, xt, tt):
        xtt = []
        for m, derivatives in enumerate(((rx, ix), (v, it))):
            inner = add(mul(r, derivatives[0]), mul(i, derivatives[1]))
            delta = add(mul(potential, derivatives[k]), mul(-2, (r, i)[k], inner))
            xtt.append(add(fields[m, 3-m][k], mul(R(-1, 2), (xt, tt)[m]), delta))
        return add(fields[0, 3][k], mul(3, t1, fields[1, 2][k]),
                   mul(3, t1, t1, xtt[0]), mul(t1, t1, t1, xtt[1]),
                   mul(3, t2, add(xt, mul(tt, t1))))

    rc, ic = dc
    t3 = ratio(neg(third(0, rxt, rtt)), v)
    return (add(third(1, ixt, itt), mul(it, t3)),
            add(ic, neg(ratio(mul(it, rc), v))),
            add(mul(rx, ic), neg(mul(rc, ix))))


def horner(poly, s):
    num, base = s.numerator, s.denominator
    row, speed, weight = poly[-1], [0]*len(poly[0]), 1
    for line in reversed(poly[:-1]):
        weight *= base
        speed = [num*y+base*x for x, y in zip(row, speed)]
        row = [num*x+weight*y for x, y in zip(row, line)]
    return row, [16*v for v in speed], weight


def uncertainty(state, dt, dx):
    order = [5*state[0], *state[2:]]
    return order[dx+1]+order[dx]/4 if dt else order[dx]


def cover_patch(values, bounds, state, ht, hx, far):
    w, p, d, e = bounds
    fields = {}
    for dt in (0, 1):
        for dx in range(4-dt):
            rad = uncertainty(state, dt, dx)+w[dt+1, dx]*ht+w[dt, dx+1]*hx
            rad += MAX*(p[dt, dx]+MAX*(d[dt, dx]+MAX*e[dt, dx]))
            fields[dt, dx] = [rounded((u-rad, u+rad)) for u in values(dt, dx)]
    tests = [-fields[1, 0][0][1]-LIMIT, -fields[0, 2][0][1]-LIMIT]
    if min(tests) <= 0:
        return min(tests)
    rad = p[1, 0]*ht+p[0, 1]*hx+2*MAX*d[0, 0]+3*MAX**2*e[0, 0]+5*state[1]
    dc = [rounded((u-rad, u+rad)) for u in values(2, 0)]
    third, slope, determinant = jet_eval(fields, dc)
    tests.extend([third[0], -slope[1]])
    if far:
        tests.extend([determinant[0], -fields[0, 1][0][1]])
    return min(tests)


def audit_box(record, data, state, norms):
    side, part = int(record["chart"]), int(record["part"])
    w, p = norms[:2]
    cap = 16 if part < 0 else 22
    allowance = 5*state[0]+sum(MAX**i*row[0, 0] for i, row in enumerate(norms) if i > 1)
    count = passed = unresolved = pending = depth_x = depth_t = 0
    margin = None

    @lru_cache(maxsize=64)
    def tick(s):
        first, speed, weight = horner(data[0], s)
        response, _, den = horner(data[1], s)
        assert weight == den
        return (first, speed, response), den*S

    def visit(left, right, a, b, dt, dx):
        nonlocal count, passed, unresolved, pending, depth_t, depth_x, margin
        if count == 100000:
            pending += 1
            return
        count += 1
        depth_t, depth_x = max(depth_t, dt), max(depth_x, dx)
        rows, scale = tick((left+right)/2)
        ht, hx = (right-left)/32, 4*(b-a)
        midpoint = (a+b)/2

        def values(index, dx):
            x, z, den = BASE["evaluate"](rows[index], scale, midpoint, side, dx)
            if index == 2:
                return R(-z, den), R(x, den)
            return R(x, den), R(z, den)

        if part < 0:
            gap = cover_patch(values, norms, state, ht, hx, b >= R(3, 800))
        else:
            radius = (allowance+MAX*(ht*p[1, 0]+hx*p[0, 1])+ht*hx*w[1, 1]
                      +(ht*ht*w[2, 0]+hx*hx*w[0, 2])/2)
            columns = zip(values(0, 0), values(0, 1), values(1, 0), values(2, 0))
            gap = max(abs(x)-ht*abs(t)-hx*abs(d)-MAX*abs(p0)
                      for x, d, t, p0 in columns)-radius
        if gap > 0:
            passed += 1
            spare = gap*S//1
            margin = spare if margin is None else min(spare, margin)
        elif dt == dx == cap:
            unresolved += 1
        elif dx < cap and (hx > ht or dt == cap):
            visit(left, right, midpoint, b, dt, dx+1)
            visit(left, right, a, midpoint, dt, dx+1)
        else:
            visit((left+right)/2, right, a, b, dt+1, dx)
            visit(left, (left+right)/2, a, b, dt+1, dx)

    if part == 0:
        visit(R(0), R(1), R(0), R(1), 0, 0)
    elif part == -1:
        visit(R(0), R(1, 2), R(0), R(1, 64), 1, 6)
    elif part == 7:
        visit(R(1, 2), R(1), R(0), R(1), 1, 0)
    else:
        visit(R(0), R(1, 2), R(1, 1 << part), R(2, 1 << part), 1, part)
    tick.cache_clear()
    observed = [count, passed, unresolved, pending, depth_t, depth_x, margin]
    assert [record[k] for k in BOX_NAMES.split()[3:]] == [
        "" if x is None else str(x) for x in observed], (record, observed)


class Tests:
    def __init__(self):
        fields = "name lo hi target_lo target_hi passed"
        items = list(BASE["records"](HERE/"bounds.csv", fields))
        self.data = {item["name"]: item for item in items}
        assert len(self.data) == len(items)
        self.missed = []

    def check(self, name, data, low="", high="", raw=False):
        row = self.data.pop(name)
        lo, hi = R(row["lo"]), R(row["hi"])
        assert lo <= hi
        if data is not None:
            expect = box(data) if raw else rounded(data)
            assert (lo, hi) == expect, (name, (lo, hi), expect)
        if not raw:
            assert (lo*S).denominator == (hi*S).denominator == 1
        assert (row["target_lo"], row["target_hi"]) == (str(low), str(high)), name
        if (low, high) == ("", ""):
            assert not row["passed"]
        else:
            passed = (low == "" or R(low) < lo) and (high == "" or R(high) > hi)
            assert int(row["passed"]) == int(passed)
            if not passed:
                self.missed.append(name)
        return lo, hi

    def number(self, name, value=None, *cuts):
        lo, hi = self.check(name, value, *cuts, raw=True)
        assert lo == hi
        return lo


def probe_check(tests, state, data=None, norms=None):
    @lru_cache(maxsize=32)
    def projection(y, dx):
        result = []
        for j, poly in enumerate(data):
            lines = []
            for row in poly:
                re, im, div = BASE["evaluate"](row, S, y, False, dx)
                lines.append((-im, re) if j % 2 else (re, im))
            result.append(lines)
        return result, div

    def evaluate(clock, y, c, dt, dx, extra=0):
        rows, scale = projection(y, dx)
        terms = [box(0), box(0)]
        change = uncertainty(state, dt, dx)
        for j, poly in enumerate(rows):
            low = 0 if j == 2 and c[0] < 0 else c[0]**j
            high = c[1]**j
            values, deriv, den = horner(poly, 16*clock-70)
            for k, v in enumerate((deriv if dt else values)):
                terms[k] = add(terms[k], mul(R(v, den*scale), (low, high)))
            change += extra*MAX**j*norms[j][dt+1, dx]
        return [rounded(add(u, (-change, change))) for u in terms]

    def test(y, c):
        if data is None:
            return [None]*4
        a, b = EARLY, LATE
        coeff = projection(y, 0)[0]
        center = sum(c)/2
        sequence = [[sum(row[0]*center**k for k, row in enumerate(rows))]
                    for rows in zip(*coeff)]
        for _ in range(48):
            d = (a+b)/2
            real = horner(sequence, 16*d-70)[0][0]
            if real <= 0:
                b = d
            else:
                a = d
        clock = (a+b)/2
        r = max(map(abs, evaluate(clock, y, c, 0, 0)[0]))/LIMIT
        assert r < min(clock-EARLY, LATE-clock)
        fields = {(t, d): evaluate(clock, y, c, t, d, r)
                  for t in range(2) for d in range(3-t)}
        return (clock-r, clock+r), *jet_eval(fields)

    both = -MAX, MAX
    check = tests.check
    for name, y in (("left", R(-1, 64)), ("right", R(1, 64))):
        value = None if data is None else evaluate(EARLY, y, both, 0, 0)[0]
        check("early_"+name, value, 0)
    late = None
    if data is not None:
        z = evaluate(LATE, R(0), both, 0, 0)[0]
        dx = evaluate(LATE, R(0), both, 0, 1)[0]
        late = add(z, mul(R(5, 3), dx, dx))
    check("late", late, "", 0)

    for j in range(16):
        times = []
        c = j*MAX/16, (j+1)*MAX/16
        for k, name in enumerate("abop"):
            time, _, slope, second = test(EDGES[k], c)
            base = name+str(j)
            times.append(check(base+"_t", time, EARLY, LATE))
            comparison = (0, "") if k in (0, 3) else ("", 0)
            check(base+"_s", slope, *comparison)
            if k == 1:
                check(base+"_second", second, "", R(-1, 1000))
        check("gap"+str(j), add(times[2], neg(times[1])), 0)

    check("q_inner", test(R(3, 400), box(0))[1], "", 0)
    check("q_outer", test(R(9, 800), box(MAX))[1], 0)
    amplitudes = [v for pair in BRACKETS for v in pair]+[R(".00003246610729945481")]
    for j, c in enumerate(amplitudes):
        prefix = "test%d_" % j
        low = j in (0, 2, 4, 6)
        time, q, slope, _ = test(R(-48093, 10**7), box(c))
        upper = None if data is None else add(q, mul(500, slope, slope))
        check(prefix+"c", c, 0, MAX)
        check(prefix+"t", time, EARLY, LATE)
        check(prefix+"q", q, 0 if low else "")
        check(prefix+"s", slope)
        check(prefix+"max", upper, "", "" if low else 0)
    projection.cache_clear()


def thresholds(tests):
    def input_bounds(alias, folder):
        with path(alias, folder, "bounds.csv").open(newline="") as stream:
            result = {r["name"]: (R(int(r["lo80"]), S), R(int(r["hi80"]), S))
                      for r in csv.DictReader(stream)}
        assert all(v[0] <= v[1] for v in result.values())
        return result
    star = input_bounds("bounds246.csv", "246-critical")["b_star"]
    evidence = input_bounds("bounds257.csv", "257-correction")
    mu = PARAM-star[1], PARAM-star[0]
    assert mu[0] > 0
    roots = []
    for j, x in enumerate(mu):
        f = isqrt(S*S*x//1)
        roots.append(R(f+int(j and f*f < S*S*x), S))
    lead = mul(mu, tuple(roots), evidence["C"])
    record = tests.check
    record("mu", mu, 0, R(1, 8192))
    record("leading", lead, BRACKETS[0][1], MAX)
    record("corrected", mul(lead, add(1, mul(evidence["kappa"], mu))), 0, BRACKETS[2][0])
    for k, cuts in [(28, (BRACKETS[1][1], MAX)), (30, (0, BRACKETS[1][0]))]:
        record("at"+str(k), mul(lead, add(1, mul(-k, mu))), *cuts)
    for j, ends in enumerate(BRACKETS):
        rho = ratio(ends, lead)
        record("rho"+str(j), rho, 0, 1)
        record("k"+str(j), ratio(add(1, neg(rho)), mu), *MARGINS[j])


def norm(tests, code, joined):
    value = None
    if joined is not None:
        value = R(0)
        for k, (x, dx) in enumerate(zip(*joined), -80):
            value += ((R(16*dx, S)+R(x, 4*S))**2+R(k*x, 4*S)**2+R(3*x, 2*S)**2)
    square = tests.number(code+"_square", value)
    root = tests.number(code+"_norm")
    assert (S*root).denominator == 1 and root > 0
    assert (root-R(1, S))**2 < square <= root**2
    return root


def run(full, details):
    steps = BASE["records"](HERE/"steps.csv", STEP_NAMES)
    boxes = BASE["records"](HERE/"boxes.csv", BOX_NAMES)
    tests = Tests()
    thresholds(tests)
    state = DELTA, R(0), DELTA, DELTA/2, DELTA/4
    count = patch = missing = 0
    if full:
        waves = replay()
    for j in range(1, 209):
        row = next(steps)
        assert int(row["step"]) == j
        length = 4 if j <= 71 else 2
        raw = [int(row[key]) for key in ("upper", "lower")]
        evidence = raw+[int(row["I"+str(k)]) for k in range(length)]
        moments = [[R(row[p+str(i)]) for i in range(3)] for p in "WPDE"[:length]]
        if length < 4:
            assert not (row["I2"] or row["I3"])
            assert not any(row[p+i] for p in "DE" for i in "012")
        data = norms = None
        joined = [None]*4
        if full:
            data, replayed, norms, joined = next(waves)
            assert evidence == replayed, (j, "residuals")
            assert moments == [[x[0, i] for i in range(3)] for x in norms], (j, "moments")
        state = advance(j, state, row, evidence, moments)
        for side in range(2):
            for part in BASE["parts"](j, side):
                region = next(boxes)
                assert [int(region[k]) for k in ("step", "chart", "part")] == [j, side, part]
                visited, solved, failed, pending = [
                    int(region[k]) for k in ("visited", "resolved", "failed", "pending")]
                assert min(solved, failed, pending) >= 0
                assert 1 <= visited <= 100000 and visited == 2*(solved+failed)+pending-1
                if solved:
                    assert int(region["margin80"]) >= 0
                else:
                    assert not region["margin80"]
                cap = 16 if part == -1 else 22
                assert all(0 <= int(region[k]) <= cap for k in ("t_depth", "y_depth"))
                if full:
                    audit_box(region, data, state, norms)
                count += solved
                missing += failed+pending
                if part == -1:
                    patch += solved
        if j == 71:
            probe_check(tests, state, data, norms)
            d, e = [norm(tests, label, joined[i]) for i, label in enumerate("de", 2)]
            after = above(state[0]+MAX**2*(d+MAX*e))
            tests.number("restart", after)
            state = after, None, None, None, None
        if details and (j % 16 == 0 or j == 71):
            print("269 step", j, "Y", float(state[0]), "unresolved", missing,
                  "misses", tests.missed, flush=True)
    assert next(steps, None) is None and next(boxes, None) is None
    z = state[0]+MAX*norm(tests, "p", joined[1])
    scaled = tests.number("J_scaled")
    root = tests.number("root80")
    assert root.denominator == 1 and root > 0
    assert (root-1)**2 < scaled/(16*S*S) <= root**2
    if full:
        end = next(waves)
        assert (scaled, root) == end[:2] and next(waves, None) is None
    power = R(88, 7)*(root/S+3*z)**2
    tests.number("Z", z, 0, R(1, 100))
    tests.number("energy", power, 0, R(939, 1000))
    assert not tests.data
    print("269", "full replay" if full else "conditional on polynomial, box and probe summaries",
          "exclusions", count-patch, "patch", patch, "unresolved", missing, "energy",
          float(power), "misses", tests.missed, "scales require 246 and 257", flush=True)
    assert not missing and patch and not tests.missed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
