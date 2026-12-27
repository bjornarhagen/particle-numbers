"""Independent exact replay, bivariate residual, chart cover and ray tests."""
import argparse
import csv
from runpy import run_path
from fractions import Fraction as R
from functools import lru_cache
from math import ceil, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 5*2**80
DYADIC = 2**128
DIVISOR = 256*S**3*lcm(*range(1, 50))
MODES = 128
EXTENT = 382


def read(name):
    csv.field_size_limit(10**6)
    with (HERE/(name+".csv")).open(newline="") as f:
        yield from csv.DictReader(f)


def integer_root(n):
    m = isqrt(n)
    return m+int(m*m < n)


def packed(data, width, coord, reverse):
    def positive(scale):
        buf = bytearray()
        for row in data:
            for z in reversed(row) if reverse else row:
                buf.extend(max(0, z[coord]*scale).to_bytes(width, "little"))
            buf.extend(bytes(width*(EXTENT-MODES)))
        return int.from_bytes(buf, "little")
    return positive(1)-positive(-1)


def residual(data):
    limit = max(abs(x) for line in data for z in line for x in z)
    assert 0 < limit <= 16*S
    max_product = 4*limit**3*(17*MODES)**2
    width = (max_product.bit_length()+9)//8
    half = 2**(8*width-1)
    assert half > max_product

    def unroll(x, n):
        offset = int.from_bytes(half.to_bytes(width, "little")*n, "little")
        digits = (x+offset).to_bytes(width*n, "little")
        return [int.from_bytes(digits[j:j+width], "little")-half
                for j in range(0, n*width, width)]

    a, b = (packed(data, width, i, False) for i in (0, 1))
    x, y = (packed(data, width, i, True) for i in (0, 1))
    # Pair coefficients use stride 382 with 127 unused positions per time degree.
    u, v = a*x+b*y, b*x-a*y
    real, imag = unroll(u, 33*EXTENT), unroll(v, 33*EXTENT)
    upper = sum(integer_root(i*i+j*j) for i, j in zip(real, imag, strict=True))
    assert imag[127] == 0
    lower = max(0, 2*real[127]-upper)
    re = [16*t for t in unroll(a*u-b*v, 49*EXTENT)]
    im = [16*t for t in unroll(a*v+b*u, 49*EXTENT)]
    for j, row in enumerate(data):
        for i, coeff in enumerate(row):
            k = 2*i-127
            t = j*EXTENT+i+127
            for err, value in zip((re, im), coeff, strict=True):
                scaled = value*S*S
                err[t] += (k*k-16)*scaled
                if j > 0:
                    err[t-EXTENT] += 128*j*scaled
                if j > 1:
                    err[t-2*EXTENT] += 4096*j*(j-1)*scaled
    cost = R(0)
    for j in range(49):
        start = j*EXTENT
        if j <= 14:
            size = 4096*(j+1)*(j+2)*S*S
            for coord in (re, im):
                assert all(-size < 2*k <= size for k in coord[start+127:start+255])
        squared = sum(re[i]**2+im[i]**2 for i in range(start, start+EXTENT))
        cost += R(integer_root(squared), j+1)
    return upper, lower, cost*lcm(*range(1, 50))


def advance(current, y, cumulative):
    cap, low, cost = (int(current[k]) for k in ("upper", "lower", "integral"))
    u, v = R(cap, S*S), R(low, S*S)
    assert 0 <= v <= u <= 36 and cost >= 0
    b = max(R(53, 16)-v+R(1, 64), 3*(u+R(1, 64))-R(53, 16))
    change = max(R(0), b/3-R(1, 4))
    assert change < 8*16
    factor = ((128+change)/(128-change))**4
    actual = ceil((y+R(cost*DYADIC, DIVISOR))*factor)
    assert int(current["Y128"]) == actual >= y
    position = R(5*actual, DYADIC)
    cumulative += cost
    slope = 4*149*position+20*R(cumulative, DIVISOR)+position/4
    assert int(current["position"]) == position*DIVISOR
    assert int(current["derivative"]) == slope*DIVISOR
    return actual, cumulative, position, slope


def basic_checks():
    # The Sobolev, segment, kinetic and terminal energy allowances of 156.
    length, m = 8*R(22, 7), R(3, 2)
    h = R(5, 4096)
    assert 1/m**2+length/m < 25
    assert h*(12+h) < R(1, 64)
    assert R(53, 16) == 1+R(1, 4)**2+m*m
    assert 1+(R(1, 4)/m)**2+(12+h)**2/(2*m*m) < 36
    assert 6+h < 7 and 148+R(1, 16) < 149 and EXTENT < 20**2
    assert DIVISOR % (S*2**24) == 0 and DIVISOR % (4*DYADIC) == 0


MODES_LISTS = {"AR": [6, 3, 2, 1], "AT": [6, 3, 2, 1],
               "BR": [2, 1, 6, 3], "BT": [2, 1, 6, 3]}
INDEX = tuple(2*j-127 for j in range(MODES))
PI = R(314159, 100000), R(31416, 10000)


def start(case):
    c = MODES_LISTS[case]
    pos = [(0, 0)]*MODES
    pos[62:66] = [(n << 79, n << 79) for n in c]
    if case[1] == "R":
        return pos, [(0, 0)]*MODES
    vel = [(m*m*y//256, -m*m*x//256) for (x, y), m in zip(pos, INDEX, strict=True)]
    return pos, vel


def endpoint(rows):
    pos, vel = [], []
    for col in zip(*rows):
        a = b = u = v = 0
        for x, y in col[::-1]:
            u += a
            v += b
            a += x
            b += y
        pos.append((a, b))
        vel.append((u, v))
    return pos, vel


def energy(pos, vel):
    product = [[0, 0] for _ in range(255)]
    product[127][0] = S*S
    for j, (x, y) in enumerate(pos):
        for k, (a, b) in enumerate(pos):
            coord = product[127+j-k]
            coord[0] -= x*a+y*b
            coord[1] -= y*a-x*b
    gradient = sum(m*m*(a*a+b*b) for m, (a, b) in zip(INDEX, pos, strict=True))
    speed = sum(x*x+y*y for x, y in vel)
    potential = sum(x*x+y*y for x, y in product)
    j = R(gradient, 16*S**2)+R(256*speed, S**2)+R(potential, 2*S**4)
    return j


def compare_energy(row, y, computed):
    j = R(int(row["J"]), 16*S**4)
    if computed is not None:
        assert j == computed
    r = int(row["root"])
    assert r > 0 and (r-1)**2 < S*S*j <= r*r
    low, high = [R(row[k]) for k in ("lower", "upper")]
    assert low == 4*PI[0]*max(0, R(r-1, S)-R(6*y, DYADIC))**2
    assert high == 4*PI[1]*(R(r, S)+R(6*y, DYADIC))**2
    assert int(row["above"]) == (low > R(939, 1000))
    assert int(row["protected"]) == (high < R(939, 1000))
    return low, high


def sums(rows):
    def weight(t, m):
        numerator = 0
        for j, coeff in enumerate(rows):
            for l, (x, y) in zip(INDEX, coeff, strict=True):
                a = [1, j, j*j-j][t]
                numerator += integer_root(x*x+y*y)*a*abs(l)**m
        return R(numerator, S)
    return {(t, m): weight(t, m) for t in range(3) for m in range(3-t) if t+m}


def angle(coeff, y, chart):
    # Horner at both z and 1/z. Complex numerator and one common denominator.
    a, b = y.numerator, y.denominator
    c, s, d = b*b-a*a, 2*a*b, b*b+a*a
    c *= [1, -1, -1, 1][chart]
    s *= [1, 1, -1, -1][chart]
    dense = [(0, 0)]*255
    dense[::2] = coeff
    x, w = coeff[-1]
    u, v = coeff[0]
    scale = 1
    for k in range(126, -1, -1):
        scale *= d
        i, j = dense[127+k]
        x, w = x*c-w*s+i*scale, w*c+x*s+j*scale
        i, j = dense[127-k] if k else (0, 0)
        u, v = u*c+v*s+i*scale, v*c-u*s+j*scale
    return x+u, w+v, scale


def time_coefficients(rows, center, orient):
    # Evaluate the polynomial and derivative via the same Horner recurrence.
    p, q = center.numerator, center.denominator
    values, rates = [], []
    for col in zip(*rows):
        x = y = a = b = 0
        r = 1
        for i, j in col[::-1]:
            if orient:
                a, b = p*a+q*x, p*b+q*y
            x, y = p*x+r*i, p*y+r*j
            r *= q
        values.append((x, y))
        if orient:
            rates.append((16*a, 16*b))
    return values, rates, S*q**16


def replay_box(record, a, estimates, field_err, slope_err):
    s = int(record["orientation"])
    axis, chart = int(record["axis"]), int(record["chart"])

    @lru_cache(maxsize=64)
    def fixed_time(t):
        values, rates, scale = time_coefficients(a, t, s)
        gradient = [(-m*v, m*u) for m, (u, v) in zip(INDEX, values, strict=True)] if s else []
        return values, rates, gradient, scale

    def resolved(t, y, dt, dy):
        values, rates, gradient, scale = fixed_time(t)
        x, z, den = angle(values, y, chart)
        den *= scale
        err = field_err+dt*estimates[1, 0]+dy*estimates[0, 1]
        if max(abs(x), abs(z)) > den*err:
            return "excluded"
        if s:
            ux, uy, _ = angle(gradient, y, chart)
            tx, ty, _ = angle(rates, y, chart)
            col_t = slope_err+16*(dt*estimates[2, 0]+dy*estimates[1, 1])
            col_x = slope_err+(dt*estimates[1, 1]+dy*estimates[0, 2])/4
            tcost, xcost = den*col_t, 4*den*col_x
            cost = tcost*(abs(ux)+abs(uy))+xcost*(abs(tx)+abs(ty))+tcost*xcost
            if s*(tx*uy-ty*ux) > cost:
                return "oriented"
        return ""

    queue = [(0, 0, 0, 0)]
    stats = dict.fromkeys(["visited", "excluded", "oriented", "unresolved", "time_depth", "angle_depth"], 0)
    while queue:
        i, p, j, q = queue.pop()
        stats["visited"] += 1
        stats["time_depth"] = max(stats["time_depth"], p)
        stats["angle_depth"] = max(stats["angle_depth"], q)
        dt = R(1, 2**(p+1))
        dy = R(1, 2**q)
        y = (2*j+1)*dy/2
        if axis >= 0:
            y, dy = R(axis), R(0)
        ok = resolved((2*i+1)*dt, y, dt, dy)
        if ok:
            stats[ok] += 1
        elif p == 20 and (q == 20 or axis >= 0):
            stats["unresolved"] += 1
        elif q < 20 and (p == 20 or estimates[0, 1]*dy > estimates[1, 0]*dt):
            queue.extend([(i, p, 2*j+1, q+1), (i, p, 2*j, q+1)])
        else:
            queue.extend([(2*i+1, p+1, j, q), (2*i, p+1, j, q)])
    fixed_time.cache_clear()
    assert all(int(record[k]) == v for k, v in stats.items()), (record, stats)


def regions(case, step):
    sign = 0
    if case == "AR":
        if 75 <= step <= 78:
            sign = 1
            yield 0, 0, 0
            yield 0, 1, 0
        elif 87 <= step <= 92:
            sign = -1
            yield 0, 0, 0
    if case == "AT":
        sign = int(107 <= step <= 112 or 141 <= step <= 146)
    yield 0, -1, sign
    yield 1, -1, sign


def coverage(records, case, i, coeff, estimates, errors):
    unresolved = 0
    for chart, axis, sign in regions(case, i):
        row = records.pop((case, i, chart, axis))
        assert int(row["orientation"]) == sign
        a, b, c = (int(row[k]) for k in ("excluded", "oriented", "unresolved"))
        assert min(a, b, c) >= 0 and (sign or not b)
        assert int(row["visited"]) == 2*(a+b+c)-1
        assert int(row["time_depth"]) <= 20 and int(row["angle_depth"]) <= 20
        unresolved += c
        if coeff is not None:
            replay_box(row, coeff, estimates, *errors)
    return unresolved


def ray(points):
    # Count leftward crossings of the positive imaginary axis.
    total = 0
    for (x, y, _), (u, v, _) in zip(points, points[1:]+points[:1], strict=True):
        cross = x*v-y*u
        if x > 0 >= u and cross > 0:
            total += 1
        if x <= 0 < u and cross < 0:
            total -= 1
    return total


def distance2(p, q):
    x, y, d = p
    u, v, e = q
    a = (x*x+y*y)*e*e
    b = (u*u+v*v)*d*d
    c = (x*u+y*v)*d*e
    den = (d*e)**2
    if c >= min(a, b):
        return min(a, b), den
    return a*b-c*c, den*(a+b-2*c)


def polygon(row, pos, curvature, e):
    size = 512
    vertices = []
    for chart in range(4):
        for j in range(size):
            y = R(size-j if chart & 1 else j, size)
            x, z, den = angle(pos, y, chart)
            vertices.append((x, z, den*S))
    tolerance = e+curvature/(2*size*size)
    failures = 0
    low = []
    for p, q in zip(vertices, vertices[1:]+vertices[:1], strict=True):
        n, d = distance2(p, q)
        failures += n*tolerance.denominator**2 <= d*tolerance.numerator**2
        low.append(isqrt((n<<160)//d))
    assert int(row["vertices"]) == len(vertices)
    assert int(row["tolerance"]) == tolerance*DIVISOR
    assert int(row["minimum80"]) == min(low)
    assert int(row["unresolved"]) == failures
    if failures:
        return None
    conjugates = [(x, -z, d) for x, z, d in vertices]
    value = ray(vertices)
    assert value == int(row["winding"])
    assert -value == ray(conjugates) == int(row["conjugate"])
    assert value == ray(conjugates[::-1]) == int(row["reflected"])
    return value


def table(name, *keys):
    items = {}
    for row in read(name):
        key = (row["launch"], *(int(row[k]) for k in keys))
        assert key not in items
        items[key] = row
    return items


def first_frame(data, estimates, error):
    step = 2*PI[0]*16-100
    assert 0 < step < 2*PI[1]*16-100 < 1
    p, _, scale = time_coefficients(data, step, False)
    delta = error+estimates[1, 0]*(2*PI[1]*16-100-step)
    for n in (0, 1):
        x, y, q = angle(p, R(n, 2), n)
        pos = [R(a, q*scale) for a in (x, y)]
        def extrema(v):
            low, high = v-delta, v+delta
            return min(low*low, high*high) if low*high > 0 else R(0), max(low*low, high*high)
        yield tuple(map(sum, zip(*(extrema(v) for v in pos))))


def controls(images, names):
    found = {}
    for row in read("controls"):
        key = row["launch"], row["test"]
        assert key not in found
        found[key] = R(row["lower"]), R(row["upper"]), int(row["passed"])

    def verify(case, field, lo, hi, flag):
        assert found.pop((case, field)) == (lo, hi, int(flag)), (case, field)

    def arc(q):
        terms = [R(1, (2*j+1)*(-1)**j*q**(2*j+1)) for j in range(10)]
        return sum(terms), sum(terms[:-1])
    a, b = arc(5)
    c, d = arc(239)
    assert PI[0] < 16*a-4*d < 16*b-4*c < PI[1]
    verify("common", "pi", 16*a-4*d, 16*b-4*c, True)
    for case in MODES_LISTS:
        x, y = MODES_LISTS[case][1:3]
        winner = 1 if y > x else -1
        assert x != y
        verify(case, "linear_late", winner, winner, winner == (-1 if case.startswith("A") else 1))
        if case in names:
            if case not in images:
                images[case] = [found[(case, "density"+str(i))][:2] for i in (0, 1)]
            for j, (lo, hi) in enumerate(images[case]):
                assert 0 <= lo <= hi
                verify(case, "density"+str(j), lo, hi, lo > 0)
    for prep in ("R", "T"):
        a, b = MODES_LISTS["A"+prep], MODES_LISTS["B"+prep]
        moment = R(a[0]**2+a[-1]**2-b[0]**2-b[-1]**2, 50)
        # Fourth-moment difference equals 80 times the ±3 weight difference.
        acc = moment*(R(160, 256)-8*R(2, 16)) if prep == "T" else -moment
        verify(prep, "mean_second", acc, acc, acc == (R(-9, 50) if prep == "T" else R(-12, 25)))
        for shift in (1, 2, 3):
            terms = R(0)
            for k in range(shift, 4):
                m1, m2 = 2*k-3, 2*(k-shift)-3
                diff = a[k]*a[k-shift]-b[k]*b[k-shift]
                if prep == "T":
                    terms += R((m1+m2)*(m1-m2)*diff, 400)
            target = -R(16, 25) if prep == "T" and shift == 1 else 0
            verify(prep, f"rate{2*shift}", terms, terms, terms == target)
        if "A"+prep in images and "B"+prep in images:
            a, b = images["A"+prep]
            c, d = images["B"+prep]
            bounds = [u*v-z*w for u in a for v in d for z in b for w in c]
            flag = max(bounds) < -R(1, 10) if prep == "R" else min(bounds) > R(1, 10)
            verify(prep, "clock_difference", min(bounds), max(bounds), flag)
    assert not found
    return [(r["launch"], r["test"]) for r in read("controls") if r["passed"] != "1"]


def run(replay, details):
    basic_checks()
    # Import only the candidate polynomial generator, which has no disk output.
    if replay:
        generator = run_path(str(HERE/"wave.py"))
    coverings = table("boxes", "step", "chart", "axis")
    polygons = table("polygons", "step")
    terminals = table("endpoints", "step")
    steps = table("steps", "step")
    targets = {"AR": (17, [1, -1, -1]), "AT": (16, [-1, 1, 1]), "BR": (8, [1]), "BT": (9, [1])}
    images, names = {}, []
    missed = []
    for case in targets:
        y = total = misses = 0
        pos, vel = start(case)
        if replay:
            assert generator["launch"](case) == (pos, vel)
        protected = bracket = False
        turns = []
        last_low = R(0)
        for i in range(1, 321):
            row = steps.pop((case, i))
            data = None
            if replay:
                # Check exact initial data, both joins, all rounding decisions and all tails.
                data, *_ = generator["build"](pos.copy(), vel.copy())
                assert len(data) == 17 and all(len(col) == 128 for col in data)
                assert data[0] == pos and data[1] == vel
                assert residual(data) == tuple(int(row[k]) for k in ("upper", "lower", "integral"))
            y, total, e, d = advance(row, y, total)
            if y*4096 >= DYADIC:
                print("Y threshold failed", case, i)
                break
            estimates = sums(data) if replay else None
            misses += coverage(coverings, case, i, data, estimates, (e, d))
            if i == 101:
                names.append(case)
                if replay:
                    images[case] = list(first_frame(data, estimates, e))
            if replay:
                pos, vel = endpoint(data)
            if i >= 112 and i % 16 == 0:
                computed = energy(pos, vel) if replay else None
                low, high = compare_energy(terminals.pop((case, i)), y, computed)
                protected = high < R(939, 1000)
                bracket = protected and last_low > R(939, 1000)
                last_low = low
            if (case, i) in (("AR", 80), ("AR", 96), ("AT", 128), ("AT", 160)) or protected or i == 320:
                record = polygons.pop((case, i))
                if replay:
                    value = polygon(record, pos, estimates[0, 2], e)
                elif int(record["unresolved"]) == 0:
                    value = int(record["winding"])
                    assert value == -int(record["conjugate"]) == int(record["reflected"])
                else:
                    value = None
                turns.append(value)
            if details and i % 16 == 0:
                print("206 verified", case, "step", i, flush=True)
            if protected:
                break
        ok = (bracket and not misses and (i//16, turns) == targets[case])
        print("206", case, "steps", i, "unresolved boxes", misses, "windings", turns,
              "protected", protected, "energy bracket", bracket, "forecast", ok, flush=True)
        if not ok:
            missed.append(case)
    assert not (coverings or polygons or terminals or steps)
    failed = controls(images, names)
    print("206", "full replay" if replay else "conditional on stored evidence",
          "failed controls", failed, flush=True)
    assert not (missed or failed), ("Uncertified launches", missed, "failed controls", failed)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
