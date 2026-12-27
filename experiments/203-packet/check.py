"""Independent exact replay, bivariate residual, chart cover and ray tests."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from math import ceil, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 2**80
DYADIC = 2**128
DIVISOR = 2**248*lcm(*range(1, 50))
MODES = 257
EXTENT = 769


def read(name):
    csv.field_size_limit(10**6)
    with (HERE/(name+".csv")).open(newline="") as f:
        yield from csv.DictReader(f)


def integer_root(n):
    m = isqrt(n)
    return m+int(m*m < n)


def pairs(row):
    nums = list(map(int, row["coefficients"].split()))
    assert len(nums) == 2*17*MODES
    coeff = list(zip(nums[::2], nums[1::2], strict=True))
    return [coeff[a:a+MODES] for a in range(0, len(coeff), MODES)]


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
    # Pair coefficients use stride 769 with 256 unused positions per time degree.
    u, v = a*x+b*y, b*x-a*y
    real, imag = unroll(u, 33*EXTENT), unroll(v, 33*EXTENT)
    upper = sum(integer_root(i*i+j*j) for i, j in zip(real, imag, strict=True))
    assert imag[256] == 0
    lower = max(0, 2*real[256]-upper)
    re = [16*t for t in unroll(a*u-b*v, 49*EXTENT)]
    im = [16*t for t in unroll(a*v+b*u, 49*EXTENT)]
    for j, row in enumerate(data):
        for k, coeff in enumerate(row, -128):
            t = j*EXTENT+k+384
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
                assert all(-size < 2*k <= size for k in coord[start+256:start+513])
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
    slope = 4*149*position+28*R(cumulative, DIVISOR)+position/4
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
    assert 6+h < 7 and 148+R(1, 16) < 149 and EXTENT < 28**2
    assert DIVISOR % (S*2**24) == 0 and DIVISOR % (4*DYADIC) == 0


def start():
    pos = [(0, 0)]*MODES
    pos[128] = S, 0
    slope = [(0, 0)]*MODES
    slope[126:131] = [(-5*S//128, 0), (-S//16, S//128), (0, 0),
                      (S//16, S//128), (5*S//128, 0)]
    return pos, slope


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


def energy(row, pos, vel):
    product = [[0, 0] for _ in range(513)]
    product[256][0] = S*S
    for j, (x, y) in enumerate(pos):
        for k, (a, b) in enumerate(pos):
            coord = product[256+j-k]
            coord[0] -= x*a+y*b
            coord[1] -= y*a-x*b
    gradient = sum(m*m*(a*a+b*b) for m, (a, b) in enumerate(pos, -128))
    speed = sum(x*x+y*y for x, y in vel)
    potential = sum(x*x+y*y for x, y in product)
    j = R(gradient, 16*S**2)+R(256*speed, S**2)+R(potential, 2*S**4)
    assert 16*S**4*j == int(row["J"])
    r = int(row["root80"])
    assert (r-1)**2 < S*S*j <= r*r and r > 0
    allowance = R(88, 7)*(R(r, S)+R(6, 4096))**2
    margin = isqrt(sum(v*v for v in pos[127]))-sum(
        integer_root(x*x+y*y) for i, (x, y) in enumerate(pos) if i != 127)
    assert int(row["margin80"]) == margin
    assert int(row["dominance"]) == (R(margin, S) > R(5, 4096))
    assert int(row["energy"]) == (allowance < R(939, 1000))
    return allowance


def sums(rows):
    def weight(t, m):
        numerator = 0
        for j, coeff in enumerate(rows):
            for l, (x, y) in enumerate(coeff, -128):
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
    x, w = coeff[-1]
    u, v = coeff[0]
    scale = 1
    for k in range(127, -1, -1):
        scale *= d
        i, j = coeff[128+k]
        x, w = x*c-w*s+i*scale, w*c+x*s+j*scale
        i, j = coeff[128-k] if k else (0, 0)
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


def ranges(step):
    def label(index):
        if 244 <= index < 250 or 259 <= index < 264:
            return -1
        return int(267 <= index < 272)
    sub = [label(4*step-4+i) for i in range(4)]
    if len(set(sub)) == 1:
        yield 0, 0, sub[0]
    else:
        yield from ((i, 2, s) for i, s in enumerate(sub))


def replay_box(record, a, estimates, field_err, slope_err):
    s = int(record["orientation"])
    origin, depth, chart = (int(record[k]) for k in ["start", "depth", "chart"])
    @lru_cache(maxsize=64)
    def fixed_time(t):
        values, rates, scale = time_coefficients(a, t, s)
        gradient = [(-m*v, m*u) for m, (u, v) in enumerate(values, -128)] if s else []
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

    queue = [(origin, depth, 0, 0)]
    stats = dict.fromkeys(["visited", "excluded", "oriented", "unresolved", "time_depth", "angle_depth"], 0)
    while queue:
        i, p, j, q = queue.pop()
        stats["visited"] += 1
        stats["time_depth"] = max(stats["time_depth"], p)
        stats["angle_depth"] = max(stats["angle_depth"], q)
        dt = R(1, 2**(p+1))
        dy = R(1, 2**q)
        ok = resolved((2*i+1)*dt, (2*j+1)*dy/2, dt, dy)
        if ok:
            stats[ok] += 1
        elif p == depth+20 and q == 20:
            stats["unresolved"] += 1
        elif q < 20 and (p == depth+20 or estimates[0, 1]*dy > estimates[1, 0]*dt):
            queue.extend([(i, p, 2*j+1, q+1), (i, p, 2*j, q+1)])
        else:
            queue.extend([(2*i+1, p+1, j, q), (2*i, p+1, j, q)])
    fixed_time.cache_clear()
    assert all(int(record[k]) == v for k, v in stats.items()), (record, stats)


def coverage(records, i, coeff, estimates, errors, replay):
    unresolved = 0
    for start, depth, sign in ranges(i):
        for chart in range(4):
            key = i, start, depth, chart
            row = records.pop(key)
            assert int(row["orientation"]) == sign
            a, b, c = (int(row[k]) for k in ("excluded", "oriented", "unresolved"))
            assert min(a, b, c) >= 0 and (sign or not b)
            assert int(row["visited"]) == 2*(a+b+c)-1
            assert int(row["time_depth"]) <= depth+20 and int(row["angle_depth"]) <= 20
            unresolved += c
            if replay:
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
        low.append(isqrt(n*S*S//d))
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
        key = tuple(int(row[k]) for k in keys)
        assert key not in items
        items[key] = row
    return items


def run(replay, details):
    basic_checks()
    coverings = table("boxes", "step", "start", "depth", "chart")
    polygons = table("polygons", "step")
    terminals = table("terminal", "step")
    y = total = misses = 0
    pos, vel = start()
    stopped = protected = False
    turns = []
    i = 0
    for i, row in enumerate(read("steps"), 1):
        assert not stopped and i <= 320
        assert i == int(row["step"])
        data = pairs(row)
        assert data[0] == pos and data[1] == vel
        if replay:
            assert residual(data) == tuple(int(row[k]) for k in ("upper", "lower", "integral"))
        y, total, e, d = advance(row, y, total)
        if y*4096 >= DYADIC:
            print("Y threshold failed at step", i)
            stopped = True
            continue
        estimates = sums(data)
        misses += coverage(coverings, i, data, estimates, (e, d), replay)
        pos, vel = endpoint(data)
        if i >= 208 and i % 16 == 0:
            record = terminals.pop((i,))
            upper = energy(record, pos, vel)
            protected = upper < R(939, 1000)
            if details:
                print("energy", i, float(upper), "dominance", record["dominance"], flush=True)
        stopped = protected or i == 320
        if i in (64, 66, 72) or stopped:
            turns.append(polygon(polygons.pop((i,)), pos, estimates[0, 2], e))
        if details and i % 16 == 0:
            print("203 verified step", i, flush=True)
    assert stopped and not (coverings or polygons or terminals)
    forecast = protected and misses == 0 and turns == [-1, -2, -1, -1]
    print("203", "full replay" if replay else "conditional on stored residuals and boxes",
          "steps", i, "unresolved boxes", misses, "windings", turns,
          "protected", protected, "forecast certified" if forecast else "forecast unconfirmed")
    assert forecast, "Missing three-event winding certificate"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--replay", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
