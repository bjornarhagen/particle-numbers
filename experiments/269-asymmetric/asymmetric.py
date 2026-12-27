"""Enclose the whole wave through a finite asymmetric fold."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def source(alias, folder, filename):
    path = HERE/alias
    return path if path.exists() else HERE.parent/folder/filename


CHART = run_path(str(source("global_turn.py", "248-global", "global_turn.py")))
JET = run_path(str(source("jets257.py", "257-correction", "jets.py")))
TAN, WAVE = JET["TAN"], JET["WAVE"]
Interval, interval = JET["Interval"], JET["interval"]
S, Q, DEN = JET["S"], JET["Q"], JET["DEN"]
up = JET["up"]
B, B0 = F("1.1724212688859552"), F(5035511007, 2**32)
ETA, A = abs(B-B0), F(".0000325")
assert ETA < F("1.46e-17") and (B0*S/32).denominator == 1
FRONT, BACK, SPEED = F("4.375"), F("4.40625"), F(".30")
EDGE, PEAK = F(".00375"), F("-.0048093")
BRACKETS = [(F(x)/10**6, F(y)/10**6) for x, y in (
    ("32.3289776174654", "32.37468751146187"), ("32.3465", "32.354"),
    ("32.3510", "32.3527"), ("32.3518", "32.3522"))]
EXTRA = F("32.46610729945481")/10**6
SPATIAL = [(0, 0), (0, 1), (1, 0), (0, 2), (1, 1), (0, 3), (1, 2)]


def terms(w, p):
    # The d source is p(w conjugate(p) - conjugate(w)p) + wp conjugate(p).
    # Save p^2 at the smaller convolution width for use in the e source.
    pack = TAN["pack"]
    u, v, a, b = [[pack(r[::-1] if rev else r) for r in data]
                  for data in (w, p) for rev in (False, True)]
    direct, mixed, square = [], [], []
    for j in range(33):
        indices = range(max(0, j-16), min(16, j)+1)
        direct.append(sum(u[i]*a[j-i] for i in indices))
        mixed.append(sum(u[i]*b[j-i]-v[i]*a[j-i] for i in indices))
        square.append(sum(a[i]*a[j-i] for i in indices))
    return direct, mixed, square


def coefficients():
    w = WAVE["launch"](128, 16, S)
    w[1][126], w[1][130] = -int(B0*S/32), int(B0*S/32)
    p = TAN["initial"](-1)
    d, e = [([0]*161, [0]*161) for _ in range(2)]
    assert TAN["OFFSET"] > 10*(17*257)**2*TAN["CAP"]**3
    for step in range(1, 209):
        base, bounds = WAVE["build"](128, 16, 16, S, *w)
        pair = TAN["pairs"](base)
        first, i1 = TAN["build"](p, -1, *pair)
        fields, evidence = [base, first], [*bounds, i1]
        if step <= 71:
            wp, diff, pp = terms(base, first)
            second, i2 = JET["forced"](d, first, 1, *pair, wp, diff)
            wd, cross = JET["mixed"](base, second)
            # 2p(w conjugate(d)+d conjugate(w)) - 2(wd-p²/2) conjugate(p).
            # Center pp at 208 instead of 160, dividing by two before
            # the forced routine's outer factor of two.
            shift = 48*8*TAN["WIDTH"]-1
            direct = [x-(y << shift) for x, y in zip(wd, pp)]
            third, i3 = JET["forced"](e, first, -1, *pair, direct, cross)
            fields.extend([second, third])
            evidence.extend([i2, i3])
            d, e = map(WAVE["join"], fields[2:])
        yield fields, evidence
        w, p = map(WAVE["join"], fields[:2])


def moments(poly):
    return {(t, x): JET["derivative"](poly, x, t)
            for t in range(3) for x in range(5-t)}


def multiply(a, b):
    result = defaultdict(F)
    for (i, m), v in a.items():
        for (j, k), w in b.items():
            if m+k <= 2:
                result[i+j, m+k] += v*w
    return result


def advance(previous, evidence, norms):
    upper, lower, *errors = evidence
    assert 0 <= lower <= upper <= 6*S**2
    growth = TAN["growth"](dict(upper=upper, lower=lower))
    y, yc, f, g, h = previous
    cost = sum(A**i*F(v, DEN) for i, v in enumerate(errors))
    slope = sum(i*A**(i-1)*F(v, DEN) for i, v in enumerate(errors) if i)
    poly = {(i, k): v[0, k]/(1+(k == 2))
            for i, v in enumerate(norms) for k in range(3)}
    cube = multiply(poly, multiply(poly, poly))
    tail = [F(0)]*4
    for (i, k), v in cube.items():
        if i >= len(norms):
            tail[k] += (1+(k == 2))*A**i*v
            if not k:
                tail[3] += i*A**(i-1)*v
    y = up(growth*(y+cost+tail[0]/16))
    eps = 5*y
    x0, x1, x2 = [sum(A**i*v[0, m] for i, v in enumerate(norms)) for m in range(3)]
    assert 4096*y < 1 and 384*(x0-norms[0][0, 0]+eps) < 1
    if len(norms) == 2:
        return (y, "", "", "", ""), tail
    xc = sum(i*A**(i-1)*v[0, 0] for i, v in enumerate(norms) if i)
    yc = up(growth*(yc+slope+(tail[3]+18*eps*xc)/16))
    f = up(f+(27*eps+tail[0])/16+28*cost)
    g = up(g+(27*f+18*eps*x1+tail[1])/16+28*96*cost)
    source_term = 18*eps*x2+18*f*(2*x1+f)+6*eps*x1*x1
    h = up(h+(27*g+source_term+tail[2])/16+28*96**2*cost)
    return (y, yc, f, g, h), tail


def snap(value):
    v = interval(value)
    return Interval(F(floor(S*v.lo), S), F(ceil(S*v.hi), S))


def widen(center, radius):
    return snap(center+Interval(-radius, radius))


def graph(fields, dc=None):
    (z, x, t, xx, xt) = [fields[k] for k in SPATIAL[:5]]
    assert t[0].hi < 0
    coeff = Interval(1)-z[0]*z[0]-z[1]*z[1]
    tt = [xx[i]-t[i]*F(1, 2)+coeff*z[i] for i in range(2)]
    first = -x[0]/t[0]
    b = [xx[i]+2*xt[i]*first+tt[i]*first*first for i in range(2)]
    second = -b[0]/t[0]
    if dc is None:
        return z[1], x[1]+t[1]*first, b[1]+t[1]*second

    def df(v):
        dot = z[0]*v[0]+z[1]*v[1]
        return [coeff*v[i]-2*z[i]*dot for i in range(2)]

    xxx, xxt = fields[0, 3], fields[1, 2]
    xtt = [xxv-d*F(1, 2)+a for xxv, d, a in zip(xxx, xt, df(x))]
    ttt = [v-d*F(1, 2)+a for v, d, a in zip(xxt, tt, df(t))]
    third = [xxx[i]+3*xxt[i]*first+3*xtt[i]*first*first+ttt[i]*first*first*first
             +3*(xt[i]+tt[i]*first)*second for i in range(2)]
    return (third[1]+t[1]*(-third[0]/t[0]), dc[1]-t[1]*dc[0]/t[0],
            x[0]*dc[1]-x[1]*dc[0])


def error(state, t, m):
    d = [5*state[0], *state[2:]]
    return d[m+1]+d[m]/4 if t else d[m]


def sample(poly, a, b, dt=False):
    weights = [a**j*b**(16-j) for j in range(17)]
    if dt:
        weights = [0]+[16*j*weights[j-1] for j in range(1, 17)]
    return [sum(x*y for x, y in zip(col, weights)) for col in zip(*poly)]


def point(row, cos, sin, dx=0, odd=0):
    re = im = 0
    for k, v in enumerate(row, -(len(row)//2)):
        a = v*k**dx
        re += cos[abs(k)]*a
        im += (sin[k] if k >= 0 else -sin[-k])*a
    for _ in range(dx+odd):
        re, im = -im, re
    return re, im


def patch_gap(j, depth, refs, cosine, angle, den, norms, state, ht, hx):
    w, p, d, e = norms
    fields = {}
    for t, m in SPATIAL:
        pair = point(refs[t], *angle, m)
        radius = (w[t+1, m]*ht+w[t, m+1]*hx+A*p[t, m]+A**2*d[t, m]+A**3*e[t, m]
                  +error(state, t, m))
        fields[t, m] = [widen(F(v, den*4**m), radius) for v in pair]
    base = min(-fields[1, 0][0].hi, -fields[0, 2][0].hi)-SPEED
    if base <= 0:
        return base
    radius = p[1, 0]*ht+p[0, 1]*hx+2*A*d[0, 0]+3*A**2*e[0, 0]+5*state[1]
    dc = [widen(F(v, den), radius) for v in point(cosine, *angle, odd=1)]
    third, slope, order = graph(fields, dc)
    gap = min(base, third.lo, -slope.hi)
    if F(j+1, 1 << depth) >= EDGE:
        gap = min(gap, -fields[0, 1][0].hi, order.lo)
    return gap


def cover(step, fields, norms, state):
    w, p = norms[:2]
    extra = 5*state[0]+sum(A**i*m[0, 0] for i, m in enumerate(norms) if i > 1)

    @lru_cache(maxsize=128)
    def tick(i, t):
        a, b = 2*i+1, 2 << t
        return (sample(fields[0], a, b), sample(fields[0], a, b, True),
                sample(fields[1], a, b), S*b**16)

    for side in (0, 1):
        for part, *start in CHART["initial"](step, side):
            cap = 16 if part == -1 else 22
            visits = proved = failed = max_t = max_x = 0
            spare = None
            stack = [start]
            while stack:
                i, t, j, x = stack.pop()
                visits += 1
                max_t, max_x = max(t, max_t), max(x, max_x)
                ht, hx = F(1, 32 << t), F(4, 1 << x)
                c, v, a, den = tick(i, t)
                cs, sn, weight = CHART["chart"](j, x, side)
                den *= weight
                if part == -1:
                    gap = patch_gap(j, x, (c, v), a, (cs, sn), den, norms, state, ht, hx)
                else:
                    columns = zip(point(c, cs, sn), point(v, cs, sn),
                                  point(c, cs, sn, 1), point(a, cs, sn, odd=1))
                    best = max(abs(z)-abs(vt)*ht-abs(vx)*hx/4-A*abs(u)
                               for z, vt, vx, u in columns)/den
                    rest = (w[2, 0]*ht**2+2*w[1, 1]*ht*hx+w[0, 2]*hx**2)/2
                    gap = best-rest-A*(p[1, 0]*ht+p[0, 1]*hx)-extra
                if gap > 0:
                    proved += 1
                    margin = floor(gap*S)
                    spare = margin if spare is None else min(spare, margin)
                elif t == x == cap:
                    failed += 1
                elif t < cap and (ht >= hx or x == cap):
                    stack.extend((2*i+b, t+1, j, x) for b in range(2))
                else:
                    stack.extend((i, t, 2*j+b, x+1) for b in range(2))
                if visits == 100000:
                    break
            yield step, side, part, visits, proved, failed, len(stack), max_t, max_x, spare
    tick.cache_clear()


def projection(y, fields):
    a, b = y.numerator, y.denominator
    re, im, unit = b*b-a*a, 2*a*b, a*a+b*b
    cs, sn, x, z = [], [], 1, 0
    for n in range(129):
        cs.append(x*unit**(128-n))
        sn.append(z*unit**(128-n))
        x, z = re*x-im*z, re*z+im*x
    data = {}
    for m in range(3):
        data[m] = [(S*unit**128*4**m, [point(r, cs, sn, m, i % 2) for r in f])
                   for i, f in enumerate(fields)]
    return data


def trial(data, low, high):
    mid = (low+high)/2
    a, b = mid.numerator, mid.denominator
    weights = [a**j*b**(3-j) for j in range(4)]
    real = [sum(v[0]*w for v, w in zip(group, weights))
            for group in zip(*(rows for _, rows in data[0]))]
    left = 0
    for n in range(2, 50):
        i, base = 2*left+1, 1 << n
        value = sum(r*i**j*base**(16-j) for j, r in enumerate(real))
        left = 2*left+(value > 0)
    return FRONT+F(2*left+1, 16*2**50)


def at(data, norms, state, time, low, high, radius, orders):
    s = 16*time-70
    a, b = s.numerator, s.denominator
    powers = [Interval(1), Interval(low, high),
              Interval(0 if low <= 0 <= high else low**2, max(low**2, high**2)),
              Interval(low**3, high**3)]
    fields = {}
    for t, m in orders:
        values = [Interval(0), Interval(0)]
        for power, (den, rows) in zip(powers, data[m]):
            for i, v in enumerate(sample(rows, a, b, t)):
                values[i] += power*F(v, den*b**16)
        slope = sum(A**i*v[t+1, m] for i, v in enumerate(norms))
        pad = error(state, t, m)+slope*radius
        fields[t, m] = [widen(v, pad) for v in values]
    return fields


def probes(fields, norms, state, keep):
    @lru_cache(maxsize=10)
    def at_y(y):
        return projection(y, fields)

    for sign, name in ((-1, "left"), (1, "right")):
        face = at(at_y(F(sign, 64)), norms, state, FRONT, -A, A, 0, SPATIAL[:1])
        keep("early_"+name, face[0, 0][0], 0)
    face = at(at_y(F(0)), norms, state, BACK, -A, A, 0, SPATIAL[:2])
    r, x = face[0, 0][0], face[0, 1][0]
    keep("late", r+x*x*F(5, 3), "", 0)

    def root(y, low, high):
        data = at_y(y)
        clock = trial(data, low, high)
        real = at(data, norms, state, clock, low, high, 0, SPATIAL[:1])[0, 0][0]
        rad = max(abs(real.lo), abs(real.hi))/SPEED
        time = snap(Interval(clock-rad, clock+rad))
        assert FRONT < time.lo <= time.hi < BACK
        jets = at(data, norms, state, clock, low, high, rad, SPATIAL[:5])
        return time, *graph(jets)

    for i in range(16):
        low, high = i*A/16, (i+1)*A/16
        results = []
        for key, y, sign in (("a", F("-.00625"), 1), ("b", -EDGE, -1),
                             ("o", F(0), -1), ("p", F(".0075"), 1)):
            time, _, slope, second = root(y, low, high)
            name = key+str(i)
            keep(name+"_t", time, FRONT, BACK)
            keep(name+"_s", slope, *(("", 0) if sign < 0 else (0, "")))
            if key == "b":
                keep(name+"_second", second, "", F("-.001"))
            results.append(time)
        keep("gap"+str(i), results[2]-results[1], 0)
    keep("q_inner", root(F(".0075"), F(0), F(0))[1], "", 0)
    keep("q_outer", root(F(".01125"), A, A)[1], 0)
    for i, c in enumerate([x for pair in BRACKETS for x in pair]+[EXTRA]):
        name = "test"+str(i)
        time, height, slope, _ = root(PEAK, c, c)
        keep(name+"_c", c, 0, A)
        keep(name+"_t", time, FRONT, BACK)
        keep(name+"_q", height, 0 if i < 8 and i % 2 == 0 else "")
        keep(name+"_s", slope)
        keep(name+"_max", height+slope*slope*500, "", 0 if i % 2 or i == 8 else "")
    at_y.cache_clear()


def scales(keep):
    def read(alias, folder):
        with source(alias, folder, "bounds.csv").open(newline="") as stream:
            return {r["name"]: Interval(*(F(int(r[k]), S) for k in ("lo80", "hi80")))
                    for r in csv.DictReader(stream)}
    star = read("bounds246.csv", "246-critical")["b_star"]
    previous = read("bounds257.csv", "257-correction")
    mu = Interval(B)-star
    lead = previous["C"]*mu*mu.sqrt()
    corrected = lead*(Interval(1)+previous["kappa"]*mu)
    keep("mu", mu, 0, F(1, 8192))
    keep("leading", lead, BRACKETS[0][1], A)
    keep("corrected", corrected, 0, BRACKETS[2][0])
    keep("at30", lead*(Interval(1)-30*mu), 0, BRACKETS[1][0])
    keep("at28", lead*(Interval(1)-28*mu), BRACKETS[1][1], A)
    for i, pair in enumerate(BRACKETS):
        rho = Interval(*pair)/lead
        keep("rho"+str(i), rho, 0, 1)
        targets = [("", ""), (28, 30), ("28.35", "28.79"), ("28.47", "28.59")][i]
        keep("k"+str(i), (Interval(1)-rho)/mu, *targets)


def norm(poly, name, keep):
    pos, vel = WAVE["join"](poly)
    # Each array is in units 1/S. The common denominator for the
    # shifted velocity, spatial derivative and 3/2 position is 4*S.
    n = sum((64*v+x)**2+(m*m+36)*x*x for m, (x, v) in enumerate(zip(pos, vel), -80))
    root = isqrt(n)
    value = F((root+int(n > root*root)+3)//4, S)
    keep(name+"_square", F(n, 16*S*S), exact=True)
    keep(name+"_norm", value, exact=True)
    return value


def run():
    steps, boxes, tests = [], [], []

    # At the join this mode has amplitude 1, spatial frequency 1
    # and physical speed 11/4. Thus Y² = 3² + 1² + (3/2)².
    unit = [[0]*161 for _ in range(17)]
    unit[0][84], unit[1][84] = 53*S//64, 11*S//64
    values = {}
    norm(unit, "unit", lambda k, v, **kw: values.update({k: v}))
    assert values == {"unit_square": F(49, 4), "unit_norm": F(7, 2)}

    def keep(name, v, lo="", hi="", exact=False):
        q = interval(v) if exact else snap(v)
        score = ""
        if lo != "" or hi != "":
            score = int((lo == "" or q.lo > F(lo)) and (hi == "" or q.hi < F(hi)))
        tests.append((name, q.lo, q.hi, lo, hi, score))

    scales(keep)
    state = (ETA, F(0), ETA, ETA/2, ETA/4)
    for j, (fields, evidence) in enumerate(coefficients(), 1):
        norms = [moments(poly) for poly in fields]
        state, tail = advance(state, evidence, norms)
        padding = [""]*(4-len(norms))
        sums = [m[0, k] for m in norms for k in range(3)]
        steps.append((j, *evidence, *padding, *sums, *(padding*3), *tail, *state))
        boxes.extend(cover(j, fields, norms, state))
        if j == 71:
            probes(fields, norms, state, keep)
            drop = A**2*norm(fields[2], "d", keep)+A**3*norm(fields[3], "e", keep)
            state = (up(state[0]+drop), *state[1:])
            keep("restart", state[0], exact=True)
        if j % 16 == 0 or j == 71:
            print("269 step", j, "unresolved", sum(r[5]+r[6] for r in boxes),
                  "misses", [r[0] for r in tests if r[-1] == 0], flush=True)
    z = state[0]+A*norm(fields[1], "p", keep)
    j, root, *_ = WAVE["target"](128, 16, S, *WAVE["join"](fields[0]))
    power = F(88, 7)*(F(root, S)+3*z)**2
    keep("J_scaled", j, exact=True)
    keep("root80", root, exact=True)
    keep("Z", z, 0, F(".01"), True)
    keep("energy", power, 0, F(".939"), True)

    def save(name, header, rows):
        with (HERE/(name+".csv")).open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header.split())
            for row in rows:
                assert len(row) == len(header.split())
                writer.writerow(row)

    save("steps", "step upper lower I0 I1 I2 I3 W0 W1 W2 P0 P1 P2 D0 D1 D2 E0 E1 E2 "
         "N0 N1 N2 Nc Y Yc d1 d2 d3", steps)
    save("boxes", "step chart part visited resolved failed pending t_depth y_depth margin80", boxes)
    save("bounds", "name lo hi target_lo target_hi passed", tests)
    print("269 energy upper", float(power), "misses", [r[0] for r in tests if r[-1] == 0])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
