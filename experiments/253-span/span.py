"""Certify an interval of launches from three polynomial trajectories."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from math import ceil, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
local = HERE/"global_turn.py"
BASE = run_path(str(local if local.is_file() else HERE.parent/"248-global"/local.name))
WAVE = BASE["WAVE"]
S, Q, DEN = BASE["S"], BASE["Q"], BASE["DEN"]
WIDTH = F(129, 2**20)
T0 = F("4.39213549")
GAPS = [(F(0), F("4.39184"), F("4.39185")),
        (F(".0075"), F("4.3895"), F("4.3898")),
        (F(".009"), F("4.3885"), F("4.3888"))]


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        header = fields.split()
        writer.writerow(header)
        for row in rows:
            assert len(row) == len(header)
            writer.writerow(row)


def waves(center):
    state = []
    for b in (center, center-WIDTH, center+WIDTH):
        pos, vel = WAVE["launch"](128, 16, S)
        vel[126], vel[130] = -int(b*S/32), int(b*S/32)
        state.append((pos, vel))
    for _ in range(208):
        (w, bounds), (minus, left), (plus, right) = [
            WAVE["build"](128, 16, 16, S, *coeff) for coeff in state]
        p, r, middle = [], [], 0
        for zero, a, b in zip(w, minus, plus):
            p.append([j-i for i, j in zip(a, b)])
            r.append([i+j-2*k for i, j, k in zip(a, b, zero)])
            middle += sum(abs(i+j) for i, j in zip(a, b))
        # w is in units 1/S and both p and r are in units 1/(2S).
        yield (w, p, r), (*bounds, left[2], right[2]), F(middle, 2*S)
        state = [WAVE["join"](rows) for rows in (w, minus, plus)]


def moments(polys):
    return [{k: v/scale for k, v in BASE["norms"](data).items()}
            for scale, data in zip((1, 2, 2), polys)]


def nonlinear(norms):
    w, p, r = [[m[0, i] for i in range(3)] for m in norms]

    def triple(a, b, c):
        return (a[0]*b[0]*c[0],
                a[1]*b[0]*c[0]+a[0]*b[1]*c[0]+a[0]*b[0]*c[1],
                a[2]*b[0]*c[0]+a[0]*b[2]*c[0]+a[0]*b[0]*c[2]
                +2*(a[1]*b[1]*c[0]+a[1]*b[0]*c[1]+a[0]*b[1]*c[1]))
    terms = [triple(*v) for v in ((p, p, p), (w, p, r), (w, r, r),
                                   (p, p, r), (p, r, r), (r, r, r))]
    return [sum(k*v for k, v in zip((1, 6, 3, 3, 3, 1), col)) for col in zip(*terms)]


def growth(upper, lower):
    assert 0 <= lower <= upper <= 6*S**2
    j = max(0, 165*S*S-64*lower, 192*upper-257*S*S)
    cap = 1536*16*S*S
    assert j < cap
    return F(cap+j, cap-j)**4


def up(x):
    return F(ceil(Q*x), Q)


def advance(step, old, bounds, norms, mid, n):
    u, v, i, im, ip = bounds
    g = growth(u, v)
    y0, y1, stress, f0, f1, g2, g3 = old
    base, sides = F(i, DEN), F(ip+im, DEN)
    y0 = up(g*(y0+base))
    y1 = up(g*(y1+sides+n[0]/16))
    w, p, r = norms

    def allowed(y):
        return y*4096 < 1 and 384*(p[0, 0]+r[0, 0]+5*y) < 1
    assert allowed(y0+y1), step
    if stress != "":
        rem = 3*mid*p[0, 0]**2+p[0, 0]**3
        stress = up(g*(stress+F(max(im, ip), DEN)+rem/16))
    failed = stress != "" and not allowed(stress)
    if step > 71:
        return (y0, y1, stress, "", "", "", ""), failed
    e = 5*(y0+y1)
    x, xx = [sum(m[0, i] for m in norms) for i in (1, 2)]
    f0 = up(f0+27*5*y0/16+28*base)
    f1 = up(f1+(27*5*y1+n[0])/16+28*sides)
    f = f0+f1
    g2 = up(g2+(27*f+18*e*x+n[1])/16+28*96*(base+sides))
    k = 27*g2+18*e*xx+18*f*(2*x+f)+6*e*x*x
    g3 = up(g3+(k+n[2])/16+28*96**2*(base+sides))
    return (y0, y1, stress, f0, f1, g2, g3), failed


def sample(rows, a, b, dt=False):
    weights = [a**j*b**(16-j) for j in range(17)]
    if dt:
        weights = [0]+[16*j*weights[j-1] for j in range(1, 17)]
    return [sum(x*y for x, y in zip(col, weights)) for col in zip(*rows)]


def value(coeff, cs, sn, dx=0):
    re = im = 0
    for k, v in enumerate(coeff, -128):
        a = v*k**dx
        re += cs[abs(k)]*a
        im += (sn[k] if k >= 0 else -sn[-k])*a
    for _ in range(dx):
        re, im = -im, re
    return re, im


def cover(step, polys, norms, errors):
    w, p, r = norms
    y0, y1, _, f0, f1, g2, g3 = errors
    e = 5*(y0+y1)

    @lru_cache(maxsize=128)
    def tick(i, t):
        a, b = 2*i+1, 2 << t
        return (sample(polys[0], a, b), sample(polys[0], a, b, True),
                sample(polys[1], a, b), S*b**16)

    for side in (0, 1):
        for part, *start in BASE["initial"](step, side):
            count = proved = failed = high_t = high_x = 0
            spare = None
            stack = [start]
            while stack:
                i, t, j, x = stack.pop()
                count += 1
                high_t, high_x = max(t, high_t), max(x, high_x)
                ht, hx = F(1, 32 << t), F(4, 1 << x)
                c, v, a, den = tick(i, t)
                cs, sn, weight = BASE["chart"](j, x, side)
                den *= weight
                if part == -1:
                    f = f0+f1
                    tests = []
                    for ti, xi, neg, err in ((1, 0, True, f+e/4), (1, 1, True, g2+f/4),
                                            (0, 2, True, g2), (0, 3, False, g3)):
                        component = value(v if ti else c, cs, sn, xi)[xi % 2]
                        center = F(component, den*4**xi)
                        radius = (err+w[ti+1, xi]*ht+w[ti, xi+1]*hx
                                  +p[ti, xi]+r[ti, xi])
                        tests.append((-center if neg else center)-radius)
                        if ti and xi:
                            tests.append(F(".06")+center-radius)
                        if ti and not xi:
                            tests.append(-center-F(".30")-radius)
                    gap = min(tests)
                else:
                    columns = zip(value(c, cs, sn), value(v, cs, sn),
                                  value(c, cs, sn, 1), value(a, cs, sn))
                    bound = max(abs(z)-abs(vt)*ht-abs(vx)*hx/4-F(abs(u), 2)
                                for z, vt, vx, u in columns)/den
                    rest = (w[2, 0]*ht**2+2*w[1, 1]*ht*hx+w[0, 2]*hx**2)/2
                    gap = bound-rest-p[1, 0]*ht-p[0, 1]*hx-r[0, 0]-e
                if gap > 0:
                    proved += 1
                    margin = gap*S//1
                    spare = margin if spare is None else min(spare, margin)
                elif t == x == 22:
                    failed += 1
                elif t < 22 and (ht >= hx or x == 22):
                    stack.extend((2*i+b, t+1, j, x) for b in range(2))
                else:
                    stack.extend((i, t, 2*j+b, x+1) for b in range(2))
            yield step, side, part, count, proved, failed, high_t, high_x, spare
    tick.cache_clear()


def probe(rows, t, y, scale):
    s = 16*t-70
    assert 0 < s < 1
    a, b = y.numerator, y.denominator
    c, d, unit = b*b-a*a, 2*a*b, a*a+b*b
    cs, sn, re, im = [], [], 1, 0
    for n in range(129):
        cs.append(re*unit**(128-n))
        sn.append(im*unit**(128-n))
        re, im = c*re-d*im, c*im+d*re
    coeff = sample(rows, s.numerator, s.denominator)
    den = scale*s.denominator**16*unit**128
    x, z = value(coeff, cs, sn)
    return F(x, den), F(z, den), F(value(coeff, cs, sn, 1)[1], 4*den)


def axis(polys, r, state, low, high):
    y0, y1, _, f0, f1, *_ = state
    w, p, _ = polys
    x, _, slope = probe(w, T0, F(0), S)
    a, _, tilt = probe(p, T0, F(0), 2*S)
    r0, r1 = abs(x)+5*y0, abs(a)+r[0, 0]+5*y1
    s0, s1 = abs(slope)+f0, r[0, 1]+f1
    for key, v in zip(("w", "p", "wx", "px", "r0", "r1", "s0", "s1"),
                      (x, a, slope, tilt, r0, r1, s0, s1)):
        yield key, v, v, ""
    time = F(".30")*min(T0-F("4.375"), F("4.40625")-T0)-r0-r1
    angle = -tilt-(2**14*s0+s1)-(2**14*r0+r1)/5
    yield "time_margin", time, time, int(time > 0)
    yield "slope_margin", angle, angle, int(angle > 0)
    assert 0 < low <= high < 1
    passed = True
    for i, (y, early, late) in enumerate(GAPS):
        for j, t in enumerate((early, late)):
            info = [probe(data, t, y, scale) for data, scale in zip(polys, (S, 2*S, 2*S))]
            for k in range(2 if i and j == i-1 else 1):
                name = f"gap{i}_{j}_{k}"
                c, a, b = [row[k] for row in info]
                for label, v in zip("wpr", (c, a, b)):
                    yield name+label, v, v, ""
                choices = [c+x*a+y2*b for x in (low, high) for y2 in (low**2, high**2)]
                lo, hi = min(choices)-5*(y0+y1), max(choices)+5*(y0+y1)
                ok = lo > 0 if k == j else hi < 0
                yield name, lo, hi, int(ok)
                passed &= ok
    shortest, longest = GAPS[0][1]-GAPS[1][2], GAPS[0][2]-GAPS[2][1]
    yield "gap", shortest, longest, int(passed and F(".002") < shortest < longest < F(".0034"))


def terminal_norm(data):
    pos, speed = WAVE["join"](data)
    numerator = sum((64*v+a)**2+(k*k+36)*a*a
                    for k, (a, v) in enumerate(zip(pos, speed), -128))
    squared = F(numerator, 64*S*S)
    root = isqrt(numerator)
    if root*root < numerator:
        root += 1
    return squared, F((root+7)//8, S)


def run():
    source = {key: value for key, value, _ in BASE["launch"]()[-1]}
    center, lo, hi = [source[k] for k in ("center", "lo", "hi")]
    nominal = F(round(2**40*F("1.1722992")), 2**40)
    tiny = WIDTH/2**14
    inside = max(abs(lo-center), abs(hi-center)) < tiny
    carry = abs(center-nominal)+tiny < F(1, 2**26)
    mu = F(1, 8192)
    tests = [("span", center-WIDTH, center+WIDTH,
              int(center-WIDTH < lo-mu < hi+mu < center+WIDTH)),
             ("local", center-tiny, center+tiny, int(inside and carry))]
    error = (F(0),)*7
    steps, boxes = [], []
    failure = 0
    for j, (polys, bounds, mid) in enumerate(waves(center), 1):
        norms = moments(polys)
        n = nonlinear(norms)
        error, failed = advance(j, error, bounds, norms, mid, n)
        steps.append((j, *bounds, *(m[0, k] for m in norms for k in range(3)),
                      mid, *n, *error))
        if failed:
            failure = j
            error = (*error[:2], "", *error[3:])
        boxes.extend(cover(j, polys, norms, error))
        if j == 71:
            tests.extend(axis(polys, norms[2], error, (lo+mu-center)/WIDTH,
                              (hi+mu-center)/WIDTH))
        if j % 16 == 0:
            print("253 through time", j//16, "unresolved", sum(r[5] for r in boxes),
                  "misses", [r[0] for r in tests if r[-1] == 0], flush=True)
    tests.append(("linear_failure", failure, failure, int(failure > 0)))
    z = error[0]+error[1]
    for key, data in zip("pr", polys[1:]):
        square, norm = terminal_norm(data)
        tests.extend([(key+"_square", square, square, ""), (key+"_norm", norm, norm, "")])
        z += norm
    j, root, *_ = WAVE["target"](128, 16, S, *WAVE["join"](polys[0]))
    energy = F(88, 7)*(F(root, S)+3*z)**2
    tests.extend([("J_scaled", j, j, ""), ("root80", root, root, ""),
                  ("Z", z, z, int(z < F(".01"))),
                  ("energy", 0, energy, int(energy < F(".939")))])
    save("steps", "step upper lower I0 Im Ip W0 W1 W2 P0 P1 P2 R0 R1 R2 "
         "M0 N0 N1 N2 Y0 Y1 stress f0 f1 g2 g3", steps)
    save("boxes", "step chart part visited resolved failed t_depth y_depth margin80", boxes)
    save("tests", "name lo hi passed", tests)
    print("253 energy upper", float(energy), "stress step", failure,
          "misses", [r[0] for r in tests if r[-1] == 0], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
