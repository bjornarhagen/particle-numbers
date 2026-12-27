"""Enclose the moving axial zero and its local branches. Run python run.py 246."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def source(name, folder):
    path = HERE/(name+".py")
    if not path.is_file():
        path = HERE.parent/folder/path.name
    return run_path(str(path))


WAVE = source("persist", "156-persist")
TAN = source("perturb", "189-perturb")
S, Q, DEN = 2**80, 2**128, TAN["DEN"]
assert (S, Q) == (TAN["S"], TAN["UNIT"])
B0 = F(round(2**40*F("1.1722992")), 2**40)
T0, DELTA, RADIUS = F("4.39213549"), F(1, 2**26), F(1, 2**20)
LOCAL = 16*T0-70
assert 16*RADIUS < LOCAL < 1-16*RADIUS


def write(name, fields, rows):
    header = fields.split()
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        dest = csv.writer(stream, lineterminator="\n")
        dest.writerow(header)
        for row in rows:
            assert len(row) == len(header)
            dest.writerow(row)


def coefficients():
    w = WAVE["launch"](128, 16, S)
    p, z = TAN["initial"](1), TAN["initial"](-1)
    for sign in (-1, 1):
        w[1][128+sign*2] = int(sign*B0*S/32)
        p[1][80+sign] = 0
        p[1][80+sign*2] = sign*S//32
    for _ in range(71):
        field, summary = WAVE["build"](128, 16, 16, S, *w)
        pair = TAN["pairs"](field)
        sine, ip = TAN["build"](p, 1, *pair)
        cosine, iz = TAN["build"](z, -1, *pair)
        yield field, sine, cosine, (*summary, ip, iz)
        w, p, z = map(WAVE["join"], (field, sine, cosine))


def moment(rows, t, x, absolute=True):
    """Time and space derivatives at the axis or bounds on the entire slab.

    The exact value omits the common factor i from z and i**x from space.
    """
    k = len(rows[0])//2
    value = 0
    for j in range(t, len(rows)):
        factor = 16**t
        for i in range(t):
            factor *= j-i
        terms = (v*m**x for m, v in enumerate(rows[j], -k))
        if absolute:
            value += factor*sum(map(abs, terms))
        else:
            value += factor*sum(terms)*LOCAL**(j-t)
    return F(value)/(S*4**x)


def up(x):
    return F(ceil(Q*x), Q)


def triple(a, b, c):
    """Bounds for the product and its first two spatial derivatives."""
    return (a[0]*b[0]*c[0],
            a[1]*b[0]*c[0]+a[0]*b[1]*c[0]+a[0]*b[0]*c[1],
            a[2]*b[0]*c[0]+a[0]*b[2]*c[0]+a[0]*b[0]*c[2]
            +2*(a[1]*b[1]*c[0]+a[1]*b[0]*c[1]+a[0]*b[1]*c[1]))


def advance(previous, d, g, iw, ip, w, p):
    y, first, second, third = previous
    x = [a+d*b for a, b in zip(w, p)]
    n = [3*d*d*a+d**3*b for a, b in zip(triple(w, p, p), triple(p, p, p))]
    cost = iw+d*ip
    y = up(g*(y+cost+n[0]/16))
    e = 5*y
    first = up(first+(27*e+n[0])/16+28*cost)
    k1 = 27*first+18*e*x[1]
    second = up(second+(k1+n[1])/16+28*96*cost)
    k2 = 27*second+18*e*x[2]+18*first*(2*x[1]+first)+6*e*x[1]**2
    third = up(third+(k2+n[2])/16+28*96**2*cost)
    return y, first, second, third


def sensitivity(previous, g, ip, iz, e, p0, z0):
    yp, yz, dp = previous
    scale = 18*(e+DELTA*p0)
    yp = up(g*(yp+ip+scale*p0/16))
    yz = up(g*(yz+iz+scale*z0/16))
    dp = up(dp+(27*5*yp+scale*p0)/16+28*ip)
    return yp, yz, dp


class Interval:
    def __init__(self, lo, hi):
        self.lo, self.hi = F(lo), F(hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        return Interval(self.lo+other.lo, self.hi+other.hi)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        values = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(values), max(values))

    def __truediv__(self, other):
        assert other.lo*other.hi > 0
        return self*Interval(1/other.hi, 1/other.lo)

    def sqrt(self):
        left = isqrt(floor(S*S*self.lo))
        right = isqrt(floor(S*S*self.hi))
        if right*right < S*S*self.hi:
            right += 1
        return Interval(F(left, S), F(right, S))


def at(value, radius=0):
    return Interval(value-radius, value+radius)


def evaluate(w, p, z, base, uniform, response):
    rows = []

    def keep(name, interval, low="", high=""):
        # Each recorded result, rounded outwards, is used in its dependents.
        a, b = floor(S*interval.lo), ceil(S*interval.hi)
        out = Interval(F(a, S), F(b, S))
        ok = ""
        if low or high:
            ok = int((not low or F(low) < out.lo) and (not high or out.hi < F(high)))
        rows.append((name, a, b, low, high, ok))
        return out

    def reference(name, data, t=0, x=0, window=True, varying=False):
        center = (-1)**(x//2)*moment(data, t, x, False)
        radius = RADIUS*moment(data, t+1, x) if window else 0
        if varying:
            radius += DELTA*moment(p, t, x)
        return keep("ref_"+name, at(center, radius))

    y, d1, d2, d3 = uniform
    yp, yz, dp = response
    r0 = keep("R0", reference("R0", w, window=False)+at(0, 5*base[0]))
    ix0 = keep("Ix0", reference("Ix0", w, x=1, window=False)+at(0, base[1]))
    real = keep("R", reference("R", w, window=False, varying=True)+at(0, 5*y))
    v = keep("v", reference("v", w, t=1, varying=True)+at(0, d1+5*y/4),
             "-.386", "-.382")
    rxx = keep("Rxx", reference("Rxx", w, x=2, varying=True)+at(0, d2))
    ixt = keep("Ixt", reference("Ixt", w, t=1, x=1, varying=True)+at(0, d2+d1/4))
    ixxx = keep("Ixxx", reference("Ixxx", w, x=3, varying=True)+at(0, d3))
    rb = keep("Rb", reference("Rb", p)+at(0, 5*yp))
    ixb = keep("Ixb", reference("Ixb", p, x=1)+at(0, dp))
    d = keep("D", reference("D", z)+at(0, 5*yz), "-.055", "-.053")
    before = keep("time_left", real-at(RADIUS)*v, "0")
    after = keep("time_right", real+at(RADIUS)*v, "", "0")
    if v.hi >= 0 or before.lo <= 0 or after.hi >= 0:
        return rows
    dt = keep("Tprime", -rb/v, "-2.4", "-2.3")
    change = keep("slope_time_term", ixt*dt)
    a = keep("A", -ixb-change, ".54", ".57")
    h = keep("H", -rxx/(at(2)*v), "-.626", "-.595")
    fixed = keep("cubic_fixed", ixxx/at(6))
    shift = keep("cubic_time_term", h*ixt)
    b = keep("B", fixed+shift, ".0148", ".0156")
    delta_t = keep("T0_shift", -r0/v)
    s = keep("s0", ix0+ixt*delta_t)
    left = keep("s_left", s+at(DELTA)*a, "0")
    right = keep("s_right", s-at(DELTA)*a, "", "0")
    if a.lo <= 0 or left.lo <= 0 or right.hi >= 0:
        return rows
    beta = keep("beta", s/a)
    star = keep("b_star", at(B0)+beta, "1.17229919", "1.17229921")
    time = keep("T_star", at(T0)+delta_t+dt*beta, "4.39213543", "4.39213555")
    for name, bound in (("b_width", star), ("T_width", time)):
        keep(name, at(bound.hi-bound.lo), "", "1e-10")
    if h.hi >= 0 or b.lo <= 0 or d.hi >= 0:
        return rows
    x = keep("X", (a/b).sqrt(), "5.95", "6.16")
    keep("G", -h*x*x, "21.5", "23.4")
    keep("C", -at(2)*a*x/(at(3)*at(3).sqrt()*d), "23", "25")
    keep("L", at(2)*h*x*d/a, ".68", ".75")
    keep("slope_bias", change/a, ".03", ".06")
    keep("cubic_share", shift/b, ".41", ".44")
    if fixed.lo > 0 and ixb.hi < 0:
        frozen = keep("X_fixed", (-ixb/fixed).sqrt())
        keep("X_ratio", frozen/x, "1.30")
    return rows


def run():
    steps, bounds = [], []
    base = uniform = (F(0),)*4
    response = (F(0),)*3
    for j, (w, p, z, summary) in enumerate(coefficients(), 1):
        u, v, *cost = summary
        iw, ip, iz = [F(x, DEN) for x in cost]
        field = [moment(w, 0, x) for x in range(3)]
        sine = [moment(p, 0, x) for x in range(3)]
        z0 = moment(z, 0, 0)
        assert 0 <= v <= u <= 6*S*S and DELTA*sine[0] <= F(1, 4096)
        g = TAN["growth"](dict(upper=u, lower=v))
        base = advance(base, F(0), g, iw, ip, field, sine)
        uniform = advance(uniform, DELTA, g, iw, ip, field, sine)
        response = sensitivity(response, g, ip, iz, 5*uniform[0], sine[0], z0)
        steps.append((j, *summary, *field, *sine, z0,
                      *(int(v*Q) for v in (*base, *uniform, *response))))
        if max(base[0], uniform[0])*4096 >= 1:
            print("246 failed Y at step", j, flush=True)
            break
        if j % 10 == 0:
            print("246 constructed step", j, flush=True)
    else:
        bounds = evaluate(w, p, z, base, uniform, response)
    write("steps", "step upper lower Iw Ip Iz W0 W1 W2 P0 P1 P2 Z0 "
          "Y0 d10 d20 d30 Y d1 d2 d3 Yp Yz dp", steps)
    write("bounds", "name lo80 hi80 target_lo target_hi passed", bounds)
    print("246 steps", len(steps), "bounds", len(bounds),
          "misses", [row[0] for row in bounds if row[-1] == 0], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
