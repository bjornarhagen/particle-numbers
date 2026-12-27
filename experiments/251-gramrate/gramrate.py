"""251. Backward traces and their amplitude derivatives at a moving event."""
import csv
from fractions import Fraction as Q
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = 2**80
T = Q(round(Q("4.8707084490933115")*2**40), 2**40)
DT = Q(5, 10**13)
H = [(T-Q(77, 16))/2]+[Q(1, 16)]*77+[(T-Q(77, 16))/2]
KNOT = [sum(H[:i], Q(0)) for i in range(80)]
NAMES = "X Y U Xd Yd Ud".split()
STRIDE = 33
VOLUME = STRIDE**2
CELLS = [(i, m-i, i+33*(m-i)) for m in range(17) for i in range(m+1)]
FINE = [(i, m-i, i+33*(m-i)) for m in range(33) for i in range(m+1)]
MODULE = HERE/"adjoint.py"
OLD = run_path(str(MODULE if MODULE.exists() else HERE.parent/"221-adjoint"/"adjoint.py"))
assert OLD["Q"] == S and OLD["POINTS"] == CELLS


def read(tag, path):
    csv.field_size_limit(2**20)
    p = HERE/(tag+".csv")
    if not p.exists():
        p = HERE.parent/path
    with p.open(newline="") as f:
        yield from csv.DictReader(f)


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(fields.split())
        for row in rows:
            assert len(row) == len(fields.split())
            out.writerow(row)


def up(x):
    return Q(ceil(x*S), S)


def nearest(x):
    return floor(x+Q(1, 2))


def dec(x):
    return Q(int(x), S)


class Box:
    def __init__(self, left, right=None):
        self.lo = Q(left)
        self.hi = self.lo if right is None else Q(right)
        assert self.lo <= self.hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self+y

    def __mul__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        combo = [i*j for i in (self.lo, self.hi) for j in (y.lo, y.hi)]
        return Box(min(combo), max(combo))

    __rmul__ = __mul__

    def __truediv__(self, y):
        if not isinstance(y, Box):
            y = Box(y)
        assert y.lo*y.hi > 0
        return self * Box(1/y.hi, 1/y.lo)

    def __abs__(self):
        return Box(max(self.lo, -self.hi, 0), max(self.hi, -self.lo))



    def mid(self):
        return (self.lo+self.hi)/2

    def root(self):
        assert self.lo >= 0
        return Box(Q(isqrt(floor(self.lo*S*S)), S),
                   Q(isqrt(ceil(self.hi*S*S)-1)+1, S) if self.hi else 0)

    def rounded(self):
        return Box(-up(-self.lo), up(self.hi))


PAR = {r["name"]: Box(dec(r["lo80"]), dec(r["hi80"]))
       for r in read("scalar", "250-rayrates/bounds.csv")}
assert abs(PAR["T"]-T).hi <= DT
RHO = PAR["T"]/T
RATE = PAR["Tdot"]/T
q = RATE.mid()
d, dd = PAR["d"], PAR["ddot"]
D, DD = d.mid(), dd.mid()
PI = Box(Q("3.14159"), Q("3.14160"))


def setup():
    def unpack(row, width):
        z = list(map(int, row["coefficients"].split()))
        return [[(m, c) for m, c in enumerate(z[i:i+width], -(width//2)) if c]
                for i in range(0, len(z), width)]

    def sums(arr, t, k):
        return Q(sum((16*j if t else 1)*abs(m**k*c) for j, row in enumerate(arr)
                     for m, c in row), S*4**k)

    def reference(rows, extra):
        tail = sum(abs(c)*(abs(k)**17) for row in rows for k, c in row)
        gap = (Q(tail, S*64**17*factorial(17))+sums(rows, 0, 0)/2**81
               +Q(578, 2**88)+Q(306, S)+extra)
        return rows, gap

    assert KNOT[-1] == T and T < 5
    assert (1+Q(21, 64*128-21))**128 < 2
    assert (1+Q(5, 4*128-5))**128 < 4
    assert (1+Q(2, 126))**128 < 8
    assert Q(5, 4)**33/factorial(33)+Q(2, 2**96) < Q(4, 2**96)
    assert Q(128*6, 2**96)*(1+Q(4, 2**96))**128 < Q(1, 2**84)
    assert Q(5, 4)**33/factorial(33)+2*Q(1, 64)**17/factorial(17) < Q(3, S)

    from math import lcm
    denom = 256*S**3*lcm(*range(1, 50))
    wave = (r for r in read("steps", "156-persist/steps.csv") if r["id"] == "2")
    linear = (r for r in read("tangent", "189-perturb/tangent.csv") if r["input"] == "sin")
    collection = []
    maxima = [0]*7
    y = yp = dx = iw = ip = z0 = Q(0)
    g = []
    for r in read("steps250", "250-rayrates/steps250.csv"):
        w, z = next(wave), next(linear)
        assert int(w["step"]) == int(z["step"]) == int(r["step"]) == 1+len(g)
        g.append(Q(r["growth"]))
        a, b = unpack(w, 257), unpack(z, 161)
        assert len(a) == len(b) == 17
        Y, d1, d2, Yp, q1 = [Q(int(r[j]), 2**128) for j in ("Y", "d1", "d2", "Yp", "q1")]
        iw, ip = max(iw, Q(int(w["integral"]), denom)), max(ip, Q(int(z["integral"]), denom))
        y, yp, dx, z0 = max(y, Y), max(yp, Yp), max(dx, d1), max(z0, Q(r["P0"]))
        terms = [sums(a, 1, 0)+d1+5*Y/4, Q(r["W1"])+d1, Q(r["W2"])+d2,
                 sums(a, 1, 1)+d2+d1/4, Q(r["P0"])+5*Yp,
                 sums(b, 1, 0)+q1+5*Yp/4, Q(r["P1"])+q1]
        maxima = [max(k, ceil(x)) for k, x in zip(maxima, terms)]
        collection.append((a, b))

    assert len(g) == 78
    ut, ux, uxx, utx, p0, pt, px = maxima
    assert 6*(5*y+DT*ut)+27*abs(RHO*RHO-1).hi < Q(1, 64)
    yb = 2*(y+iw)
    assert yb < Q(1, 4096)
    eb = 5*yb
    ept = 10*(yp+ip+18*eb*z0/16)
    ds = 2*(dx+27*eb/16+28*iw)
    refs = []
    utt = uxx+Q(ut, 2)+24
    for a, b in collection:
        t = [[(k, c*16*j) for k, c in a[j]] for j in range(1, 17)]+[[]]
        x = [[(k, c*k) for k, c in row if k] for row in a]
        refs.append([reference(a, eb+DT*(ut+ux)),
                     reference(t, ds+eb/4+DT*(utt+utx)),
                     reference(x, 4*(ds+DT*(uxx+utx))),
                     reference(b, ept+DT*(pt+px))])

    peak = p0+abs(RATE).hi*(5*ut+6*ux)
    source = 54*RHO.hi*abs(RATE).hi+18*RHO.hi**2*peak
    growth, rate_sum = Q(1), Q(0)
    multipliers = [(0, 0)]
    for rate in g:
        growth = Q(ceil(2**128*growth*rate), 2**128)
        rate_sum = up(rate_sum+rate)
        multipliers.append((20*RHO.hi*growth, 20*growth*(abs(RATE).hi+source*RHO.hi*rate_sum/24)))
    return refs, multipliers, peak+1, ut+ux, maxima


def components(refs, t, x, sigma, h, l, deriv):
    # Form V using exact dyadic multipliers, then drop degree 17.
    field, time, space, tangent = (OLD["local"](data, x, sigma, h, l) for data in refs)
    changes = [tangent[part].copy() for part in range(2)]
    offsets = [(0, q*t, q*x/4), (1, -q*h, -q*h/4), (33, -q*l, q*l/4)]
    for _, _, n in CELLS:
        for delta, tc, xc in offsets:
            for part in (0, 1):
                changes[part][n+delta] += tc*time[part][n]+(1 if part else -1)*xc*space[1-part][n]
    tail = sum(abs(a[n]) for a in changes for i, j, n in FINE if i+j == 17)
    for a in changes:
        for i, j, n in FINE:
            a[n] = floor(a[n]) if i+j <= 16 else 0
    error = (tangent[2]+T*(abs(q)*(time[2]+space[2]/4)+abs(RATE-q).hi*deriv)
             +Q(tail+306, S))
    assert error < 1
    return field, (*changes, up(error))


DR = 2*q
DEN = DR.denominator
ROUND = OLD["ROUND"]


def matrices(field, tangent, peak):
    x, y, e = field
    u, v, f = tangent
    op, base = OLD["matrix"](x, y)
    aa, ab, bb = [0]*VOLUME, [0]*VOLUME, [0]*VOLUME
    for _, _, i in CELLS:
        for _, _, j in CELLS:
            aa[i+j] += x[i]*u[j]
            ab[i+j] += x[i]*v[j]+y[i]*u[j]
            bb[i+j] += y[i]*v[j]
    da, dm = [], []
    scaled = [0]*33
    # da and dm must be indexed by the full stride including its unused slots.
    da = [(0, 0, 0)]*VOLUME
    dm = da.copy()
    for i, j, n in FINE:
        a, b = aa[n], bb[n]
        da[n] = (-6*a-2*b, -2*ab[n], -2*a-6*b)
        dm[n] = tuple(DEN*s+DR.numerator*r for r, s in zip(op[n], da[n]))
        r, s, t = dm[n]
        scaled[i+j] += abs(r)+2*abs(s)+abs(t)

    def c0(z, center):
        return 149*abs(z-center).hi+abs(center)*42*e

    def c1(z, center):
        return 42*peak*abs(z-center).hi+abs(center)*(42*f+6*peak*e)

    g0 = c0(RHO*RHO, 1)
    g1 = c0(2*RHO*RATE, DR)+c1(RHO*RHO, 1)
    ey = c0(RHO*d, D)/2
    edy = (c0(RATE*d+RHO*dd, q*D+DD)+c1(RHO*d, D))/2
    ee = DT/4+Q(20, S)
    ef = DT/T+ee
    eh = abs(RATE-q).hi+abs(q)*(ee+DT/4)
    eu = 2*(3*ef+(1+ee)*e)
    edu = 2*(3*eh+abs(q)*(1+ee)*e+peak*ef+(1+ee)*f)
    return op, da, dm, base, scaled, g0, g1, (Q(0), ey, eu, Q(0), edy, edu)


def boundary(t, width, field, tangent, start, args):
    op, da, *_, budgets = args
    exp = sum((-t/4)**n/factorial(n) for n in range(33))
    series = [floor(S*exp*(width/4)**j/factorial(j)) for j in range(17)]
    coeff = [[[Q(0), Q(0)] for _ in range(34)] for _ in range(6)]
    for n in range(33):
        for a in (0, 1):
            value = Q(op[33*n][a], S**2)
            rate = Q(da[33*n][a], S**2)
            coeff[1][n][a] = D*value/2
            coeff[4][n][a] = ((q*D+DD)*value+D*rate)/2
    for i in range(17):
        for j, entry in enumerate(series):
            factor = Q(-2*entry, S*S)
            for a in (0, 1):
                c, b = field[1-a][33*i], tangent[1-a][33*i]
                coeff[2][i+j][a] += factor*c
                coeff[5][i+j][a] += factor*(b+q*(1-t/4)*c)
                coeff[5][i+j+1][a] += factor*q*width*c/4
    edges, estimates = [], []
    for idx, items in enumerate(coeff):
        line = [start[idx]]
        for j, pair in enumerate(items[:16], 1):
            line.append(tuple(nearest(c*(S*width/j)) for c in pair))
        edges.append(line)
        tail = sum(abs(a)+abs(b) for a, b in items[16:])
        estimates.append(Q(136, S)+width*(budgets[idx]+tail) if idx%3 else Q(0))
    return edges, estimates


def solve(index, top, side, args, area, diagonal, controls):
    op, _, dm, base, scaled, g0, g1, _ = args
    rows = [[0]*VOLUME for _ in range(4)]
    for slot, pos in enumerate((index, index+3)):
        assert top[pos][0] == side[pos][0]
        for j in range(17):
            for k in (0, 1):
                vec = rows[k+2*slot]
                vec[j] = top[pos][j][k]
                vec[33*j] = side[pos][j][k]
    a, b, c, d = rows
    num, den = area.numerator, area.denominator*S**2
    for pairs, loc, shifts in OLD["MIXED"]:
        aa = bb = cc = dd = ee = ff = 0
        for n in shifts:
            k = loc-34-n
            x, y, z = op[n]
            p, r, t = dm[n]
            aa += x*a[k]+y*b[k]
            bb += y*a[k]+z*b[k]
            cc += x*c[k]+y*d[k]
            dd += y*c[k]+z*d[k]
            ee += p*a[k]+r*b[k]
            ff += r*a[k]+t*b[k]
        divisor = pairs*den
        a[loc], b[loc] = [(2*num*u+divisor)//(2*divisor) for u in (aa, bb)]
        dx = divisor*DEN
        c[loc], d[loc] = [(2*num*(u*DEN+v)+dx)//(2*dx)
                          for u, v in ((cc, ee), (dd, ff))]
        if controls is not None and index == 0 and loc == 34:
            other = [(2*num*u+den)//(2*den) for u in (cc, dd)]
            controls.append(Q(max(abs(c[loc]-other[0]), abs(d[loc]-other[1])), S))

    outputs = []
    def tail(norm, op_norm, denominator, error):
        value = sum(v*sum(op_norm[max(0, 15-j):]) for j, v in enumerate(norm))
        return Q(value, S**3*denominator)+error*Q(sum(norm), S)

    source = Q(0)
    for idx, (x, y) in enumerate(((a, b), (c, d))):
        top_edge = [[0, 0] for _ in range(17)]
        side_edge = [[0, 0] for _ in range(17)]
        trace = [0]*17
        norm = [0]*17
        for i, j, n in CELLS:
            norm[i+j] += abs(x[n])+abs(y[n])
            top_edge[i][0] += x[n]
            top_edge[i][1] += y[n]
            side_edge[j][0] += x[n]
            side_edge[j][1] += y[n]
            if diagonal:
                for k in range(i+1):
                    trace[j+k] += (-1)**k*comb(i, k)*y[n]
        bound = Q(ROUND, S)+area*(tail(norm, base, 1, g0)+source)
        outputs.append((list(map(tuple, top_edge)), list(map(tuple, side_edge)), trace, bound))
        if not idx:
            source = tail(norm, scaled, DEN, g1)
    return outputs


def triangle(refs, mult, peak, deriv):
    panels, traces, control = [], [], []
    error, varied = [Q(0)]*6, [Q(0)]*3
    start = [(0, nearest(S*D)), (0, 0), (0, 0), (0, nearest(S*DD)), (0, 0), (0, 0)]
    tip, change = mult[78]
    residual = abs(d-D).hi+Q(1, S)
    error[0] = tip*residual
    error[3] = tip*(abs(dd-DD).hi+Q(1, S))
    varied[0] = change*residual
    tops, sides = {}, {}
    for level in range(79):
        for i in range(level+1):
            j = level-i
            h, l = H[i], H[j]
            t, x = T-KNOT[i]-KNOT[j], KNOT[j]-KNOT[i]
            tick = ceil(16*t)
            assert 1 <= tick <= 78
            n = min(77, 78-level)
            sigma = 16*t-n
            assert -1 <= sigma-16*(h+l) <= sigma <= 1
            field, tangent = components(refs[n], t, x, sigma, h, l, deriv)
            args = matrices(field, tangent, peak)
            edge = [Q(0)]*6
            if i == 0:
                right, edge = boundary(t, l, field, tangent, start, args)
                start = list(map(OLD["finish"], right))
                sides[0, j] = right
                tops[j, 0] = OLD["reflect"](right)

            top, side = tops.pop((i, j)), sides.pop((i, j))
            answers = [solve(z, top, side, args, h*l, level == 78,
                             control if not level else None) for z in range(3)]
            results = [answers[z][s] for s in range(2) for z in range(3)]
            if level == 78:
                assert h == l
                traces.append((i, j, x-h, 2*h, *(o[2] for o in results)))
            else:
                tops[i, j+1] = [o[0] for o in results]
                sides[i+1, j] = [o[1] for o in results]
            limits = [o[3] for o in results]
            for k in range(6):
                amount = limits[k]+2*edge[k]
                error[k] += mult[tick][0]*amount
                if k < 3:
                    varied[k] += mult[tick][1]*amount
            log = [field[2], tangent[2], args[5], args[6], *edge, *limits]
            panels.append((i, j, tick, *(ceil(S*cost) for cost in log)))
        if level%8 == 0:
            print("251 diagonal", level, flush=True)
    assert not tops and not sides and len(control) == 1
    return panels, traces, error, varied, control[0]


def gram(traces):
    inner = [[Q(0)]*6 for _ in range(6)]
    from math import lcm
    den = lcm(*range(1, 34))
    co = [[den//(1+j+k) for k in range(17)] for j in range(17)]
    for _, _, left, width, *rows in traces:
        for i, x in enumerate(rows):
            term = [sum(v*c for c, v in zip(col, x)) for col in co]
            for j in range(0, i+1):
                inner[i][j] += width*Q(sum(v*c for c, v in zip(rows[j], term)), den*S*S)
    return [[inner[max(i, j)][min(i, j)] for i in range(6)] for j in range(6)]


def run():
    bounds, controls = [], []
    def note(tag, val):
        pair = (val if isinstance(val, Box) else Box(val)).rounded()
        bounds.append((tag, int(pair.lo*S), int(pair.hi*S)))
        return pair

    def score(tag, value, weak=False):
        controls.append((tag, floor(S*value), ceil(S*value), int(value >= 0 if weak else value > 0)))

    refs, mult, peak, deriv, maxima = setup()
    for name, val in zip("Ut Ux Uxx Utx P Pt Px".split(), maxima):
        note(name, val)
    panels, traces, err, varied, mixed = triangle(refs, mult, peak, deriv)
    mat = gram(traces)
    errs, noms = {}, {}
    for i, name in enumerate(NAMES):
        n = note("sum"+name, err[i]).hi
        if i >= 3:
            n += note("var"+name, varied[i-3]).hi+abs(RATE).hi*errs[NAMES[i-3]]
        errs[name] = note("eps"+name, n/RHO.lo).hi
        noms[name] = note("norm"+name, (2*PI*mat[i][i]).root()).hi

    G, Gd, K, Kd, delta, ka, kd, nu, nd = [PAR[key] for key in
        ("G", "Gdot", "K", "Kdot", "delta", "kappa", "kappadot", "nu", "nudot")]
    one = Box(1)
    weights = {
        "B": {"Y": one, "X": -ka},
        "H": {"U": one, "Y": -G, "X": G*ka-nu},
        "Hd": {"Ud": one, "Yd": -G, "Xd": G*ka-nu, "Y": -Gd, "X": Gd*ka+G*kd-nd},
    }
    def dot(left, right):
        result = Q(0)
        for x, a in weights[left].items():
            for y, b in weights[right].items():
                result += a.mid()*b.mid()*mat[NAMES.index(x)][NAMES.index(y)]
        return 2*PI*result

    for label, terms in weights.items():
        raw = sum(abs(z).hi*errs[k]+(z.hi-z.mid())*noms[k] for k, z in terms.items())
        errs[label] = note("eps"+label, raw).hi
        noms[label] = note("norm"+label, dot(label, label).root()).hi
    values = []
    for j, right in enumerate(("H", "Hd", "B")):
        gap = (noms["H"]*errs[right]+noms[right]*errs["H"]+errs["H"]*errs[right])
        values.append(note(f"Z{j}", dot("H", right)+Box(-gap, gap)))
    z0, z1, z2 = values
    assert min(z0.lo, z2.lo, delta.lo, -RATE.hi) > 0

    lg = note("Lg", K/(RHO*z0).root())
    amp = note("a", 4*delta*lg*z2/z0)
    rate = Kd/K
    stretch = RATE/(2*RHO)
    factor = PI/(PAR["Tdot"]*delta*z2)
    sigma = note("sigma", factor*((rate-stretch)*z0-z1))
    missing = note("omitG", factor*((rate-stretch)*z0-(z1+Gd*z2)))
    alt = note("omitG_identity", sigma-PI*Gd/(PAR["Tdot"]*delta))
    plain = note("omitStretch", factor*(rate*z0-z1))
    gap = note("stretchShift", factor*stretch*z0)
    note("mixedShift", mixed)
    for name, value, lo, hi in (("ordinary", lg, ".329", ".333"),
                                ("amplitude", amp, "2.55", "2.75"),
                                ("ratio", sigma, "-3.4", "-2.7")):
        score(name, min(value.lo-Q(lo), Q(hi)-value.hi))
    score("criterion", Q("-2.6")-sigma.hi)
    score("omitG", min(missing.lo, -sigma.hi))
    score("identity", min(alt.hi, missing.hi)-max(alt.lo, missing.lo), True)
    score("omitStretch", abs(gap).lo-Q(".05"))
    score("mixed", mixed-Q("1e-6"))
    score("corner", abs(dd).lo)

    fields = " ".join(NAMES)
    save("panels", "i j tick E V M Md "+" ".join("edge"+k for k in NAMES)+" "+fields, panels)
    save("traces", "i j left width "+fields,
         [(i, j, left, width, *(" ".join(map(str, row)) for row in data))
          for i, j, left, width, *data in traces])
    save("bounds", "name lo80 hi80", bounds)
    save("controls", "name lo80 hi80 passed", controls)
    print("251 misses:", [k for k, _, _, ok in controls if not ok])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
