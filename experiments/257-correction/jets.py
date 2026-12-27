"""Bound five parameter coefficients and the next terms in the fold law."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def locate(name, base, original=None):
    path = HERE/name
    return path if path.exists() else HERE.parent/base/(original or name)


WAVE = run_path(str(locate("persist.py", "156-persist")))
TAN = run_path(str(locate("perturb.py", "189-perturb")))
S, Q, DEN = 2**80, 2**128, TAN["DEN"]
T, RADIUS, DELTA = F("4.39213548172"), F("4e-11"), F("1e-11")
LOCAL = 16*T-70
LAYERS = [(0, 0), (1, 0), (0, 1), (2, 0), (1, 1)]
ORDERS = (5, 3, 2, 1, 0)
LABELS = "wpzde"
assert S == TAN["S"] and TAN["K"] == 80
assert 16*RADIUS < LOCAL < 1-16*RADIUS


def center():
    path = locate("bounds246.csv", "246-critical", "bounds.csv")
    with path.open(newline="") as f:
        bounds = {row["name"]: [F(int(row[k]), S) for k in ("lo80", "hi80")]
                  for row in csv.DictReader(f)}
    b = F(floor(sum(bounds["b_star"])*2**47+F(1, 2)), 2**48)
    assert max(abs(x-b) for x in bounds["b_star"]) <= DELTA
    assert max(abs(x-T) for x in bounds["T_star"]) <= RADIUS
    return b


def write(filename, header, rows):
    with (HERE/filename).open("w", newline="") as file:
        dest = csv.writer(file, lineterminator="\n")
        dest.writerow(header)
        for row in rows:
            assert len(row) == len(header)
            dest.writerow(row)


def mixed(w, p):
    """Coefficients of wp and of the first b variation of |w|²."""
    def pair(rows):
        return ([TAN["pack"](r) for r in rows], [TAN["pack"](r[::-1]) for r in rows])
    a, b = pair(w)
    c, d = pair(p)
    direct, real = [], []
    for j in range(33):
        indices = range(max(0, j-16), min(j, 16)+1)
        direct.append(sum(a[i]*c[j-i] for i in indices))
        real.append(sum(a[i]*d[j-i]+b[i]*c[j-i] for i in indices))
    return direct, real


def forced(inputs, first, sign, square, power, direct, real):
    # sign=-1 when a common i has been removed from both responses.
    # Product widths are 2*128+80 and 128+2*80. Center the latter.
    pack = TAN["pack"]
    shift = 48*8*TAN["WIDTH"]
    assert TAN["OFFSET"] > 9*(257*17)**2*TAN["CAP"]**3
    a = [pack(row) for row in first]
    b = [sign*pack(row[::-1]) for row in first]
    rows, front, back = [], [], []

    def append(data):
        rows.append(data)
        front.append(pack(data))
        back.append(sign*pack(data[::-1]))

    for row in inputs:
        append(row)
    integral = 0
    for j in range(49):
        indices = range(max(0, j-32), min(16, j)+1)
        source = sum(real[j-i]*a[i]+direct[j-i]*b[i] for i in indices)
        code = sum(2*power[j-i]*front[i]+square[j-i]*back[i] for i in indices)
        code += (source*(1 if sign == 1 else 2)) << shift
        error = [16*x for x in TAN["unpack"](code)]
        if j <= 16:
            factor = 4096*(j+2)*(j+1)*S*S
            updated = []
            for i, value in enumerate(rows[j]):
                index = i+256
                term = ((i-80)**2-16)*value
                if j < 16:
                    term += 128*(j+1)*rows[j+1][i]
                error[index] += S*S*term
                if j < 15:
                    coefficient = (factor//2-error[index])//factor
                    updated.append(coefficient)
                    error[index] += factor*coefficient
            if updated:
                append(updated)
        sq = sum(v*v for v in error)
        integral += (1+isqrt(sq-1) if sq else 0)*(TAN["MULTIPLE"]//(j+1))
    return rows, integral


def coefficients(b1):
    w = WAVE["launch"](128, 16, S)
    p, z = TAN["initial"](1), TAN["initial"](-1)
    d, e = [([0]*161, [0]*161) for _ in range(2)]
    for s in (-1, 1):
        w[1][128+2*s] = int(s*b1*S/32)
        p[1][80+s] = 0
        p[1][80+2*s] = s*S//32
    for _ in range(71):
        field, summary = WAVE["build"](128, 16, 16, S, *w)
        pair = TAN["pairs"](field)
        sine, ip = TAN["build"](p, 1, *pair)
        cosine, iz = TAN["build"](z, -1, *pair)
        cross = mixed(field, sine)
        second, idd = forced(d, sine, 1, *pair, *cross)
        both, ie = forced(e, cosine, -1, *pair, *cross)
        fields = [field, sine, cosine, second, both]
        yield fields, (*summary, ip, iz, idd, ie)
        w, p, z, d, e = map(WAVE["join"], fields)


def derivative(rows, spatial, time=0, bounded=True, cosine=False):
    width = len(rows[0])//2
    total = 0
    for j in range(time, 17):
        factor = 16**time*factorial(j)//factorial(j-time)
        terms = (v*k**spatial for k, v in enumerate(rows[j], -width))
        if bounded:
            total += factor*sum(map(abs, terms))
        else:
            total += factor*sum(terms)*LOCAL**(j-time)
    if not bounded:
        total *= (-1)**((spatial+int(cosine))//2)
    return F(total)/(S*4**spatial)


def multiply(left, right):
    result = defaultdict(F)
    for (a, b, m), x in left.items():
        for (c, d, n), y in right.items():
            if m+n <= 4 and b+d <= 1:
                result[a+c, b+d, m+n] += x*y
    return result


def shift(data):
    result = defaultdict(F)
    for (a, b, m), v in data.items():
        for k in range(a+1):
            if (k, b) in LAYERS:
                result[k, b, m] += comb(a, k)*DELTA**(a-k)*v
    return result


def cube_term(data, j, m):
    total = F(0)
    a, b = j
    for x, y, z in product(range(a+1), range(b+1), range(m+1)):
        for i, k, n in product(range(a-x+1), range(b-y+1), range(m-z+1)):
            total += data[x, y, z]*data[i, k, n]*data[a-x-i, b-y-k, m-z-n]
    return total*factorial(m)


def up(value):
    return F(ceil(value*Q), Q)


def advance(previous, summary, sums):
    upper, lower, *residual = summary
    assert 0 <= lower <= upper <= 6*S*S
    growth = TAN["growth"](dict(upper=upper, lower=lower))
    original = {(*j, m): v/factorial(m) for j, part in zip(LAYERS, sums)
                for m, v in enumerate(part)}
    shifted = shift(original)
    assert DELTA*(sums[1][0]+DELTA*sums[3][0]) <= F(1, 4096)
    cost = shift({(*j, 0): F(v, DEN) for j, v in zip(LAYERS, residual)})
    cube = multiply(multiply(original, original), original)
    remainder = shift({k: v for k, v in cube.items() if k[:2] not in LAYERS})
    active = shifted.copy()
    out = {}
    for j, order in zip(LAYERS, ORDERS):
        def source(m):
            return (cube_term(active, j, m)-cube_term(shifted, j, m)
                    +factorial(m)*remainder[(*j, m)])
        key = (*j, 0)
        y = up(growth*(previous.get(key, 0)+cost[key]+source(0)/16))
        if j == (0, 0):
            assert y*4096 < 1
        out[key] = y
        d = 5*y
        for m in range(order):
            active[(*j, m)] += d/factorial(m)
            increment = (17*d/16+source(m))/16+28*96**m*cost[key]
            new = (*j, m+1)
            d = up(previous.get(new, 0)+increment)
            out[new] = d
        if order < 5:
            active[(*j, order)] += d/factorial(order)
    return out


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, item):
        other = interval(item)
        return Interval(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, item):
        return self+(-interval(item))

    def __mul__(self, item):
        other = interval(item)
        values = [a*b for a, b in product((self.lo, self.hi), (other.lo, other.hi))]
        return Interval(min(values), max(values))

    __rmul__ = __mul__

    def __truediv__(self, item):
        other = interval(item)
        assert other.lo*other.hi > 0
        return self*Interval(1/other.hi, 1/other.lo)

    def sqrt(self):
        low = isqrt(floor(self.lo*S*S))
        high = isqrt(ceil(self.hi*S*S))
        return Interval(F(low, S), F(high+(high*high < self.hi*S*S), S))


def interval(value):
    return value if isinstance(value, Interval) else Interval(value)


def measure(data, errors, b1):
    rows = []

    def keep(name, result, lo="", hi=""):
        result = interval(result)
        a, b = floor(S*result.lo), ceil(S*result.hi)
        ok = ""
        if lo or hi:
            ok = int((not lo or F(lo)*S < a) and (not hi or F(hi)*S > b))
        rows.append((name, a, b, lo, hi, ok))
        return Interval(F(a, S), F(b, S))

    def axis(name, field, x=0, t=0, lo="", hi=""):
        i = LABELS.index(field)
        a, b = LAYERS[i]
        center = derivative(data[i], x, t, False, b)
        radius = RADIUS*derivative(data[i], x, t+1)
        for coeff, (k, c) in zip(data, LAYERS):
            if k > a and b == c:
                radius += comb(k, a)*DELTA**(k-a)*derivative(coeff, x, t)
        ref = keep("ref_"+name, Interval(center-radius, center+radius))
        change = errors[a, b, x]*(1 if x else 5)
        if t:
            change = change/4+errors[a, b, x+1]
        return keep(name, factorial(a)*(ref+Interval(-change, change)), lo, hi)

    keep("b1", b1)
    v = axis("v", "w", 0, 1)
    rxx = axis("Rxx", "w", 2)
    ixt = axis("Ixt", "w", 1, 1)
    ixxx = axis("Ixxx", "w", 3)
    rxxxx = axis("Rxxxx", "w", 4)
    rxxt = axis("Rxxt", "w", 2, 1)
    ixxxxx = axis("Ixxxxx", "w", 5)
    ixxxt = axis("Ixxxt", "w", 3, 1)
    rb = axis("Rb", "p")
    rbt = axis("Rbt", "p", 0, 1)
    ixb = axis("Ixb", "p", 1)
    ixbt = axis("Ixbt", "p", 1, 1)
    rxxb = axis("Rxxb", "p", 2)
    ixxxb = axis("Ixxxb", "p", 3)
    D = axis("D", "z", 0, 0, "-.0540", "-.0538")
    rxc = axis("Rxc", "z", 1)
    ixxc = axis("Ixxc", "z", 2)
    ict = axis("Ict", "z", 0, 1)
    rbb = axis("Rbb", "d")
    ixbb = axis("Ixbb", "d", 1)
    ibc = axis("Ibc", "e")

    assert v.hi < 0 and D.hi < 0
    rtt = keep("Rtt", rxx-v/2)
    ixtt = keep("Ixtt", ixxx-ixt/2)
    t1 = keep("T1", -rb/v)
    t2 = keep("T2", -(rbb+2*rbt*t1+rtt*t1*t1)/v)
    A = keep("A", -ixb-ixt*t1, ".556", ".557")
    s2 = keep("s2", ixbb+2*ixbt*t1+ixtt*t1*t1+ixt*t2)
    H = keep("H", -rxx/(2*v))
    v1 = keep("v1", rbt+rtt*t1)
    H1 = keep("H1", -((rxxb+rxxt*t1)/2+H*v1)/v)
    B = keep("B", ixxx/6+H*ixt, ".01515", ".01518")
    D1 = keep("D1", ibc+ict*t1)
    B1 = keep("B1", (ixxxb+ixxxt*t1)/6+H1*ixt+H*(ixbt+ixtt*t1))
    K = keep("K", -(rxxxx/24+H*rxxt/2+H*H*rtt/2)/v)
    M = keep("M", -rxc/v)
    E = keep("E", ixxxxx/120+H*ixxxt/6+K*ixt+H*H*ixtt/2)
    mixed = keep("F", ixxc/2+H*ict+M*ixt)
    V = keep("V", rxxt/2+H*rtt)
    assert A.lo > 0 and B.lo > 0 and H.hi < 0
    X = keep("X", (A/B).sqrt(), "6.057", "6.059")
    G = keep("G", -H*X*X, "22.42", "22.43")
    root = Interval(3).sqrt()
    C = keep("C", -2*A*X/(3*root*D), "24.07", "24.08")

    ks = keep("k_s", -3*s2/(4*A), "-1.9", "-1.7")
    kb = keep("k_B", -B1/(2*B), "-13.7", "-13.5")
    ke = keep("k_E", -E*A/(6*B*B), "-18.3", "-18.1")
    kd = keep("k_D", -D1/D, "-7.6", "-7.3")
    kf = keep("k_F", -mixed*A/(3*B*D), "12.1", "12.4")
    keep("kappa", ks+kb+ke+kd+kf, "-29", "-28")
    keep("without_E", ks+kb+kd+kf, "-10.8", "-10.4")
    keep("without_F", ks+kb+ke+kd, "-41.3", "-40.8")

    a, b, c = s2/(2*A), B1/B, E*A/(B*B)
    d, e = D1*C/(A*X), mixed*X*C/A
    eta = keep("eta", -(a+b+c)/2, "-70", "-68")
    gamma = keep("gamma", 2*eta-(H1*X*X+K*X*X*X*X)/G, "-148", "-145")
    keep("share", 2*eta/gamma, ".93", ".95")
    rho = F(5, 4)
    lo, hi = F("1.18565896"), F("1.18565898")
    offset = Interval(2*rho)/(3*root)
    left = keep("P_left", Interval(lo**3-lo)-offset, "", "0")
    right = keep("P_right", Interval(hi**3-hi)-offset, "0")
    if left.hi >= 0 or right.lo <= 0:
        return rows
    y = Interval(lo, hi)
    y2 = y*y
    py = 3*y2-1
    f = a*y+b*y*y2+c*y*y2*y2+d*rho+e*y2*rho
    fy = a+3*b*y2+5*c*y2*y2+2*e*y*rho
    g = -(H1*X*X*y2+K*X*X*X*X*y2*y2+M*X*C*y*rho)/G
    h = (v1+V*X*X*y2)/v
    shift = keep("position", -f/py, "-102", "-100")
    keep("time", 2*y*shift+g, "-241", "-238")
    keep("determinant", 6*y*shift+fy+h*py, "507", "514")
    return rows


def run():
    b1 = center()
    header = "step upper lower Iw Ip Iz Id Ie".split()
    header += [label.upper()+str(m) for label in LABELS for m in range(5)]
    header += [("Y"+label if not m else "d"+label+str(m))+"_128"
               for label, order in zip(LABELS, ORDERS) for m in range(order+1)]
    steps, errors = [], {}
    for j, (fields, summary) in enumerate(coefficients(b1), 1):
        sums = [[derivative(data, m) for m in range(5)] for data in fields]
        errors = advance(errors, summary, sums)
        steps.append((j, *summary, *(v for row in sums for v in row),
                      *(int(Q*v) for v in errors.values())))
        if j % 10 == 0:
            print("257 fields through step", j, flush=True)
    bounds = measure(fields, errors, b1)
    write("steps.csv", header, steps)
    write("bounds.csv", "name lo80 hi80 target_lo target_hi passed".split(), bounds)
    print("257 steps", len(steps), "bounds", len(bounds),
          "misses", [r[0] for r in bounds if r[-1] == 0], flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
