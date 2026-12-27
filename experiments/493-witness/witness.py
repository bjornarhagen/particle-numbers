"""Full Fourier residual of the five-turn witness. Second-order wave equation."""

import csv
from fractions import Fraction as Q
from math import ceil, comb, factorial, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 220
L, DEG, J, K = 9, 25, 16, 12
S = 1 << 116
BITS = 264
MASK = (1 << BITS)-1
HALF = 1 << (BITS-1)
WEIGHTS = [(K+abs(m))**2 for m in range(-L, L+1)]
FULL = [(K+abs(m))**2 for m in range(-2*L, 2*L+1)]
STEPGRID = 1 << 49
EPS = Q(1, 10**6)


class Box:
    """Interval on a dyadic grid. Constructor inputs are scaled integers."""

    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, x):
        y = box(x)
        return Box(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return x+(-self)

    def __mul__(self, x):
        y = box(x)
        z = [self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi]
        return Box(min(z)//GRID, -(-max(z)//GRID))

    __rmul__ = __mul__

    def __truediv__(self, x):
        y = box(x)
        assert y.lo > 0
        return self*Box(GRID**2//y.hi, -(-GRID**2//y.lo))

    def inside(self, a, b):
        return Q(a)*GRID < self.lo <= self.hi < Q(b)*GRID

    def display(self, places=9):
        lo, hi = [x*10**places//GRID for x in (self.lo, self.hi)]
        assert lo == hi
        return lo


def box(x, y=None):
    if isinstance(x, Box):
        return x
    if y is None:
        y = x
    assert isinstance(x, (int, Q)) and isinstance(y, (int, Q))
    return Box(floor(x*GRID), ceil(y*GRID))


def atan(q):
    series = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(77)]
    return box(sum(series[:-1]), sum(series))


def decay(t):
    x = box(t)
    assert 0 <= x.lo <= x.hi <= 14*GRID
    val = term = box(1)
    for j in range(1, 141 if x.hi > 5*GRID else 101):
        term = term*(-x)/j
        prev, val = val, val+term
    return Box(prev.lo, val.hi)


def initial():
    delta = Q(3, 10**6)
    # Fourier coefficients of exp(iz) times the degree L-1 launch expansion.
    a = [Q(0)]*(2*L+1)
    for i in range(L):
        for j in range(i+1):
            a[L+1+i-2*j] += (-1)**j*comb(i, j)*(delta/2)**i/factorial(i)
    pos = [round(x*S) for x in a]
    slope = [round(-5*x*S/(4*J)) for x in a]
    eta = delta*Q((K+1)**2, K**2)
    assert eta < Q(1, 2)
    tail = 2*Q((K+1)**2, K**2)*eta**L/factorial(L)
    rounding = Q((1+J)*sum(WEIGHTS), 2*S*K**2)
    return pos, slope, ceil(S*(rounding+Q(9, 4)*tail))


def pack(row):
    assert len(row) == 2*L+1 and max(map(abs, row)) <= 4*S
    val = 0
    for x in reversed(row):
        val = (val << BITS)+x
    return val


def product(a, b, power):
    # Index m+2L corresponds to m in the product. Inputs are indexed by m+L.
    # At each power at most (DEG+1)(2L+1) products reach any one digit.
    out = sum(a[j]*b[power-j] for j in range(max(0, power-DEG), min(power, DEG)+1))
    coeff = []
    for _ in range(4*L+1):
        x = ((out+HALF) & MASK)-HALF
        coeff.append(x)
        out = (out-x) >> BITS
    assert out == 0
    return coeff


def advance(start, slope):
    """Return P and the complete acceleration residual upper bound."""
    p = [start, slope]
    direct, reflected, w = [], [], []
    error = defect = mag = 0
    for i in range(2*DEG+1):
        if i <= DEG:
            mag += sum(d*abs(x) for d, x in zip(WEIGHTS, p[i]))
            direct.append(pack(p[i]))
            reflected.append(pack(p[i][::-1]))
        square = product(direct, reflected, i)
        if i <= DEG:
            saved = [(v+S//2)//S for v in square[L:3*L+1]]
            w.append(pack(saved))
            for j, x in enumerate(saved, L):
                square[j] -= S*x
        defect += sum(d*abs(x) for d, x in zip(FULL, square))
        mixed = product(direct, w, i)
        residual = [2*x for x in mixed]
        if i <= DEG:
            for j, x in enumerate(p[i]):
                residual[L+j] += (8*(j-L)**2-2)*S*x
        if i < DEG:
            for j, x in enumerate(p[i+1]):
                residual[L+j] += J*(i+1)*S*x
        if i+2 <= DEG:
            den = 2*J**2*(i+1)*(i+2)*S
            new = [(-r+den//2)//den for r in residual[L:3*L+1]]
            p.append(new)
            for j, x in enumerate(new, L):
                residual[j] += den*x
        error += sum(d*abs(x) for d, x in zip(FULL, residual))
    amplitude = Q(mag, K**2*S)
    acc = Q(error, 2*K**2*S**2)+amplitude*Q(defect, K**2*S**2)
    return p, amplitude, acc


def sample(coeff, tick):
    total = 0
    for x in reversed(coeff):
        total = (total*tick)//STEPGRID+x
    return total


def strict(x, radius):
    assert abs(x) > radius, ("sign", x, radius)
    return 1 if x > 0 else -1


def enclose(coeff, left, right, radius):
    # Horner rounds down by at most one unit per stage on [0,1].
    at = sample(coeff, left)
    derivative = sum(i*abs(x) for i, x in enumerate(coeff))
    change = (derivative*(right-left)+STEPGRID-1)//STEPGRID
    pad = radius+change+len(coeff)
    return box(Q(at-pad, S), Q(at+pad, S))


def contributions(poly, left, right, radius):
    mean = [row[L] for row in poly]
    carrier = [row[L+1] for row in poly]
    whole = list(map(sum, poly))
    rest = [total-a-b for total, a, b in zip(whole, mean, carrier)]
    return [enclose(c, left, right, radius) for c in (whole, mean, carrier, rest)]


def stationary(index, poly, bound, residual):
    field = list(map(sum, poly))
    v = [i*J*x for i, x in enumerate(field) if i]
    a = [i*J*x for i, x in enumerate(v) if i]
    guard = 8*bound+len(v)
    left, right = 0, STEPGRID
    s = strict(v[0], guard)
    end = strict(sum(v), guard)
    if abs(v[0]) > guard+sum(map(abs, v[1:])):
        assert s == end
        return None
    # Otherwise prove strict monotonicity of the true velocity on the step.
    direction = strict(a[0], 1100*bound+ceil(S*residual)+sum(map(abs, a[1:])))
    if s == end:
        return None
    assert direction == end

    def before(t):
        return s*sample(v, t)

    while right-left > 1:
        middle = (left+right)//2
        val = before(middle)
        if val > guard:
            left = middle
        elif val < -guard:
            right = middle
        else:
            half = 1
            while half <= STEPGRID:
                low = max(left, middle-half)
                high = min(right, middle+half)
                if before(low) > guard and before(high) < -guard:
                    left, right = low, high
                    break
                half *= 2
            break
    assert before(left) > guard and before(right) < -guard
    time = (index+box(Q(left, STEPGRID), Q(right, STEPGRID)))/J
    fields = contributions(poly, left, right, bound)
    assert fields[0].lo*fields[0].hi > 0
    maximum = (fields[0].lo > 0) != (direction > 0)
    return time, fields, maximum


def integrate():
    assert 16*S*S*(DEG+1)*(2*L+1) < HALF
    assert K <= 16 and 4*K**2+4+1+3*(2+EPS)**2 < 1100
    pos, slope, bound = initial()
    assert max(abs(pos[L+1]), abs(slope[L+1])) <= 2*S
    turning, controls = [], []
    for i in range(16*J):
        poly, mag, residual = advance(pos, slope)
        assert mag <= 2
        y = (1+3*(mag+EPS)**2)/J
        assert 0 < y < 4
        # E in units of 1/S. The step bound holds also at interior points.
        bound = ceil((bound+S*residual/J)/(1-y/4)**4)
        assert bound < EPS*S, (i, "first exit", bound)
        root = stationary(i, poly, bound, residual)
        if root:
            turning.append(root)
        # Exact sums preserve both P and V=J times its local derivative.
        pos = list(map(sum, zip(*poly)))
        slope = [sum(j*x for j, x in enumerate(col)) for col in zip(*poly)]
        if i+1 in (J, 4*J, 8*J, 12*J, 16*J):
            fields = contributions(poly, STEPGRID, STEPGRID, bound)
            controls.append(((i+1)//J, fields))
    print("493 position error through 16 below or equal to", Q(bound, S))
    return turning, controls


def above(value, threshold):
    delta = value-threshold
    assert delta.lo*delta.hi > 0, "unresolved comparison"
    return delta.lo > 0


def trials():
    pi = 16*atan(5)-4*atan(239)
    assert pi.inside("3.14159", "3.14160")
    T = Q(5, 2)*pi
    marker = decay(T)
    assert marker.inside(".000388", ".000389")
    turning, snapshots = integrate()
    tests, controls, misses = [], [], []
    if len(turning) != 9:
        misses.append(("stationary count", len(turning)))
    for j, (time, fields, maximum) in enumerate(turning, 1):
        total, mean, carrier, rest = fields
        peak = total*total
        high = int(above(peak, marker)) if maximum else -1
        tests.append([j, time.display(5), *(x.display(7) for x in fields), peak.display(8), high])
        if high != int(j < 9) or (total.lo > 0) != (j % 2 == 0):
            misses.append(("sign", j))
        if j == 8 and not peak.inside(".00149", ".00150"):
            misses.append("eighth")
        if j == 9:
            if not time.inside("15.695", "15.696") or not peak.inside(".000108", ".000109"):
                misses.append("ninth")
            if not (mean.inside(".010", ".014") and carrier.inside("-.024", "-.021")
                    and rest.inside("-.0001", ".0001") and above((total-mean)*(total-mean), marker)):
                misses.append("contributions")
        if j <= 6:
            if above(peak, decay(T/2+T/(4*j))) != (j <= 5):
                misses.append(("earlier threshold", j))
            if j < 6 and not above(peak, Q(".01")):
                misses.append(("high gate", j))
            if j == 6 and not peak.inside(".007", ".01"):
                misses.append("sixth gate")
    for t, fields in snapshots:
        controls.append([t, *(x.display(7) for x in fields)])
        if t in (12, 16):
            low, high = (".00064", ".00065") if t == 12 else (".0145", ".0147")
            mean = fields[1]
            if not (mean.inside(low, high) or (-mean).inside(low, high)):
                misses.append(("mean", t))
    assert len(controls) == 5
    print("493 certificate checks missing the stated claims", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = trials()
    save("tests.csv", "j time field mean carrier other peak high", tests)
    save("controls.csv", "time field mean carrier other", controls)
