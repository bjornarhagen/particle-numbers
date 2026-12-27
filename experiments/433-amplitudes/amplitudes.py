"""Energy-limited lengths and the single neighbor mean."""

import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 1 << 256
TICK = 10**20
REPORT = 10**12
PARAMETERS = 1, 2, 4, 6, 8, 10, 12, 14, 16, 20, 24, 32, 48, 64, 96, 128


def up(n, d):
    return -(-n//d)


def number(x):
    if isinstance(x, I):
        return x
    assert isinstance(x, (int, F))
    return I(floor(x*UNIT), ceil(x*UNIT))


class I:
    """Closed integer intervals in units of 2^-256."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    def __add__(self, other):
        y = number(other)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, int) and other >= 0:
            return I(self.lo*other, self.hi*other)
        y = number(other)
        v = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(v)//UNIT, up(max(v), UNIT))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return I(self.lo//other, up(self.hi, other))
        y = number(other)
        assert y.lo > 0
        return self*I(UNIT**2//y.hi, up(UNIT**2, y.lo))

    def __rtruediv__(self, other):
        return number(other)/self

    def __lt__(self, other):
        return self.hi < number(other).lo

    def __gt__(self, other):
        return self.lo > number(other).hi

    def overlaps(self, other):
        return self.lo <= other.hi and self.hi >= other.lo

    def root(self):
        assert self.lo > 0
        return I(isqrt(self.lo*UNIT), 1+isqrt(self.hi*UNIT-1))

    def quantize(self, rounding="nearest"):
        l, h = self.lo*REPORT, self.hi*REPORT
        if rounding == "nearest":
            b = (l+UNIT//2)//UNIT
            assert b*UNIT-UNIT//2 < l <= h < b*UNIT+UNIT//2
            return b
        n = l//UNIT
        assert n*UNIT < l <= h < (n+1)*UNIT and rounding in ("down", "up")
        return n+int(rounding == "up")


def atan(q):
    s = sum(F((-1)**k, (2*k+1)*q**(2*k+1)) for k in range(128))
    return I(floor(s*UNIT), ceil((s+F(1, 257*q**257))*UNIT))


PI = 16*atan(5)-4*atan(239)
assert 3 < PI < F(22, 7)


def circular(z):
    assert 0 <= z.lo <= z.hi <= 3*UNIT
    v = [number(1), number(0)]
    term = number(1)
    for k in range(1, 97):
        term = term*z/k
        v[k % 2] += -term if k % 4 > 1 else term
    tail = (term*z/97).hi
    return v[1]+I(-tail, tail), v[0]+I(-tail, tail)


def hyperbolic(z):
    assert 0 <= z.lo <= z.hi <= 32*UNIT
    total = term = number(1)
    for k in range(1, 193):
        term = term*z/k
        total += term
    exp = total+I(0, 2*(term*z/193).hi)
    return (exp-1/exp)/2, (exp+1/exp)/2


def solve(target):
    def residual(step):
        x = number(step)
        sine, cosine = circular(x)
        return x*sine/cosine-target

    lo, hi = 0, TICK*3//2
    assert residual(0) < 0 < residual(F(3, 2))
    while hi-lo > 1:
        mid = (lo+hi)//2
        z = residual(F(mid, TICK))
        if z < 0:
            lo = mid
        else:
            assert z > 0
            hi = mid
    left, right = F(lo, TICK), F(hi, TICK)
    assert residual(left) < 0 < residual(right)
    for _ in range(112):
        point = (left+right)/2
        z = residual(point)
        if z < 0:
            left = point
        else:
            assert z > 0
            right = point
    return lo, I(floor(left*UNIT), ceil(right*UNIT))


def profile(key):
    y = number(F(key, 8))
    sh, ch = hyperbolic(y)
    ty = sh/ch
    tick, x = solve(y*ty)
    sn, cs = circular(x)
    tx = sn/cs
    assert (x*tx).overlaps(y*ty)
    bright = (1/(cs*cs)+tx/x)/4
    dim = (1/(ch*ch)+ty/y)/4
    energy = 4*x*x*(1/(cs*cs)-tx/x)+4*y*y*(ty/y-1/(ch*ch))
    power = bright+dim
    K = (energy/power).root()
    D = (bright-dim)/power
    alternate = (y*y-x*x+K*K/8)/(x*x+y*y)
    assert D.overlaps(alternate) and D.quantize() == alternate.quantize()
    low = 1/(ch*power.root())
    high = 1/(cs*power.root())
    assert 0 < K < 2*PI and 0 < D < 1 and 0 < low < 1 < high
    assert K > PI or (K < PI and low > 1-K/PI)
    speed = 1/(2*D)
    row = key, tick, *(u.quantize() for u in (K, D, speed, low, high))
    return row, (x, y, cs, ch, power, K, D)


def grid(key, M, profile_data):
    x, y, cs, ch, power, K, D = profile_data
    m = M*M
    J = 4*m
    sx, cx = circular(x/m)
    sy, cy = hyperbolic(y/m)
    bright = (m*cx+circular(2*x)[0]/(2*sx))/(J*cs*cs*power)
    dim = (m*cy+hyperbolic(2*y)[0]/(2*sy))/(J*ch*ch*power)
    S, H = bright+dim, bright-dim
    assert bright > dim > 0
    allowance = 2*K/J
    assert -allowance < S-1 < allowance and -allowance < H-D < allowance

    step = 2*PI/J
    s, c = circular(step)
    sh, chalf = circular(step/2)
    tail = J*(3*step)*(3*step)*(3*step)/48
    L = PI*(1-2*D-3*allowance)-tail*(1+allowance)
    U = J*(S*sh*c-H*chalf*s)
    norm = J*sh*c
    assert norm > 1 and PI-tail > 1 and L < U

    # Rotate opposite speed corrections on counts 3 and 4 to their midpoint.
    assert M*M >= 4 and S*sh > 0
    coordinates = []
    for sign in (1, -1):
        re, im = S*c, sign*H*s
        coordinates.append((re*chalf+sign*im*sh, im*chalf-sign*re*sh))
    assert coordinates[0][0].overlaps(coordinates[1][0])
    assert (-J*coordinates[0][1]).overlaps(U) and (J*coordinates[1][1]).overlaps(U)
    lower, upper = L.quantize("down"), U.quantize("up")

    def decision(e):
        return int(lower > e*REPORT)-int(upper < e*REPORT)

    return (key, M, J, bright.quantize(), dim.quantize(), (H/S).quantize(),
            lower, upper, norm.quantize(), decision(0), decision(1))


def compute():
    rows, limits, forecasts = [], [], {}
    previous = None
    for key in PARAMETERS:
        row, data = profile(key)
        rows.append(row)
        K, D = data[-2:]
        if previous:
            assert previous[0] < K and previous[1] < D
        previous = K, D
        old = None
        for M in (4, 7, 10, 16):
            line = grid(key, M, data)
            limits.append(line)
            width = line[7]-line[6]
            if old is not None:
                forecasts["width", key, M] = width < old
            old = width
            forecasts["bias", key, M] = line[5] < row[3] if key <= 16 else line[5] > row[3]
            for column, boundary in ((9, 8), (10, 6)):
                if key > boundary:
                    forecasts["collision", key, M, column] = line[column] == -1
                elif line[2] >= 400:
                    forecasts["success", key, M, column] = line[column] == 1
    forecasts["first"] = next((r[0] for r in rows if r[4] < REPORT), None) == 10
    forecasts["dim"] = 0 < rows[-1][5] < REPORT//10**6
    assert len(rows) == 16 and len(limits) == 64
    return rows, limits, [key for key, ok in forecasts.items() if not ok]


def save(name, columns, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as table:
        writer = csv.writer(table, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)
    print("433", name, len(rows))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    profiles, limits, misses = compute()
    save("profiles.csv", "y8 x20 K12 D12 speed12 min12 max12", profiles)
    save("limits.csv", "y8 M J bright12 dim12 bias12 lower12 upper12 norm12 exact noisy", limits)
    print("Forecast misses", misses)
