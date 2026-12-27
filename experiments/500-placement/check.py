"""500. Independently enclose the peak centers, heights and reader decisions."""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import factorial
from pathlib import Path


U = 1 << 340


class I:
    """Closed interval with binary endpoints."""
    def __init__(self, lo, hi):
        assert isinstance(lo, int) and isinstance(hi, int) and lo <= hi
        self.lo, self.hi = lo, hi

    def __add__(self, other):
        y = val(other)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-val(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, int):
            return I(min(other*self.lo, other*self.hi), max(other*self.lo, other*self.hi))
        y = val(other)
        c = self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi
        return I(min(c)//U, -((-max(c))//U))

    __rmul__ = __mul__

    def __truediv__(self, other):
        if isinstance(other, int):
            assert other > 0
            return I(self.lo//other, -((-self.hi)//other))
        y = val(other)
        assert y.lo > 0
        return self*I(U*U//y.hi, -((-U*U)//y.lo))

    def __abs__(self):
        if self.hi < 0:
            return -self
        return I(max(self.lo, 0), max(self.hi, -self.lo))

    def floor(self, scale=1):
        a = self.lo*scale//U
        assert a == self.hi*scale//U, "inconclusive floor"
        return a

    def nearest(self):
        return (self+val(1)/2).floor()

    def inside(self, a, b):
        return a*U < 1000*self.lo and 1000*self.hi < b*U


def val(x):
    if isinstance(x, I):
        return x
    assert isinstance(x, int)
    return I(U*x, U*x)


def arctan(d):
    a = sum(Fraction((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(200))
    b = a+Fraction(1, 401*d**401)
    return I((a*U)//1, -((-b*U)//1))


def golden():
    a, b = 0, U
    while b-a > 1:
        x = (a+b)//2
        if x*(U+x) < U*U:
            a = x
        else:
            b = x
    return I(a, b)


def trig(x):
    assert abs(x).hi < 4*U and 2**111*U < factorial(111)
    # Evaluate both series at half the angle, then double.
    t = x/2
    sq, a, b = t*t, val(1), val(1)
    for j in range(110, 0, -2):
        a, b = 1-sq*a/(j*(j+1)), 1-sq*b/(j*(j-1))
    s, c = t*a+I(-1, 1), b+I(-1, 1)
    return 2*s*c, c*c-s*s


def brightness(t):
    assert abs(t).hi < 4*U and 8*2**111*U < factorial(111)
    ans = val(1)
    for j in range(110, 0, -1):
        ans = 1+t*ans/(2*j)
    return val(1)/(ans+I(-1, 1))


def correction(t, e):
    return (50+22*(1-e))/32-17*t/64


def fibonacci(i):
    if i == 0:
        return 0, 1
    a, b = fibonacci(i//2)
    c, d = a*(2*b-a), a*a+b*b
    return (d, c+d) if i % 2 else (c, d)


R = val(5)/2
PI = 4*(arctan(2)+arctan(3))
G = golden()
BETA = PI*(1-G)
T = R*BETA
F = brightness(T)
K = correction(T, F)
S, C = trig(BETA)
S2, C2 = 2*S*C, C*C-S*S
S3, C3 = S2*C+C2*S, C2*C-S2*S
A0 = (BETA/2+S3/30)/S
D = (A0*C-C3/10)/R


def constants():
    assert F.inside(222, 224) and K.inside(1290, 1310)
    assert A0.inside(627, 629) and D.inside(126, 128)
    assert (R*S/4).inside(581, 583)
    assert (7*PI*R/96).inside(572, 573) and (PI-2*BETA-7*PI/12).hi < 0
    assert (PI/2-1501*val(1)/1000).lo > 0
    assert (BETA-1168*val(1)/1000).lo > 0
    assert (PI*188*10/(2*157**2)).inside(119, 121)
    assert (PI/2-188*val(1)/10**9).inside(1570, 1571)
    assert (A0+7*val(1)/(4*10**10)/S).inside(627, 629)
    assert (7*C/(100*S*R)).inside(0, 20)
    assert 4*929**3 < 10800*550**2
    assert (val(81020)/(4*10**8)*10).inside(2, 3)
    Q4 = Fraction(1, 4)
    b, c, d = Fraction(15, 100), Fraction(99, 1000), Fraction(86, 1000)
    assert c+3*Q4*b+Q4**3 < Q4
    assert (Q4**4+4*Q4*c+3*b*b)**2+(d+6*Q4**2*b)**2 < Q4**2


@lru_cache(None)
def data(i):
    n, after = fibonacci(i)
    assert n+1 < after
    err = val((-1)**i)
    for _ in range(i):
        err = err*G
    assert (abs(err)*n).inside(447, 450)
    assert ((1-G)*n-err).nearest() == fibonacci(i-2)[0]
    return n, val(n)/R, PI*err


def coefficients(k, s, mode):
    # 1,2 are single-site. 3,4,5 are zero, quarter and half lap.
    sign = 1-2*s
    if mode < 3:
        a, b = (val(625)/1000, val(0)) if mode == 1 else (val(624)/1000, val(1)/2000)
        return (sign*(a*S+b*S2), val(0), sign*(a*C+2*b*C2)/R,
                (sign*a, sign*b, val(0)))
    u = sign*(4-mode)
    a = A0+7*val(1)/(100*k*S)
    return (u*BETA/2, u*val(7)/100, u*D, (u*a, val(0), val(-u)/30))


@lru_cache(None)
def models(i, s, mode):
    """Enclose actual maxima and model predictions in units k²(h/F−1)."""
    n, k, drift = data(i)
    base = k+val(s)/R
    phase, small, rate, terms = coefficients(k, s, mode)
    start = -int(mode == 5 and s == 0)
    out = []
    for j in (start, start+1):
        target = drift+s*BETA-j*PI
        x = target+phase
        assert abs(x).hi*10 < 32*U
        model = K+(4*small+x*(4*k+x-4*rate-4*val(s)/R))/8

        # Start with the full possible center location. Iterate the
        # defining fixed point on intervals, retaining the true center.
        y = I(-4*U, 4*U)/k
        for _ in range(8):
            sn, cs = trig((T-y)/R)
            a, b, c = terms
            delta = sn*(a+2*cs*b+(3-4*sn*sn)*c)
            y = (target+delta)/base
        assert abs(y*k).hi*100 < 321*U
        center = T-y
        fade = brightness(center)
        kap = correction(center, fade)
        peak = fade*(1+(kap+I(-81005*U, 81005*U)/base)/(base*base))
        scaled = (peak/F-1)*k*k
        assert 10000*abs(scaled-model).hi < 3*U
        out.append((model, scaled))
    return out


def common(i, b):
    _, k, drift = data(i)
    pair = []
    for j in range(2):
        x = drift+BETA/2-j*PI
        pair.append(x*(k/2+x/8-val(1)/10)+K+(1-2*j)*b*val(1)/500)
    return pair


def check_peaks(i, b, s, mode):
    n, k, _ = data(i)
    predictions = models(i, s, mode)
    pair = common(i, b)
    if mode != 3:
        bias = val(b)/500 if mode < 3 else val(0)
        pair = [predictions[0][0]+bias, predictions[1][0]-bias]
    assert pair[0].lo > 0 and pair[1].hi < 0
    costs = []
    scale = F*((n+s)**2)/(k*k)
    for reported, (model, actual) in zip(pair, predictions):
        assert (scale*abs(reported-actual)).hi*10 < U
        costs.append(scale*(abs(reported-model)+val(3)/10000))
    cost = I(max(x.lo for x in costs), max(x.hi for x in costs))
    assert cost.hi*10 < U
    return pair, cost


def observe(k, pair):
    high, low = (x*(1-x/(2*k*k)) for x in pair)
    diff = high-low
    return R*PI*k*k/(2*diff), high/diff-diff/(2*k*k)


def recover(k, left, right):
    spacing, g = observe(k, left)
    p = 0
    if right is not None:
        f = observe(k, right)[1]
        p = (g-f).nearest()
        g = (g+f-p)/2  # aligns to the second camera, same modulo one
    radius = R*371/1000
    lo = max(10**7, -(radius-spacing).floor())
    hi = (radius+spacing).floor()
    distances, hits = {}, []
    for candidate in range(lo, hi+1):
        phase = PI*g-candidate*BETA
        residue = abs(phase-PI*(phase/PI).nearest())
        distances[candidate] = residue
        assert residue.lo*1000 > 584*U or residue.hi*1000 < 584*U
        if residue.hi*1000 < 584*U:
            hits.append(candidate)
    return lo, hi, p, distances, hits[0] if len(hits) == 1 else -1


def verify(filename, columns, rows):
    with Path(__file__).resolve().with_name(filename).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == columns.split()
        for line, row in enumerate(rows, 2):
            got = next(table)
            assert got == list(map(str, row)), (filename, line, got, row)
        assert next(table, None) is None


def audit():
    tests, controls, misses = [], [], []
    for i in (45, 46, 50, 60, 70):
        n, k, _ = data(i)
        for b in (-1, 1):
            h, l = common(i, b)
            spacing = observe(k, (h, l))[0]
            prices = [check_peaks(i, b, s, 3)[1] for s in range(2)]
            shown = [(F*(1+x/(k*k))).floor(10**42) for x in (h, l)]
            controls.append([i, b, n, *shown, (spacing-n).floor(10**9),
                             spacing.nearest(), *(x.floor(10**9) for x in prices)])
            segment = 493 if b > 0 else 506
            if not ((spacing-n).inside(segment, segment+1) and
                    spacing.nearest() == n+int(b == -1) and
                    all(x.inside(73, 90) for x in prices)):
                misses.append(("cost", i, b))
            for s in range(2):
                for a in range(1, 5):
                    left = check_peaks(i, b, s, min(a, 3))[0]
                    right = check_peaks(i, b, s, a+1)[0] if a > 2 else None
                    lo, hi, p, vals, ans = recover(k, left, right)
                    good, bad = vals.get(n+s), vals.get(n+1-s)
                    j = -int(s == 0 and a == 4)
                    tests.append([i, b, s, a, n+s, 0, j, p, lo, hi,
                                  good.floor(10**9) if good is not None else -1,
                                  bad.floor(10**9) if bad is not None else -1, ans])
                    limits = [(581, 583, 616, 620), (299, 301, 899, 901),
                              (-1, 1, 1199, 1201)][max(0, a-2)]
                    if not (lo == n and hi == n+1 and p == j and ans == n+s and
                            good.inside(*limits[:2]) and bad.inside(*limits[2:])):
                        misses.append(("read", i, b, s, a))
    verify("tests.csv", "i b s a ntrue j1 j2 p first last distance other answer", tests)
    verify("controls.csv", "i b n h l spacing rounded cost0 cost1", controls)
    return tests, controls, misses


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    opts = parser.parse_args()
    constants()
    tests, controls, misses = audit()
    if opts.details:
        print("500 correct counts", sum(row[-1] == row[4] for row in tests))
        print("500 different returns", sum(row[6] != row[5] for row in tests))
        print("500 maximum control cost in billionths rounded down",
              max(max(row[-2:]) for row in controls))
    print("500 checked", len(tests), "tests and", len(controls), "controls")
    print("500 missed forecasts", misses)
