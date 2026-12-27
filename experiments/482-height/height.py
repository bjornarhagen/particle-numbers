"""Height of the first return. Evaluate the closed peak formula with enclosures."""

import csv
from fractions import Fraction as Q
from math import ceil, floor
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 300
R = Q(5, 2)
COUNTS = (10**6, 1346269, 102334155, 10**12, 10**18)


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

    def integer(self):
        a, b = [(x+GRID//2)//GRID for x in (self.lo, self.hi)]
        assert a == b
        return a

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


def small_arc(x):
    assert 0 < x < Q(1, 10**5)
    terms = [(-1)**j*x**(2*j+1)/(2*j+1) for j in range(11)]
    return box(sum(terms[:-1]), sum(terms))


def decay(z):
    assert z.inside("-.00001", 0)
    val = term = box(1)
    for j in range(1, 19):
        term = term*z/j
        prev, val = val, val+term
    return Box(prev.lo, val.hi)


def peak(p, A):
    delta = 1/p
    offset = small_arc(delta)+small_arc(delta/4)
    z = delta*(offset/2-A)
    return (1+delta**2)/(1+delta**2/16)*decay(z)


def guards(A, L):
    k = Q(400000)
    u = Q("1.000001")
    assert k/(k-Q(".25")) < u and (k+Q(".4"))/k <= u
    assert (k-Q(".25"))/k > Q(".999999")
    delta, t = Q(1, 399999), Q(".000013")
    assert 5*delta < t and 1+t+2*t*t < Q("1.01")
    assert Q(17, 16)+3*Q(5, 4)**2 < 6
    assert Q(17, 384)+t/128 < Q(".05")
    assert 1+t/8+2*t < Q("1.01") and 6*Q("1.01")+Q(".5") < 7
    assert Q(".05")+Q(1, 24)+Q("3.5") < Q("3.6")
    assert Q("3.6")*Q("2.04")+t/64 < 8
    assert Q(25, 32)+Q(1, 8) < 1 and 2+2*delta+delta**2 < 3
    assert 1000*delta**2+4*delta+2+R*(1+delta)**2 < 6
    assert Q(".002")+6*delta < Q(".003")
    for x, a, b in [(".4", 84, 85), (".6", 67, 69), (".9", 38, 40),
                    ("1.2", 12, 14), ("1.201", 9, 14)]:
        term = val = Q(1)
        for j in range(1, 11):
            term *= -Q(x)**2/(2*j*(2*j-1))
            low, val = val, val+term
        assert 0 < low and a < low**2*100 < val**2*100 < b
    assert A.inside("1.57", "1.571") and L.inside("2.79", "2.8")
    assert Q("1.2")+Q("1.25")*delta < Q("1.201") and 1-t/2 > Q(".99")
    assert 1-Q("1.201")**2/6 > Q(".7")
    assert 2*Q(".99")*Q(".30")*Q(".7") > Q(".4")
    assert 1000+Q("3.75")+Q("11.25")*delta < 1005
    assert (1+Q(1, 64))/6 < Q(".18")
    top = Q("1.571")
    assert top**3/6+5*top/8+Q(".18")*delta+15*top/16+delta < 4
    assert 1005+4 < 1100
    assert top+1100*delta**2 < Q("1.58")
    assert Q(".002")*(Q("1.58")*u)**2 < Q(".008")
    assert 1100*delta+Q(".008")*u**2 < Q(".011")
    low, w = Q("1.57"), Q("2.82")
    assert Q(".011")/low+w*w*delta/(low*(low-w*delta)) < Q(".0072")
    assert R*(Q(".185")+Q(".00125")+Q(".0072")) < Q(".484")
    assert low/u**2-2*Q("2.8")/k > Q("1.55")
    assert Q(".016")*Q("1.55") > 2200/k
    y = 1+delta+delta**2
    assert 2*y*(1+2*delta)+R*y*y < Q("4.51")
    assert Q("4.51")/R+2000/k < Q("1.81")
    assert Q("1.81")*(R*u)**2/2 < 6
    assert 1005*u**3/k+Q(".004") < Q(".008")


def estimate(n, a, b, A, L):
    harmonic, amp = [(1, 0), (2, 26), (2, -26), (3, 10), (3, -10)][a]
    k = n/R
    sites = [1, 1, 1] if harmonic == 3 else [1, Q(-1, 2), Q(-1, 2)]
    raw = []
    for cos in sites:
        d = harmonic*Q(amp, 100)*cos/R
        h = peak(k+d, A)+Q(b, 250)/k**2
        raw.append(R*A/(1-h))
    naive, subtract = sum(raw)/3, R*L/A
    all_sites, first = naive-subtract, raw[0]-subtract
    row = [n, a, b, (all_sites-n).display(), (first-n).display(),
           all_sites.integer(), first.integer(), naive.integer()]
    return row, (all_sites-n).inside("-.308", ".308")


def controls(n, A):
    k = n/R
    bound = 2010*n**2/k**3
    vals = []
    good = True
    for amp, lo, hi in [(24, "-.20", "-.12"), (26, ".12", ".20"), (0, "-3.97", "-3.88")]:
        d = 2*Q(amp, 100)/R
        v = n*n*(peak(k+d, A)-peak(k+1/R-d, A))
        vals.append(v.display())
        good &= (v+box(-bound, bound)).inside(lo, hi)
    bits = 0
    while 2**bits < 20*n*n:
        bits += 1
    if n == 10**6:
        good &= bits == 45
    elif n == 10**18:
        good &= bits > 120
    return [n, *vals, bits], good


def trials():
    A = 8*atan(5)-2*atan(239)
    L = A*A/2+Q(25, 16)
    guards(A, L)
    tests, checks, misses = [], [], []
    for n in COUNTS:
        for a in range(5):
            for b in (-1, 0, 1):
                row, ok = estimate(n, a, b, A, L)
                tests.append(row)
                if not ok or row[-3:] != [n, n+int(a == 1)-int(a == 2), n+4+int(a == 3)]:
                    misses.append(("estimate", n, a, b))
        row, ok = controls(n, A)
        checks.append(row)
        if not ok:
            misses.append(("controls", n))
    assert len(tests) == 75 and len(checks) == 5
    print("482 forecast misses", misses)
    return tests, checks


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = trials()
    save("tests.csv", "n a b shift first call alone naive", tests)
    save("controls.csv", "n left right pure bits", controls)
