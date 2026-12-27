"""Mean constraint, response, and leading-profile certificates for study 467."""

import csv
from fractions import Fraction as Q
from math import ceil, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
GRID = 1 << 256
TAIL = Q(1, 10**18)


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

    def sqrt(self):
        return Box(isqrt(self.lo*GRID), isqrt(self.hi*GRID)+1)

    def inside(self, a, b):
        return Q(a)*GRID < self.lo <= self.hi < Q(b)*GRID

    def magnitude(self):
        assert self.lo > 0 or self.hi < 0
        return self if self.lo > 0 else -self

    def display(self, places=8, up=False):
        if up:
            return -(-self).display(places)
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
    series = [Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(69)]
    return box(sum(series[:-1]), sum(series))


def decay(t):
    assert t.inside(0, 3)
    total = term = box(1)
    for j in range(1, 90):
        term = term*(-t)/(2*j)
        old, total = total, total+term
    return Box(total.lo, old.hi)


def setup():
    pi = 16*atan(5)-4*atan(239)
    root = box(5).sqrt()
    R = Q(5, 2)
    alpha = (3-root)/2
    lam = 2*alpha
    angle = pi*alpha
    assert (angle-angle*angle*angle/6).lo > Q(".9")*GRID
    time = R*angle
    A = decay(time)
    B = 1+5*(1-A)/16
    c = -1+17*time/32-3*(1-A)/4
    f = pi/(R*root)
    H = B*(1-lam*lam)
    assert H.inside(".51", ".53")
    assert A.inside(".222", ".224") and B.inside("1.242", "1.244")
    assert c.inside(0, Q(1, 64)) and f.inside(".56", ".566")
    assert (box(10)/pi-Q(".45")).lo > Q("2.28")*GRID
    assert Q(".53")+4*Q(".45")**2 < Q("2.22")**2
    # cosh and sinh at .1 by a geometric majorant after the first terms.
    assert 1+Q(1, 200)/(1-Q(1, 100)) < Q("1.01")
    assert Q(1, 10)/(1-Q(1, 100)) < Q(".102")
    assert Q(".45")+5*Q("1.01") == Q("5.5")
    assert Q(".51")-Q(".51")**2 > Q(".24")
    assert Q(".53")+Q("5.5")**2 < 36
    assert (Q("5.5")*Q("1.01"))**2 < 13**2*Q(".24")
    assert Q(26)/(Q("1.1")**512-1) < TAIL
    assert 1+Q(1, 10)+Q(1, 200)/(1-Q(1, 10)) < Q("1.11")
    assert 24*Q("1.11")*(100+120*10**6/R**4) < 84000000
    assert Q(5)/Q(".9") < 84000000
    h = Q(".023")
    assert h+7*h**2+6*h**3+h**4 < Q(1, 4)
    assert Q(".53")+Q("5.45")**2 < Q("5.9")**2
    assert 2*6**4//3 == 864 and 2*12+2*Q("1.244") < 136
    return pi, alpha, lam, c, f, H


def grid():
    # Keep cosines on [0, pi]. The interior values occur twice.
    points = [box(1), box(-1)]
    for _ in range(8):
        top = [box(1)]+[((1+x)/2).sqrt() for x in points[1:-1]]
        points = top+[box(0)]+[-x for x in reversed(top)]
    assert len(points) == 257
    return [(x, 1 if i in (0, 256) else 2) for i, x in enumerate(points)]


def evaluate(points, H, b, t, all_three):
    mass = slope = reciprocal = box(0)
    for x, copies in points:
        q = b+t*x
        height = (H+q*q).sqrt()
        mass += copies*height
        if all_three:
            inv = box(copies)/height
            reciprocal += inv
            slope += inv*q*x
    error = box(-TAIL, TAIL)
    results = (mass, slope, reciprocal) if all_three else (mass,)
    return [v/512+error for v in results]


def tune(points, H, b, target):
    lo, hi = Q(0), Q(5)
    for _ in range(46):
        mid = (lo+hi)/2
        value = evaluate(points, H, b, box(mid), False)[0]-target
        if value.hi < 0:
            lo = mid
        else:
            assert value.lo > 0
            hi = mid
    return box(lo, hi)


def study():
    pi, alpha, lam0, c, f, H = setup()
    points = grid()
    tests, controls, misses, roots = [], [], [], []
    for sign in (-1, 1):
        target = (4*sign*f-c).magnitude()
        b = lam0*(sign*f-c)
        assert target.inside("2.22", "2.28") and b.magnitude().inside(".40", ".45")
        for i in range(1, 7):
            t = tune(points, H, b, target) if i == 6 else box(i)
            mass, slope, inv = evaluate(points, H, b, t, True)
            assert slope.lo > 0
            response = -inv/(2*slope)
            defect = mass-target
            if i == 6:
                assert defect.lo <= 0 <= defect.hi
                defect = box(0)
                roots.append(t)
                if not (t.inside(3, "3.6") and slope.inside(".5", ".64")
                        and response.inside(-1, "-.2")):
                    misses.append(("root", sign))
            else:
                assert defect.lo > 0 or defect.hi < 0
                if (defect.hi < 0) != (i <= 3):
                    misses.append(("defect", sign, i))
            tests.append([sign, i, t.display(), defect.display(), slope.display(),
                          response.display()])
    if not (roots[0]-roots[1]).inside(".02", ".05"):
        misses.append("root separation")

    fib = [0, 1]
    while len(fib) <= 57:
        fib.append(sum(fib[-2:]))
    R = Q(5, 2)
    for j in range(50, 58):
        sign = (-1)**j
        n, m = 2*fib[j-2], fib[j]
        assert 10**6 < fib[j-1] < n < m
        k, K = n/R, m/R
        lam = k/K
        assert (k**2*(lam-lam0)).inside(-1, 1)
        rn = pi*(n*alpha-2*fib[j-4])
        rm = pi*(m*alpha-fib[j-2])
        da = k**2*(k*rn-c-(4*sign*f-c))
        db = k**2*(k*rm-lam*c-lam0*(sign*f-c))
        assert da.inside(-1, 1) and db.inside(-1, 1)
        bounds = ("-.0565", "-.055") if sign < 0 else ("-.055", "-.053")
        size = 84000000/k
        gap = (R/lam)**2*((81001*(1+lam**3)+144)/k+1000/k**2)
        if not (da.inside("-.29", "-.28") and db.inside(*bounds)
                and size < Q(".023") and gap < Q(".001")):
            misses.append(("finite", j))
        controls.append([j, n, m, da.display(12), db.display(12),
                         ceil(size*10**12), ceil(gap*10**12)])
    assert len(tests) == 12 and len(controls) == 8
    print("467 leading roots in hundred-millionths", [t.display() for t in roots])
    print("467 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = study()
    save("tests.csv", "sign i t defect slope response", tests)
    save("controls.csv", "j n m da db size gap", controls)
