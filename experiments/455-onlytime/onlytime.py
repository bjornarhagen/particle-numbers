"""Direct formulas for the two trigger times and their limiting brightness gaps."""

from csv import writer
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
S = 2**160


class Range:
    """Rational endpoints, always rounded outwards."""
    def __init__(self, lo, hi=None):
        hi = lo if hi is None else hi
        assert lo <= hi
        self.lo = F(floor(lo*S), S)
        self.hi = F(ceil(hi*S), S)

    def __add__(self, y):
        y = bound(y)
        return Range(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Range(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = bound(y)
        v = [x*z for x in (self.lo, self.hi) for z in (y.lo, y.hi)]
        return Range(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = bound(y)
        assert y.lo > 0
        return self*Range(1/y.hi, 1/y.lo)

    def __abs__(self):
        if self.lo >= 0:
            return self
        if self.hi <= 0:
            return -self
        return Range(0, max(self.hi, -self.lo))

    def power(self, n):
        assert self.lo >= 0
        return Range(self.lo**n, self.hi**n)

    def positive(self):
        assert self.lo > 0 or self.hi < 0
        return int(self.lo > 0)

    def display(self):
        lo, hi = floor(10**9*self.lo), floor(10**9*self.hi)
        assert lo == hi
        return lo


def bound(x):
    return x if isinstance(x, Range) else Range(x)


def lesser(a, b):
    return Range(min(a.lo, b.lo), min(a.hi, b.hi))


def atan(q):
    terms = [F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(49)]
    return Range(sum(terms[:-1]), sum(terms))


def decay(t):
    assert 0 < t.lo < t.hi < 5
    term = partial = Range(1)
    for j in range(1, 78):
        term = term*(-t)/(2*j)
        prev = partial
        partial += term
    return Range(partial.lo, prev.hi)


def speed_bounds(d, G, f, E, clock):
    K = E*F(25, 4)

    def u(x):
        return (G-(d+x)*(d+x))/(2*(d+x))

    def margin(b):
        c, P = abs(b+d), b*b+G
        assert c.hi < 4*f.lo
        return K*lesser(P-(c+f)*(c+f), (4*f-c)*(4*f-c)-P)

    assert d.lo > f.hi and d.hi < 4*f.lo < 3
    slow, fast = F(1, 4)-u(f), F(1, 4)-u(4*f)
    assert slow.hi < fast.lo
    assert (u(f)+d).lo > 0 and (u(f)+d).hi < 3*f.lo/2
    assert (u(4*f)+d).hi < 0 and (u(4*f)+d).lo > -3*f.lo/2
    condition = 17*f*f - 2*(d*d+G)
    if clock == 0:
        assert condition.lo > 0
        optimum = (2*G-(d-f)*(d-f)-(d+4*f)*(d+4*f))/(2*(2*d+3*f))
    else:
        assert condition.hi < 0
        optimum = -d
        assert ((abs(d-1)+f)*(abs(d-1)+f)-(1+G)).lo > 0
    speed = F(1, 4)-optimum
    assert slow.hi < speed.lo < speed.hi < fast.lo
    return [slow, fast, speed, margin(optimum), margin(-1)], margin


def finite(clock, b, d, G, f, E, pi, beta):
    """Enclose the four actual gaps from the uniform estimates of the plan."""
    c, P = d+b, G+b*b
    K = F(25, 4)*E
    results = []
    for m in (1, 2):
        for j, fj in [(40, 102334155), (41, 165580141)]:
            k = F(2*m*fj, 5)
            assert k >= 100 and abs(b) <= 3
            sign = (-1)**(j+clock)
            x = m*pi*beta.power(j)
            assert x.hi < 1
            sine = sign*Range((x-x.power(3)/6).lo, x.hi)
            cosine = Range((1-x.power(2)/2).lo, 1)
            speed = c*cosine-k*sine+Range(-64/k, 64/k)
            actual = K*(P + Range(-30/k, 30/k) - speed*speed)*Range(1, 1+2/k**2)
            limit = K*(P - (c-sign*m*m*f)*(c-sign*m*m*f))
            results.append((actual.positive(), abs(actual-limit).hi))
    return results


def generate():
    assert F(17, 16)*F(1001, 1000)*F(25, 2)+15 < F(57, 2)
    assert 2*F(17, 16)*F(57, 2)+2 < 64
    assert F(1001, 1000)**3*F(57, 2)+1 < 30
    root_floor = isqrt(5*S*S)
    root = Range(F(root_floor, S), F(root_floor+1, S))
    pi = 16*atan(5)-4*atan(239)
    assert (17*pi*F(5, 64)-F(3, 4)).lo > 3
    beta = (root-1)/2
    f = pi/(F(5, 2)*root)
    tests, controls = [], []
    missed = []
    summary = []
    for clock, angle in enumerate([1-beta, beta]):
        t = F(5, 2)*pi*angle
        E = decay(t)
        G = 5*(1-E)/16
        d = 17*t/32-3*(1-E)/4
        values, margin = speed_bounds(d, G, f, E, clock)
        slow, fast, best, peak, old = values
        summary.append(values)
        tests.append([clock]+[x.display() for x in [t, d, G, f, *values]])
        if not (F(163+50*clock, 100) < best.lo <= best.hi < F(166+50*clock, 100)):
            missed.append(("best speed", clock))
        scores = []
        for j in range(25):
            b = F(2-j, 8)
            score = margin(b)
            scores.append(score)
            calls = finite(clock, b, d, G, f, E, pi, beta)
            answer = [x for x, _ in calls]
            ok = score.positive()
            controls.append([clock, j, score.display(), ok, *answer])
            if ok != (8+4*clock <= j <= 14+4*clock):
                missed.append(("pass", clock, j))
            if ok != (answer == [1, 1, 0, 0]):
                missed.append(("four", clock, j))
            if max(gap for _, gap in calls) >= F(3, 100000):
                missed.append(("finite error", clock, j))
        winner = max(range(25), key=lambda i: scores[i].lo)
        assert all(s.hi < scores[winner].lo for i, s in enumerate(scores) if i != winner)
        if winner != 13+4*clock:
            missed.append(("grid", clock, winner))
    a, b = summary
    assert a[0].hi < b[1].lo and b[0].hi < a[1].lo
    factor = a[3]/b[3]
    if not (factor.lo > F(5, 2) and factor.hi < 3):
        missed.append("ratio")
    if a[3].lo <= F(13, 10)*a[4].hi:
        missed.append("gain")
    print("455 bounds", tests)
    print("455 missed predictions", missed)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as output:
        table = writer(output, lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = generate()
    save("tests.csv", "clock t d G f slow fast best margin old", tests)
    save("controls.csv", "clock j margin passes f40 f41 d40 d41", controls)
