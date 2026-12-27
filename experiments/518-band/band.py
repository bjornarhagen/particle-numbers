"""518. Certify a full interval of real marker angles using power moments."""
import csv
from fractions import Fraction as Q
from math import factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIT = 10**6
GUARD = Q(1, 10**30)


def atan(d):
    return sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(40))


PI = Q(floor(10**48*(16*atan(5)-4*atan(239))), 10**48)


class Interval:
    def __init__(self, low, high=None):
        self.l = Q(low)
        self.r = Q(low if high is None else high)
        assert self.l <= self.r

    def __neg__(self):
        return Interval(-self.r, -self.l)

    def __add__(self, other):
        y = interval(other)
        return Interval(self.l+y.l, self.r+y.r)

    __radd__ = __add__

    def __sub__(self, other):
        return self+-interval(other)

    def __rsub__(self, other):
        return other+-self

    def __mul__(self, other):
        y = interval(other)
        edges = [a*b for a in (self.l, self.r) for b in (y.l, y.r)]
        return Interval(min(edges), max(edges))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = interval(other)
        assert y.l > 0
        return self*Interval(1/y.r, 1/y.l)


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def profile(i):
    l, r = Q(i, 20000), Q(i+1, 20000)
    x = Interval(l, r)
    U = Interval(1-r*r/6, 1-l*l/6+r**4/120)
    w = Interval(1-r*r/2, 1-l*l/2+r**4/24)
    u = x*U
    beta = Interval(PI-GUARD, PI+GUARD)/2-x
    # Cosine powers on [0,beta], integrated by parts.
    moments = [beta, w, (u*w+beta)/2]
    moments.append((u*u*w+2*w)/3)
    moments.append((u*u*u*w+3*moments[2])/4)
    d, f, g = [moments[j+2]-2*u*moments[j+1]+u*u*moments[j]
               for j in range(3)]
    p = Q(".5")+u*u
    mean = Q("3.75")+5*u*u-x*U*U/2
    phase = Q(".4")+3*U*w/4-x*U*U*beta/2+10*g
    det = p*f+d*u
    A = (mean*f+u*phase)/det
    B = (p*phase-mean*d)/det
    end = max((s*U+x*U*U/2+(1+s*u)*(1+s*u)*(A-s*B-10)).r
              for s in (-1, 1))
    # Allow independent interval evaluation with different rounding.
    low, high = lambda z: floor(UNIT*z), lambda z: -floor(-UNIT*z)
    data = [low(det.l)-10, low(A.l)-200, high(A.r)+200,
            low(B.l)-200, high(B.r)+200, high(end)+1000]
    assert data[0] > 330000 and data[-1] < 0
    assert 7490000 <= data[1] <= data[2] <= 7530000
    assert 1700000 <= data[3] <= data[4] <= 1770000
    return [i*5, (i+1)*5, *data]


def derivatives():
    # Harmonic coefficients after subtracting -.25 cos(2 theta).
    x = Q(".00755")
    A = Interval("7.49", "7.53")
    B = Interval("1.70", "1.77")
    u = Interval(0, x)
    U = Interval(1-x*x/6, 1)
    assert Q(".5")-x*(10+B.r) > Q(".41")
    assert 2*Q(".41") > (1+x)*x*(B.r+20)
    h1 = U+(2*A-15)*u-B*(Q(".75")+u*u)
    h2 = (10-A+2*u*B+10*u*u)/2
    h3 = -B/4-5*u
    assert 0 < h2.l <= h2.r < 2
    h = {1: max(-h1.l, h1.r), 3: max(-h3.l, h3.r), 4: Q(5, 4)}
    for j, bound in enumerate((16, 21, 31, 46)):
        assert x*sum(v*Q(2*i, 5)**j for i, v in h.items()) < Q(bound, 1000)
    assert x*sum(v*Q(abs(16-4*i*i), 25) for i, v in h.items()) < Q(".025")
    # Recheck 517's four derivative limits.
    for i in range(50):
        z = Q(i+1, 50)
        w = Q(1+isqrt(10**8*(2500-i*i)), 50*10**4)
        p = min(Q(".25"), z/4+Q(".016"))
        s = w/5+Q(".021")
        a = Q(".16")*z+Q(".031")
        b = Q(".128")*w+Q(".046")
        assert p**4+s*s < Q(1, 16)
        assert 9*p*p*s*s+(a+p**3)**2 < Q(1, 16)
        real = max(p**4+4*p*a, 3*s*s+p/10)
        assert real**2+(b+6*p*p*s)**2 < Q(1, 16)


def cut(x):
    v = floor((x-GUARD)*10**12)
    assert v == floor((x+GUARD)*10**12)
    return v


def controls(i):
    dt = Q(i, UNIT)
    quarter = 5*PI/4
    t = quarter+dt
    assert Q("3.895") < t < Q("3.948")
    lam = Q("1.2772585")

    def margin(y):
        cap = (2*quarter-y-Q("2.68")+Q("1.5394029")+Q(".1366614"))/4
        return y/5+lam/20-cap-Q(".110005")

    val = min(margin(t), margin(quarter-dt))
    assert val == Q(".20484185")-quarter/20-Q(".45")*abs(dt)
    assert 2**61*10**40 < factorial(61)
    decay = sum((-t/2)**j/factorial(j) for j in range(61))
    lim = decay*PI*Q(15, 64)
    return (i, cut(val-Q(".000002")), cut(val), cut(lim), -cut(-lim))


def constants():
    k = 4*10**6
    assert (3*PI/2+Q(".982"))/(1-Q(".25")/k) < Q("5.71")
    assert (PI/2-Q(".982"))/(1+Q(".25")/k) > Q(".58")
    assert Q("3.948")+Q("7.4")/k < 4
    assert (PI/2+PI/(10**7+1))/(1-Q(".25")/k) < Q("1.58")
    assert PI*Q(".075")*Q(".4") < 1
    assert (Q("1.6")+Q(".64")/k)*(3*PI/80+Q(7601, k)) < 99
    assert 1+Q(".118")+Q(7700, k) < Q("1.125")
    assert Q(".118")+Q(7700, k)+Q(7487, k) < Q(".125")


def write(name, labels, data):
    with (HERE/name).open("w", newline="") as out:
        stream = csv.writer(out, lineterminator="\n")
        stream.writerow(labels.split())
        stream.writerows(data)
    print(name, len(data), "rows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    constants()
    tests = [profile(i) for i in range(151)]
    derivatives()
    shifts = (1000, 10000, 18750, 18865, 18870, 18875)
    data = [controls(s) for s in sorted([0, *shifts, *(-j for j in shifts)])]
    write("tests.csv", "left right det A_lo A_hi B_lo B_hi endpoint", tests)
    write("controls.csv", "shift finite eventual formula_lo formula_hi", data)
