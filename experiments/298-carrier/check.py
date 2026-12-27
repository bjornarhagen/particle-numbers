"""298. Differentiate the spatial field twice with the launch operator."""
import argparse
import csv
from fractions import Fraction as F
from functools import cache
from math import comb
from pathlib import Path

BASE = Path(__file__).resolve().parent


def table(name, columns):
    with (BASE/name).open(newline="") as handle:
        it = csv.reader(handle)
        assert next(it) == columns.split()
        return [tuple(map(F, row)) for row in it]


@cache
def moment(k, h):
    """Integral of x^k (1−x²)^h on [−1,1] by parts."""
    if k%2:
        return F(0)
    result = F(2, k+1)
    for j in range(1, h+1):
        result *= F(2*j, k+2*j+1)
    return result


@cache
def radial(a, b, h):
    assert a >= 0
    return sum(comb(a, j)*3**(a-j)*moment(j+b, h) for j in range(a+1))


class Field(dict):
    """Sparse powers of ρ, x=ρ−3, y=z−2, 1−x², 1−y² in the upper tube."""

    def __add__(self, other):
        out = Field(self)
        for key, value in other.items():
            out[key] = out.get(key, 0)+value
        return out

    def __mul__(self, other):
        if not isinstance(other, Field):
            return Field({k: v*other for k, v in self.items()})
        result = Field()
        for x, a in self.items():
            for y, b in other.items():
                key = tuple(i+j for i, j in zip(x, y))
                result[key] = result.get(key, 0)+a*b
        return result

    __rmul__ = __mul__

    def diff(self, horizontal):
        out = Field()
        x = 1 if horizontal else 2
        for powers, v in self.items():
            for index in ((0, x, x+2) if horizontal else (x, x+2)):
                if powers[index]:
                    term = list(powers)
                    term[index] -= 1
                    c = v*powers[index]
                    if index == x+2:
                        term[x] += 1
                        c *= -2
                    key = tuple(term)
                    out[key] = out.get(key, 0)+c
        return out

    def center(self):
        return sum(v*F(3)**a for (a,b,c,_,_),v in self.items() if not b and not c)

    def integral(self):
        return sum(v*radial(a+1, b, h)*moment(c, k) for (a,b,c,h,k),v in self.items())


omega = F(3, 4)
unit = Field({(0, 0, 0, 0, 0): F(1)})
inv = Field({(-1, 0, 0, 0, 0): F(1)})
a = Field({(4, 0, 0, 8, 8): F(1, 324)})
ar, az = a.diff(True), a.diff(False)
i0 = a*a
p0 = -1*unit + (-16)*i0
scale = i0.integral()
c = (ar*ar*inv*inv).integral()


def real_action(field, s):
    dr = field.diff(True)
    return (dr.diff(True)+dr*inv+field.diff(False).diff(False)
            + (p0+(-s)*inv*inv)*field)


@cache
def measures(s, p_squared):
    w = real_action(a, s)
    t = 2*inv*ar  # imaginary part of Lv divided by p
    w2 = real_action(w, s)+(-2*p_squared)*inv*t.diff(True)
    i2 = 2*omega**2*i0+2*a*w
    p2 = F(81, 2)*i0+(-16)*i2
    i4 = 2*a*(w2+p2*a)+8*omega**2*a*w+6*(w*w+p_squared*t*t)
    e2 = (ar*ar+az*az+s*inv*inv*i0+(1+omega**2)*i0+8*i0*i0)
    return (e2.integral()/(2*scale), i2.integral()/scale,
            i4.integral()/scale, i2.center()/i0.center())


def check(details):
    clouds = table("clouds.csv", "n p H_scaled E_H H2_H H4_H q1_I I2_I I3_I current")
    controls = table("controls.csv", "n p other_n other_p delta2 delta4")
    comparisons = [(3,4), (5,12), (7,24), (13,15), (19,49), (0,5)]
    cases = set()
    for x, y in comparisons + [(3,0), (4,0)]:
        for u in (x, -x):
            for v in (y, -y):
                cases.add((u, v))
                if y:
                    cases.add((v, u))
    assert len(cases) == len(clouds) == 48
    assert c > 0 and scale > 0
    assert a.center() == F(1, 4)
    slope = 2*(i0*inv*inv).integral()/scale
    rate = (inv*i0.diff(True)).center()/i0.center()
    assert rate == F(8, 9)
    saved = {}
    for n, p, h, energy, h2, h4, q1, i2, i3, current in clouds:
        cases.remove((n, p))
        s = n*n+p*p
        assert h == scale
        assert (energy, h2, h4, i2) == measures(s, p*p), (n, p)
        assert q1 == rate*p and i3 == 4*omega*q1 == F(8, 3)*p
        assert current == n
        sx = (measures(0,0)[1]-h2)/slope
        px2 = (h4-measures(sx, 0)[2])*scale/(32*c)
        assert sx-px2 == n*n
        local = (measures(0,0)[3]-i2)*F(9,2)
        assert local-(i3*F(3,8))**2 == local-(q1/rate)**2 == n*n
        saved[n, p] = (energy, h2, h4, i3)
    assert not cases
    for (n, p), row in saved.items():
        opposite = saved[-n, -p]
        assert row[:3] == saved[-n, p][:3] == opposite[:3]
        assert row[3]+opposite[3] == 0
        assert (3*row[3]+opposite[3])/4 == F(4, 3)*p
        if (p, n) in saved:
            other = saved[p, n]
            assert row[:2] == other[:2]
            assert row[2]-other[2] == 32*(p*p-n*n)*c/scale
    expected = {(x, y, y, x) for x, y in comparisons}
    expected.update({(3, 0, 4, 0), (3, 4, 4, 0)})
    for n, p, m, q, delta2, delta4 in controls:
        expected.remove((n, p, m, q))
        left, right = saved[n, p], saved[m, q]
        assert (delta2, delta4) == (left[1]-right[1], left[2]-right[2])
        if q == n:
            assert delta2 == 0 and delta4 > 0
        else:
            assert (delta2 > 0 if p == 0 else delta2 < 0)
        if details:
            print((int(n),int(p)), (int(m),int(q)), "differences per H",
                  float(delta2), float(delta4))
    assert not expected
    if details:
        print("H/(4π)", float(scale), "C/H", float(c/scale))
    print("298 verified", len(clouds), "launches and", len(controls), "comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
