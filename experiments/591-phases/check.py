"""Independent sparse rational Picard series and local Gram comparison."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import product
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


class Poly(dict):
    # Ordinary powers s**a t**b, truncated after total degree seven.
    def __add__(self, other):
        result = self.copy()
        for key, x in other.items():
            result[key] = result.get(key, 0)+x
        return Poly((k, v) for k, v in result.items() if v)

    def __sub__(self, other):
        return self+(-1)*other

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly((k, v*other) for k, v in self.items() if v*other)
        result = Poly()
        for (a, b), x in self.items():
            for (i, j), y in other.items():
                if a+b+i+j <= 7:
                    key = a+i, b+j
                    result[key] = result.get(key, 0)+x*y
        return result

    __rmul__ = __mul__

    def derivative(self, a=0, b=0):
        return self.get((a, b), Q(0))*factorial(a)*factorial(b)

    def d(self, axis):
        return Poly(((i-1+axis, j-axis), x*(j if axis else i))
                    for (i, j), x in self.items() if (j if axis else i))

    def integral(self):
        return Poly(((a, b+2), Q(x, (b+1)*(b+2)))
                    for (a, b), x in self.items() if a+b <= 5)


ONE = Poly({(0, 0): Q(1)})


def series(data, g):
    x, y = Poly(), Poly()
    for n in range(8):
        for j in range(2):
            if n+j <= 7:
                r, s = data[n][2*j:2*j+2]
                x[n, j], y[n, j] = Q(r, factorial(n)), Q(s, factorial(n))
    c = Poly(((i, 0), Q(z)) for i, z in enumerate(g))
    initial = x, y, c
    for _ in range(3):
        i = x*x+y*y
        a = c*c
        f = ONE-2*a-16*i
        h = ONE-a-2*i
        x, y, c = [u+(v.d(0).d(0)+force*v).integral()
                   for u, v, force in zip(initial, (x, y, c), (f, f, h), strict=True)]
    return x*x+y*y, c*c


def reduce_output(data, g):
    direct, u = series(data, g)
    # Square root by a finite binomial series, then recover I by
    # geometric inversion. Only total degree five of I is required.
    z = Q(1, g[0]**2)*u-ONE
    c, change = ONE, ONE
    for j in range(1, 8):
        change = Q(3-2*j, 2*j)*(change*z)
        c = c+change
    c = g[0]*c
    assert not c*c-u
    inv = ONE
    for _ in range(5):
        inv = ONE+(ONE-Q(1, g[0])*c)*inv
    i = Q(1, 2)*(ONE-u-Q(1, g[0])*inv*(c.d(1).d(1)-c.d(0).d(0)))
    assert all(a+b > 5 for a, b in i-direct)
    f = ONE-2*u-16*i
    d = Q(1, 2)*(i.d(1).d(1)-i.d(0).d(0))-f*i
    r = d.d(1).d(1)-f*(i.d(1).d(1)+i.d(0).d(0))
    r = r+f.d(0)*i.d(0)-f.d(1)*i.d(1)
    return i, f, d, r


def dot(x, y):
    return sum(u*v for u, v in zip(x, y, strict=True))


def recover(data):
    i, a, d, r = reduce_output(data, [1])
    _, b, _, u = reduce_output(data, [2])
    _, c, _, z = reduce_output(data, [2, 1, 1])
    # Contrast the tilted probe directly with the one of equal height.
    assert not (c-b).derivative() and not (c-b).derivative(0, 1)
    qq = (u-r).derivative() / (-4*(b-a).derivative())
    qp = ((z-u).derivative(0, 1)-i.derivative(0, 1)*(c-b).derivative(2))
    qp = (qp/(c-b).derivative(1)+2*i.derivative(1, 1))/8
    pp = d.derivative()+qq
    if all(x[0] == x[1] == 0 for x in data):
        extra = Q(1, 4)*i.derivative(2, 2)-Q(1, 8)*i.derivative(0, 4)+a.derivative()*pp
        assert extra == dot(data[1][2:], data[1][2:])
    return (i.derivative(), Q(1, 2)*i.derivative(1), Q(1, 2)*i.derivative(0, 1),
            qq, qp, pp)


def example(n):
    values = []
    for j in range(32):
        b = j+1
        z = (pow(n+2, 1+b % 5, 11)+3*b*n+5*b*b+j % 4) % 11-5
        if j % 4 < 2 and (n < 8 or (n < 16 and j < 2)):
            z = 0
        values.append(z)
    return [values[i:i+4] for i in range(0, 32, 4)]


def plane(k, w, g, j):
    data = []
    for n in range(8):
        a, b = [(1, 0), (0, 1), (-1, 0), (0, -1)][n % 4]
        x, y = a*k**n, b*k**n
        data.append([x, y, -w*y, w*x])
    return series(data, [g, j])


def read(file, header, count):
    with (HERE/file).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split()
        data = [tuple(map(int, r)) for r in rows]
    assert len(data) == count
    return data


def verify(details):
    tests = read("tests.csv", "n v1 v2 q1 q2 p1 p2 vv vq vp qq qp pp", 96)
    for n, row in enumerate(tests):
        data = example(n)
        v, q, p = data[0][:2], data[1][:2], data[0][2:]
        values = dot(v, v), dot(v, q), dot(v, p), dot(q, q), dot(q, p), dot(p, p)
        assert row == (n, *v, *q, *p, *values) and recover(data) == values
    controls = read("controls.csv", "k omega g j carrier5 receiver7", 54)
    keys = product((1, 2, 3), (1, 2, 3), (1, 2), (-1, 0, 1))
    for row, (k, w, g, j) in zip(controls, keys, strict=True):
        a, b = plane(k, w, g, j)
        c, d = plane(k, -w, g, j)
        assert all(t >= 5 for s, t in a-c) and all(t >= 7 for s, t in b-d)
        assert row == (k, w, g, j, (a-c).derivative(0, 5), (b-d).derivative(0, 7))
        assert row[-2:] == (-128*g*j*w*k, 512*g**3*j*w*k)
    if details:
        print("Nonzero receiver contrasts", sum(row[-1] != 0 for row in controls))
        print("Zero initial carrier position", sum(r[1:3] == (0, 0) for r in tests))
    print("591 verified 96 local Gram matrices and 54 plane wave comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
