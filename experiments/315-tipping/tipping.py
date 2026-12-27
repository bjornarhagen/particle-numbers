"""315. Interval Taylor tests for the whole strip and the near-critical path."""
import csv
from functools import cache
from math import isqrt
from pathlib import Path


S = 2**256
ONE = (S, S)
ZERO = (0, 0)


def div(p, m):
    a, b = p
    return a//m, -((-b)//m)


def scale(p, k):
    a, b = p
    return (a*k, b*k) if k >= 0 else (b*k, a*k)


def add(p, q):
    return p[0]+q[0], p[1]+q[1]


def sub(p, q):
    return p[0]-q[1], p[1]-q[0]


def product(p, q):
    a, b = p
    c, d = q
    vals = a*c, a*d, b*c, b*d
    return min(vals), max(vals)


def mul(p, q):
    return div(product(p, q), S)


def inv(p):
    a, b = p
    assert a > 0
    return S*S//b, -((-S*S)//a)


def square(p):
    a, b = p
    return div((0 if a <= 0 <= b else min(a*a, b*b), max(a*a, b*b)), S)


def coefficient(a, b, i):
    l = h = 0
    for j in range(i+1):
        m, n = product(a[j], b[i-j])
        l += m
        h += n
    return div((l, h), S)


def polynomials(data, c, steps, count, mode, positive=False):
    # mode 0 uses U,V,r. Mode 1 adds D,D'. Mode 2 adds A,B as well.
    # Replace every minus by plus for the absolute remainder bound.
    u, v, r, d, e, a, b = columns = [[z] for z in (*data, *([ZERO]*(7-len(data))))]
    w, f, g = [], [], []
    sign = 1 if positive else -1
    for i in range(count):
        j = steps*(i+1)
        w.append(coefficient(r, r, i))
        u2 = coefficient(u, u, i)
        base = add(ONE if i == 0 else ZERO, scale(mul(c, w[i]), sign))
        f.append(add(base, scale(u2, sign)))
        acc = add(coefficient(f, u, i), div(scale(v[i], sign), 2))
        if mode:
            g.append(add(base, scale(u2, 3*sign)))
            load = add(coefficient(w, u, i), div(e[i], 2))
            acc_d = add(coefficient(g, d, i), scale(load, sign))
            d.append(div(e[i], j))
            e.append(div(acc_d, j))
        if mode == 2:
            a.append(div(u2, j))
            b.append(div(coefficient(r, u, i), j))
        u.append(div(v[i], j))
        v.append(div(acc, j))
        r.append(div(scale(r[i], sign), 4*j))
    return columns[:3+2*mode]


@cache
def tails(steps, order, mode):
    bounds = [scale(ONE, b) for b in (2, 1, 1, 128, 384, 36, 6)]
    polys = polynomials(bounds, scale(ONE, 2), steps, order, mode, True)
    return [p[-1][1] for p in polys]


def integrate(c, steps, order, mode, ticks, grid=None):
    point = [div(ONE, 2), ZERO, ONE]+[ZERO]*(2*mode)
    errors = tails(steps, order, mode)
    for j in range(1, ticks+1):
        if mode:
            assert max(map(abs, point[3])) <= 64*S
            assert max(map(abs, point[4])) <= 192*S
        polys = polynomials(point, c, steps, order-1, mode)
        point = [(sum(l for l, h in p)-r, sum(h for l, h in p)+r)
                 for p, r in zip(polys, errors)]
        if grid is not None and j*8 % steps == 0 and j*2 <= 5*steps:
            grid.append(point[0])
    return point


def rounded(x, units):
    lo, hi = div(scale(x, units), S)
    return lo-1, hi+1


def strip(group):
    values, energies, derivatives = [], [], []
    for j in range(128*group, 128*(group+1)):
        c = div(((256+j)*S, (257+j)*S), 256)
        point = integrate(c, 8, 22, group, 20)
        u, v, r = point[:3]
        beta = sub(ONE, mul(c, square(r)))
        potential = mul(square(u), sub(square(u), scale(beta, 2)))
        energy = div(add(scale(square(v), 2), potential), 4)
        values.append(rounded(u, 100))
        energies.append(rounded(energy, 1000)[1])
        if group:
            derivatives.append([rounded(p, 100)[1] for p in point[3:]])
    lo = min(x[0] for x in values)
    hi = max(x[1] for x in values)
    d, e = (map(max, zip(*derivatives)) if group else ("", ""))
    return group, lo, hi, max(energies), d, e


def ratio(c, s, point):
    u, v, r, d, e, a, b = point
    growth = inv(square(r))
    wd = mul(growth, sub(mul(u, e), mul(v, d)))
    k = sub(sub(div(ONE, 100), e), div(scale(d, 3), 2))
    loss = div(square(u), 2)[1]
    gain = div(scale(mul(mul(growth, k), mul(square(u), u)), 4), 3)[1]
    num = add(wd, (-loss, gain))
    a = add(a, (0, loss))
    b = add(b, (0, mul(r, u)[1]))
    den = mul(s, add(div(square(a), 2), div(mul(c, square(b)), 16)))
    return mul(num, inv(den))


def narrow():
    def row(name, val, units=10**9):
        return name, units, *rounded(val, units)

    endpoints = []
    for idx, label in enumerate(("lower", "upper")):
        fixed = div(scale(ONE, 19106916832+idx), 10**10)
        endpoints.append(fixed)
        u, v, _ = integrate(fixed, 16, 48, 0, 256)
        yield row(label+"_u16", u)
        yield row(label+"_v16", v)
    c = endpoints[0][0], endpoints[1][1]
    s = isqrt(S*(c[0]-S)), isqrt(S*(c[1]-S))+1
    early = [div(ONE, 2)]
    point = integrate(c, 16, 48, 2, 128, early)
    assert len(early) == 21
    yield row("early_min", tuple(map(min, zip(*early))))
    yield row("u8", point[0])
    yield row("v8", point[1])
    yield row("speed", s, 10**12)
    if point[0][0] > 0 and 100*point[0][1] < S:
        yield row("direction", ratio(c, s, point), 10**4)
    else:
        yield ("direction", 10**4, "", "")


def save(filename, header, data):
    with Path(__file__).with_name(filename).open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(header.split())
        for row in data:
            table.writerow(row)
            print(row)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    save("strip.csv", "group u_lo u_hi f_hi d_hi dp_hi", map(strip, (0, 1)))
    save("bracket.csv", "quantity units lo hi", narrow())
