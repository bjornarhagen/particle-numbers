"""Exact Laurent waves, retaining only the receiver samples on a cyclic grid."""

import csv
from functools import lru_cache
from itertools import product
from math import comb, gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
ONE = {0: 1}


def add(*parts):
    p = {}
    for part in parts:
        for k, x in part.items():
            p[k] = p.get(k, 0)+x
    return {k: x for k, x in p.items() if x}


def times(c, p):
    return {k: c*x for k, x in p.items() if c*x}


def divide(p, c):
    assert all(x % c == 0 for x in p.values())
    return {k: x//c for k, x in p.items()}


def mul(a, b):
    p = {}
    for j, x in a.items():
        for k, y in b.items():
            p[j+k] = p.get(j+k, 0)+x*y
    return {k: x for k, x in p.items() if x}


def derivative(p, lam, order=1):
    return {k: (lam*k)**order*x for k, x in p.items() if k*x}


def jet(a, b, t):
    return add(*(times(comb(t, i), mul(a[i], b[t-i])) for i in range(t+1)))


def fold(p, sites):
    half = sites//2
    return add(*({(j+half) % sites-half: x} for j, x in p.items()))


@lru_cache(None)
def inverse(k, sites):
    # Solve G h = d * unit cyclically. Along the orbit of 0 under +k,
    # h[a-1]+3h[a]+h[a+1] = 0 except at the origin.
    length = sites//gcd(k, sites)
    a, b = [1, 0], [0, 1]
    for _ in range(1, length):
        for coeffs in (a, b):
            coeffs.append(-3*coeffs[-1]-coeffs[-2])
    h = {i*k % sites: a[i]*b[-1]+b[i]*(1-a[-1]) for i in range(length)}
    out = fold(mul(h, {0: 3, k: 1, -k: 1}), sites)
    assert set(out) == {0}
    return h, out[0]


def observe(v, p, k, lam, sites):
    x = [v, p]
    y = [{-j: val for j, val in coeff.items()} for coeff in (v, p)]
    c = [{0: 3, k: 1, -k: 1}, {}]
    f, b, samples = [], [], []
    folded = 0
    for t in range(8):
        u = jet(c, c, t)
        samples.append(fold(u, sites))
        folded += int(any(abs(j) > sites//2 for j in u))
        if t < 6:
            i = jet(x, y, t)
            unit = ONE if not t else {}
            f.append(add(unit, times(-2, u), times(-16, i)))
            b.append(add(unit, times(-1, u), times(-2, i)))
            for field, force in ((x, f), (y, f), (c, b)):
                field.append(add(derivative(field[t], lam, 2), jet(field, force, t)))
    return samples, folded


def recover(samples, band, k, lam):
    sites = 4*k+4*band+1
    h, divisor = inverse(k, sites)
    g = {0: 3, k: 1, -k: 1}
    c = [g, {}]
    i, f, b, compact = [], [], [], []

    def dx(p, order=1):
        return derivative(p, lam, order)

    def offset(t):
        # Twice the compact observable = I_t + offset at orders 2..5.
        value = add(times(-1, dx(i[t-2], 2)), times(-2, jet(f, i, t-2)))
        if t == 2:
            return value
        if t == 3:
            return add(value, times(-2, mul(f[0], i[1])))
        if t == 4:
            return add(value, times(-2, mul(f[0], add(dx(i[0], 2), i[2]))),
                       times(2, mul(dx(f[0]), dx(i[0]))), times(-2, mul(f[1], i[1])))
        return add(value, times(2, add(times(-1, mul(f[1], add(dx(i[0], 2), i[2]))),
                   times(-1, mul(f[0], add(dx(i[1], 2), i[3]))),
                   mul(dx(f[1]), dx(i[0])), times(3, mul(dx(f[0]), dx(i[1]))),
                   times(-1, mul(f[2], i[1])), times(-1, mul(f[1], i[2])),
                   times(-1, mul(dx(f[0], 2), i[1])))))

    for t in range(6):
        u = jet(c, c, t)
        unit = ONE if not t else {}
        b.append(add(unit, times(-1, u)))  # provisionally set I_t to zero
        c.append(add(dx(c[t], 2), jet(b, c, t)))
        known = jet(c, c, t+2)
        raw = add(samples[t+2], times(-1, fold(known, sites)))
        for _ in range(2):
            raw = divide(fold(mul(h, raw), sites), divisor)
        measured = divide(raw, -4)
        if t < 2:
            compact.append(measured)
            i.append(measured)
        else:
            correction = offset(t)
            compact.append(divide(fold(add(measured, correction), sites), 2))
            i.append(add(times(2, compact[-1]), times(-1, correction)))
        assert fold(i[t], sites) == measured
        f.append(add(unit, times(-2, u), times(-16, i[t])))
        b[t] = add(b[t], times(-2, i[t]))
        c[t+2] = add(c[t+2], times(-2, mul(g, i[t])))
        assert fold(jet(c, c, t+2), sites) == samples[t+2]

    def side(t, direction):
        return {j: compact[t][index] for j in range(-2*band, 2*band+1)
                if (index := j+direction*2*k) in compact[t]}

    x = divide(side(4, 1), 8)
    if k <= 4*band:
        return x
    y = add(x, compact[2])
    j2 = divide(add(side(5, 1), times(-1, side(5, -1))), -32*lam*k)
    extra = {}
    if not i[0]:
        extra = divide(add(times(2, dx(i[2], 2)), times(-1, i[4]),
                           times(8, mul(f[0], y))), 8)
    return x, y, j2, extra


def tests():
    for band, case, lam in product(range(1, 4), range(4), range(1, 9)):
        k = 4*band+1
        sites = 4*k+4*band+1
        modes = range(-band, band+1)
        v = {j: (j*j+3*j+2*case) % 7-3 for j in modes} if case else {}
        p = {j: (2*j*j-j+3*case) % 5-2 for j in modes} if case != 1 else {}
        samples, folded = observe(v, p, k, lam, sites)
        result = recover(samples, band, k, lam)
        vx = derivative(v, lam)
        vc = derivative({-j: x for j, x in v.items()}, lam)
        pc = {-j: x for j, x in p.items()}
        extra = mul(derivative(p, lam), derivative(pc, lam)) if case == 0 else {}
        assert result == (mul(vx, vc), mul(p, pc),
                          add(mul(vx, pc), mul(vc, p)), extra)
        sums = [sum(x*x for x in poly.values()) for poly in result]
        yield band, case, lam, sites, folded, *sums


def controls():
    for band, step, lam in product(range(1, 4), range(2), range(1, 9)):
        k = 4*band+step
        v = {band: 1, -band: 1}
        samples, _ = observe(v, v, k, lam, 4*k+4*band+1)
        result = recover(samples, band, k, lam)
        x = result if step == 0 else result[0]
        vx = derivative(v, lam)
        yield band, k, lam, mul(vx, vx)[-2*band], x[-2*band]


def save(name, header, rows):
    data = list(rows)
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerows([header.split(), *data])
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    save("tests.csv", "B c lambda sites folded X Y J2 extra", tests())
    save("controls.csv", "B K lambda actual estimate", controls())
