"""Write the certified examples to standard output. No files are modified."""
from itertools import product
from math import isqrt
import csv
import sys


def mul(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def add(a, b):
    return a[0]+b[0], a[1]+b[1]


def norm(a):
    return a[0]*a[0]+a[1]*a[1]


def convolve(a, b):
    p = [(0, 0)]*(len(a)+len(b)-1)
    for j, z in enumerate(a):
        for k, w in enumerate(b):
            p[j+k] = add(p[j+k], mul(z, w))
    return p


def data(a):
    # Every signed coefficient of brightness, with no periodic wrap.
    return list(map(norm, a)), convolve(a, [(x, -y) for x, y in reversed(a)])


def cases(K):
    for s, h in product((1, -1), repeat=2):
        if K == 2:
            if h == 1:
                yield s, 0, 2, [(v, 0) for v in (-s, -2*s, 2, 2*s, s)]
        elif K == 3:
            f = [(4, 0), (5, 4*s), (4, 0)]
            g = [(v, 0) for v in (16, -20-8*h, 25, -20+8*h, 16)]
            yield s, h, 64, convolve(f, g)
        elif K == 5:
            f = [(24*s, 32*s), (0, 15*s), (10, 0), (0, 15*s), (-24*s, 32*s)]
            g = [(9*h, 12*h), (0, 0), (0, 0), (5, 0), (0, 0), (0, 0), (-9*h, 12*h)]
            yield s, h, 50, convolve(f, g)
        else:
            raise ValueError(K)


def advance(a, tick):
    # Approximate the eighth root of unity, keeping a strict error allowance.
    q = 10**12
    p = isqrt(q*q//2)
    assert 2*p*p < q*q < 2*(p+1)**2
    table = ((q, 0), (p, -p), (0, -q), (-p, -p),
             (-q, 0), (-p, p), (0, q), (p, p))
    out = [mul(z, table[(tick*j*j) % 8]) for j, z in enumerate(a, -(len(a)//2))]
    return out, q


def contour(a, tick, scale, floor):
    # floor is in hundredths after dividing the launch by scale.
    k = len(a)//2
    speed = sum(abs(j)*(abs(x)+abs(y)) for j, (x, y) in enumerate(a, -k))
    budget = 2*sum(abs(x)+abs(y) for x, y in a)
    coeff, q = advance(a, tick)
    for bits in range(6, 17):
        d = 1 << bits
        # At each left endpoint require a disk that excludes zero
        # even after accounting for phase error, motion and the margin.
        need = 100*d*budget+200*q*speed+floor*q*scale*d
        unit = 100*d
        w = 0
        prev = first = None
        for sector, rot in enumerate(((1, 0), (0, 1), (-1, 0), (0, -1))):
            if prev is None and sector:
                break
            for j in range(d):
                den = d*d+j*j
                z = mul(rot, (d*d-j*j, 2*j*d))
                powers = [(1, 0)]
                for _ in range(k):
                    powers.append(mul(powers[-1], z))
                value = (0, 0)
                for m, b in enumerate(coeff, -k):
                    x, y = powers[abs(m)]
                    factor = den**(k-abs(m))
                    value = add(value, mul(b, (factor*x, factor*(y if m >= 0 else -y))))
                if norm(value)*unit**2 <= (need*den**k)**2:
                    prev = None
                    break
                if first is None:
                    first = value
                else:
                    w += crossing(prev, value)
                prev = value
            if prev is None:
                break
        if prev is not None:
            return w+crossing(prev, first), 4*d
    raise ArithmeticError("Inconclusive contour")


def crossing(p, q):
    x, y = p
    u, v = q
    if y <= 0 < v and x*v > y*u:
        return 1
    if v <= 0 < y and x*v < y*u:
        return -1
    return 0


def main():
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("K s h scale tick turns floor100 vertices re_im_low_to_high".split())
    floors = {2: {0: 90, 2: 60}, 3: {0: 100, 1: 50, 2: 10},
              5: {0: 90, 1: 40, 2: 40}}
    for k in (2, 3, 5):
        ref = None
        for s, h, scale, a in cases(k):
            powers, auto = data(a)
            assert len(auto) == 4*k+1 and auto[2*k] == (sum(powers), 0)
            if ref is None:
                ref = scale, powers, auto
            assert ref == (scale, powers, auto)
            # Broken first sign preserves powers, but fails the lag comparison.
            broken = a.copy()
            broken[0] = mul((-1, 0), broken[0])
            assert data(broken)[0] == powers and data(broken)[1] != auto
            for tick, floor in floors[k].items():
                w, size = contour(a, tick, scale, floor)
                if tick == 0:
                    assert w == 0
                entries = " ".join(str(n) for c in a for n in c)
                writer.writerow((k, s, h, scale, tick, w, floor, size, entries))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    main()
