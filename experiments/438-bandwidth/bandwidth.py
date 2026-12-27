"""438. Harmonic costs from exact coefficients and interval flow bounds."""
import csv
from fractions import Fraction as F
from math import comb, prod
from pathlib import Path


ROOT = Path(__file__).resolve().parent
GRIDS = [(10, 97, 14), (20, 397, 16), (40, 1597, 18), (80, 6397, 21)]
ARCS = {1: F(1, 10), 2: F(1, 2), 3: F(3, 4)}


def pi():
    def atan(q):
        x = sum(F((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(128))
        return x, x+F(1, 257*q**257)

    a, b = atan(5)
    c, d = atan(239)
    return 16*a-4*d, 16*b-4*c


LOW, HIGH = pi()


def weights(s):
    # Laurent coefficients in order from frequency -d to +d.
    t = 1/s
    first = [-t/2, t-1, -t/2]
    old, wave = [F(1)], first
    r = 2*t-1
    left, peak = F(1), r
    for d in range(1, 33):
        assert len(wave) == 2*d+1 and wave == wave[::-1]
        c = wave[d]
        assert c > 0
        q = [2*x for x in wave[d+1:]]
        assert all((-1)**i*y > 0 for i, y in enumerate(q, 1))
        assert c+sum(q) == (-1)**d
        assert c+sum((-1)**i*y for i, y in enumerate(q, 1)) == peak
        w = sum(abs(y)/i for i, y in enumerate(q, 1))/c
        yield d, c, w
        if d < 32:
            out = [F(0)]*(len(wave)+2)
            for index, v in enumerate(wave):
                for j, a in enumerate(first):
                    out[index+j] += 2*a*v
            for index, v in enumerate(old):
                out[index+2] -= v
            old, wave = wave, out
            left, peak = peak, 2*r*peak-left


def groups(d):
    k = d+1
    radius = F(1, 6*k)
    a = [F(3*i+1, 3*k) for i in range(k)]
    b = [x+2*radius for x in a]
    assert a[0] > 0 and b[-1] < 1 and all(x < y for x, y in zip(b, a[1:]))
    steps = 0
    for i in range(k):
        poly = [F(1)]
        for j in range(k):
            if i != j:
                new = [F(0)]*(len(poly)+1)
                for l, v in enumerate(poly):
                    new[l] += b[j]*v
                    new[l+1] -= v
                poly = new
        u = sum(x*F(comb(2*j, j), 4**j) for j, x in enumerate(poly[::2]))
        v = min(prod(w-b[j] for j in range(i))*prod(a[j]-w for j in range(i+1, k))
                for w in (a[i], b[i]))
        assert min(u, v) > 0
        m = 1+LOW*u//(radius*v)
        assert (m-1)*radius*v < LOW*u < HIGH*u < m*radius*v
        steps += 2*m
    return steps


def order(j, case, e4, coefficients):
    usable = []
    for d, c, w in coefficients:
        fee = e4*w/4
        if fee > HIGH:
            continue
        assert fee < LOW
        required = j*j*ARCS[case]
        if ((LOW-fee)*c*d)**2 > required:
            usable.append(d)
        else:
            assert ((HIGH-fee)*c*d)**2 < required
    assert usable
    return usable[0]


def grid(m, p, d0):
    n = m*m
    j = 4*n
    primes = set(range(2, n+1))
    for i in range(2, m+1):
        primes.difference_update(range(2*i, n+1, i))
    assert max(primes) == p and p < n and p % 2 and p+1 not in primes
    for k in range(2, 7):
        assert max(HIGH/j, HIGH*(2*n-2*p-1)/j) < F(1, 3*k)
    assert 2**d0 > j*(2*d0+1)
    assert all(2**l <= j*(2*l+1) for l in range(1, d0))
    # Divide the earlier angle and measurement bounds by pi.
    h = sum(F(1, l) for l in range(1, d0+1))
    assert F(2*d0+1, 2**(d0+1))+h/(4*j*h) < F(1, j)
    return j


def center():
    t = HIGH/6
    disk = F(1, 1600)
    assert F(17, 10)**2 < 3
    assert 10*(t**3/6+disk) < F(17, 20)-disk
    assert 1-(t+F(1, 10))**2/2 > F(4, 5)


def save(name, keys, values):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(keys.split())
        writer.writerows(values)


def main():
    center()
    coefficients = {case: list(weights(s)) for case, s in ARCS.items()}
    rows = [(case, d, c.numerator, c.denominator, w.numerator, w.denominator)
            for case, table in coefficients.items() for d, c, w in table]
    sizes = [groups(d) for d in range(1, 6)]
    costs = []
    misses = []
    if sizes != sorted(set(sizes)):
        misses.append("increasing group costs")
    for (m, p, d0), predicted in zip(GRIDS, (1, 1, 2, 3)):
        j = grid(m, p, d0)
        last = [0, 0]
        for case in ARCS:
            limits = sizes if case >= 2 else [0]*5
            lower = 1+max((i for i, size in enumerate(limits, 1) if 0 < size <= j),
                          default=0)
            for e4 in (0, 1):
                d = order(j, case, e4, coefficients[case])
                assert lower <= d
                costs.append((m, j, case, e4, d, j*d, d0 if case == 2 else 0,
                              *limits, lower))
                if last[e4] >= d:
                    misses.append((m, case, e4, "speed"))
                last[e4] = d
                if case == 2:
                    if j == 400 and d != 4:
                        misses.append((m, e4, "four"))
                    if d <= lower:
                        misses.append((m, e4, "gap"))
            assert last[0] <= last[1]
            if last[1] > last[0]+1:
                misses.append((m, case, "noise"))
            if case == 2:
                if 2*last[1] >= d0:
                    misses.append((m, "half"))
                if lower != predicted+1:
                    misses.append((m, "collision"))
    assert len(rows) == 96 and len(costs) == 24
    save("weights.csv", "case d Cn Cd Wn Wd", rows)
    save("orders.csv", "M J case e4 d products prior L1 L2 L3 L4 L5 lower", costs)
    print("438 forecast misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
