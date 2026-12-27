"""Check every stride by growing the two memories, without listing orbits."""
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def rows(table):
    with (HERE / (table + ".csv")).open() as f:
        return list(csv.DictReader(f))


def rings(name, d):
    if name == "mirror":
        return (0, d, 3*d), (0, 2*d, 3*d), 18*d
    a = {0, 6, 12}
    left, right = [a | set(range(i, 27, 9)) for i in (1, 7)]
    if name == "stretched":
        return [d*i for i in left], [d*i for i in right], 6*d
    assert name == "tiled"
    return ([i for i in range(27*d) if i % 27 in left],
            [i for i in range(27*d) if i % 27 in right], 6*d)


def evolve(n, x, y, m, horizon):
    # At delay w grow the word starting at i to include x[i+wm].
    # Its integer code is 2^w times the half-gain memory ending at i+wm.
    # Adding a tap of value a changes v³ by 3av(v+a)+a³. The a³ terms
    # cancel because both masks have the same number of ones.
    assert len(x) == len(y)
    signals = []
    for points, sign in ((x, 1), (y, -1)):
        v = [0]*n
        for i in points:
            v[i] = 1
        signals.append((points, v, v.copy(), sign))
    gap = flat = half = equal = value = offset = 0
    for w in range(1, horizon+1):
        tap = 1 << w
        offset = (offset+m) % n
        for points, v, pop, sign in signals:
            a = b = 0
            for i in points:
                p = i-offset
                old, count = v[p], pop[p]
                v[p] = old+tap
                pop[p] = count+1
                a += old*v[p]
                b += count*pop[p]
            gap += 3*sign*tap*a
            flat += 3*sign*b
        if gap and not half:
            half, value = w, gap
        if flat and not equal:
            equal = w
        if half and equal:
            break
    return half, value, equal


def triangle(u):
    marks = sorted((0, u, 3*u % 27))
    gaps = [(marks[(i+1) % 3] - marks[i]) % 27 for i in range(3)]
    assert len(set(gaps)) == 3
    k = gaps.index(max(gaps))
    return 27-gaps[k], gaps[(k+1) % 3]


def predict(name, d, m):
    scale = 1 if name == "tiled" else d
    g = gcd(m, scale)
    h, b = scale//g, m//g
    if b % 3 == 0:
        return 0, []
    u = next(i for i in range(1, 27) if i*b % 27 == 1)
    if name == "mirror":
        w, j = triangle(u)
        return h*w, sorted([((2*w-j)*h, 6), ((w+j)*h, -6)])
    cases = {1: (6, 8, 1), 8: (6, 10, 1),
             2: (4, 7, -1), 7: (4, 5, -1),
             4: (3, 5, 1), 5: (3, 4, 1)}
    w, e, sign = cases[u % 9]
    return w*h, [(e*h, sign*6*(d//scale))]


def divisors(d):
    return (k for k in range(1, d+1) if d % k == 0)


@lru_cache(None)
def phi(n):
    return sum(gcd(i, n) == 1 for i in range(n))


def verify_rings():
    delays = Counter()
    controls = iter(rows("controls"))
    data = {}
    total = 0
    for name in ("stretched", "mirror", "tiled"):
        scales = [*range(1, 25), 27, 37, 54, 81, 137] if name == "stretched" else range(1, 13)
        for d in scales:
            n = 27*d
            x, y, cap = rings(name, d)
            c = delay_sum = cut = equal = 0
            for m in range(n):
                w, poly = predict(name, d, m)
                result = evolve(n, x, y, m, cap)
                gap = sum(v << (3*w-e) for e, v in poly)
                assert result == (w, gap, 0 if name == "mirror" else w), (name, d, m)
                text = " ".join(f"{e}={v}" for e, v in poly)
                delays[name, d, w, text] += 1
                c += w > 0
                delay_sum += w
                cut += 0 < w < cap
                equal += result[2] > 0
            total += n
            wait = delay_sum + (n-c)*cap
            if name == "tiled":
                assert (c, delay_sum, wait) == (18*d, 78*d, 54*d*d + 78*d)
            else:
                assert c == sum(phi(27*h) for h in divisors(d))
                q = d
                while q % 3 == 0:
                    q //= 3
                assert c == n-9*q
                if name == "mirror":
                    base = Fraction(sum(triangle(u)[0] for u in range(27) if u % 3), 18)
                else:
                    base = Fraction(13, 3)
                    assert (c-cut)*3 == phi(n)
                    data[d] = {"C": c, "D": delay_sum, "W": Fraction(wait, n)}
                assert delay_sum == base * sum(h*phi(27*h) for h in divisors(d))
            row = next(controls)
            assert row["geometry"] == name and list(map(int, list(row.values())[1:])) == [
                d, n, cap, c, delay_sum, wait, n, cut, equal]
    assert next(controls, None) is None
    for row in rows("delays"):
        key = row["geometry"], int(row["d"]), int(row["delay"]), row["coefficients"]
        assert delays.pop(key) == int(row["strides"])
    assert not delays
    return data, total


def check_coefficients(data):
    # Multiply the three Dirichlet identities through by their denominators.
    for d in range(1, 25):
        def difference(k, label, factor):
            v = data[k][label]
            return v if k % 3 else v-factor*data[k//3][label]

        assert difference(d, "C", 1) == 18*d
        assert sum(k*difference(d//k, "D", 3) for k in divisors(d)) == (
            78*sum(k*k for k in divisors(d)))
        assert sum(difference(d//k, "W", 1) for k in divisors(d)) == (
            2*sum(divisors(d)) - (6*sum(divisors(d//3)) if d % 3 == 0 else 0)
            + Fraction(26, 9*d)*sum(k*k for k in divisors(d)))


@lru_cache(None)
def enclosure(k):
    # An independent tighter integral test. Convexity bounds the tail
    # above by midpoint intervals and below by the trapezoidal inequality.
    m, scale = 4096, 10**36
    head = Fraction(sum(scale // i**k for i in range(1, m+1)), scale)
    l = head + Fraction(1, (k-1)*(m+1)**(k-1))
    r = head + Fraction(m, scale) + Fraction(1, (k-1)*m**(k-1))
    inner_l = l + Fraction(1, 2*(m+1)**k)
    inner_r = head + Fraction(m, scale) + Fraction(2**(k-1), (k-1)*(2*m+1)**(k-1))
    assert l < inner_l < inner_r < r
    return l, inner_l, inner_r, r


def evaluate(s, label, side):
    z = lambda k: enclosure(k)[side]
    denominator = lambda k: enclosure(k)[3-side]
    if label == "C":
        return 18*z(s-1) * Fraction(3**s, 3**s-1)
    if label == "D":
        return 78*z(s)*z(s-2) / denominator(s-1) * Fraction(3**(s-1), 3**(s-1)-1)
    return (2*3**s-6 + Fraction(26*3**s, 9)*z(s+1)/denominator(s))*z(s-1)/(3**s-1)


def verify_series(data):
    lines = iter(rows("series"))
    tick = Fraction(1, 10**12)
    for s in range(4, 8):
        for label, scale, a in (("C", 27, 1), ("D", 162, 2), ("W", 6, 1)):
            r = next(lines)
            assert (r["stat"], int(r["s"]), int(r["through"])) == (label, s, 24)
            v = sum(data[k][label]*Fraction(1, k**s) for k in range(1, 25))
            t = Fraction(scale, (s-a-1)*24**(s-a-1))
            assert 0 <= v-Fraction(r["partial_floor"]) < tick
            assert 0 <= Fraction(r["tail_ceil"])-t < tick
            left, right = Fraction(r["formula_floor"]), Fraction(r["formula_ceil"])
            low, inside_l, inside_r, high = [evaluate(s, label, i) for i in range(4)]
            assert v < left <= low < inside_l < inside_r < high <= right < v+t
            assert low-left < tick and right-high < tick
    assert next(lines, None) is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use normal Python execution to enable assertions.")
    results, count = verify_rings()
    check_coefficients(results)
    verify_series(results)
    print("107  Checked", count, "strides, 24 scales of coefficients and 12 series bounds")
