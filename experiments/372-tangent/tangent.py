"""Enclose both tangent thresholds and test slope decisions with errors."""
import csv
from fractions import Fraction as F
from math import ceil, floor, isqrt
from pathlib import Path


BASE = Path(__file__).resolve().parent
UNIT = 10**6


def polynomial(*terms):
    """Sum products of linear factors at lambda=1, in powers of gamma."""
    out = [0]*5
    for scalar, *factors in terms:
        p = [scalar]
        for a, b in factors:
            q = [0]*(len(p)+1)
            for i, c in enumerate(p):
                q[i] += a*c
                q[i+1] += b*c
            p = q
        assert len(p) <= len(out)
        for i, c in enumerate(p):
            out[i] += c
    return out


def identities():
    # Integrate the constant, exponential and squared exponential parts
    # of g(t)^2. Clear gamma² lambda (lambda+gamma) (lambda+2gamma).
    g, m, n = (0, 1), (1, 1), (1, 2)
    cc = polynomial((1, g, g, m, n))
    cb = polynomial((2, g, m, n), (-2, g, n))
    bb = polynomial((1, m, n), (-2, n), (1, m))
    assert cc == [0, 0, 1, 3, 2]
    assert cb == polynomial((2, g, g, n))
    assert bb == polynomial((2, g, g))
    # A0 after clearing b0(3d²+y)/k, coefficients in d² and y.
    assert tuple(2*u-3*v for u, v in zip((3, 1), (2, 0), strict=True)) == (0, 2)


def square_root(x, bits):
    scale = 1 << bits
    y = x*scale**2
    m = isqrt(floor(y))
    return F(m, scale), F(m+int(y != m*m), scale)


def rounded(x, unit, direction, offset=0, factor=1):
    for bits in (160, 320, 640):
        low, high = square_root(x, bits)
        a = direction(unit*(offset+factor*low))
        b = direction(unit*(offset+factor*high))
        if a == b:
            return a
    raise ArithmeticError("Unresolved root rounding")


def margins():
    k, d, top = F(".142"), F(".685"), F(".686")
    assert k+2*top < 2 and k+top < 1
    assert F(6*10**7, 10**13) == F(6, UNIT)
    edge = F(2, 10**4)
    e = edge**2
    central = F(26*3*10**4, 10**13)
    seam = 26*3*(F(16, UNIT)*edge+2*(e+2*e*edge))
    assert central+seam+12*e/d < F(8, UNIT)
    assert (16*square_root(26, 160)[1]+8)/F(25, 8) < 30
    assert F("1.6")**2 > F("2.5") and (16*F("1.6")+8)/F(25, 8) < 12
    assert F(25, 8)/2/4 == F(25, 64)
    assert F(".450814567") < F(1, 2)
    assert F(3, 2)**2 < 4 and F(25, 256) > F(3, 32)


def coefficients():
    k = F(151566170, 2**30), F(151566898, 2**30)
    y = F(".450798566"), F(".450814567")
    d2 = tuple((1-3*x*x)/2 for x in reversed(k))
    b = tuple(F(rounded(2*x, 10**9, direction), 10**9)
              for x, direction in zip(d2, (floor, ceil), strict=True))
    assert F(".141") < k[0] < k[1] < F(".142")
    assert F(".685")**2 < d2[0] < d2[1] < F(".686")**2
    assert 0 < b[0] < b[1] < 1
    line = tuple(2*k[i]*y[i]/(b[1-i]*(3*d2[1-i]+y[1-i])) for i in (0, 1))
    a = line[0]-F(30, UNIT), line[1]+F(30, UNIT)
    v = tuple(k[i]*line[i]+b[i]/2+(2*i-1)*F(12, UNIT) for i in (0, 1))
    c = tuple(a[i]*(1+y[i]/2) for i in (0, 1))
    assert F(".06") < a[0] < a[1] < F(".08")
    assert F(".49") < v[0] < v[1] < F(".50")
    assert F(".07") < c[0] < c[1] < F(".10")
    assert a[0]+2*v[0]+c[0] > F(".98")
    assert a[1]-2*v[0]+c[1] < -F(".80")
    return a, v, c


def thresholds(bounds, misses):
    a, b, c = bounds

    def endpoint(i, sign, direction):
        v = b[1-i]
        return rounded(v*v-a[i]*c[i], UNIT, direction, v/c[i], sign/c[i])

    small = endpoint(0, -1, floor), endpoint(1, -1, ceil)
    large = endpoint(1, 1, floor), endpoint(0, 1, ceil)
    assert 0 < small[0] < small[1] < UNIT < large[0] < large[1]
    if not (70_000 < small[0] and small[1] < 80_000):
        misses.append("first root location")
    if small[1]-small[0] >= 100:
        misses.append("first root width")
    if not (11*UNIT < large[0] and large[1] < 12*UNIT):
        misses.append("second root location")
    if large[1]-large[0] >= 20_000:
        misses.append("second root width")
    return [(i, x, y, y-x) for i, (x, y) in enumerate((small, large), 1)]


def limits(bounds, center, radius, cutoff):
    a, b, c = bounds
    start, stop = center-radius, center+radius
    values = []
    for left, right, negative in ((start, min(stop, 0), True),
                                  (max(start, 0), stop, False)):
        if left > right:
            continue
        for i in (0, 1):
            v = b[1-i if negative else i]
            points = [left, right]
            vertex = -v/c[i]
            if left < vertex < right:
                points.append(vertex)
            values.extend(a[i]+x*(2*v+c[i]*x) for x in points)
    lo, hi = min(values), max(values)
    return lo, hi, int(lo > cutoff)-int(hi < -cutoff)


def directions(bounds, misses):
    rows = []
    for m in range(-256, 257):
        center = F(m, 16)
        exact = limits(bounds, center, 0, 0)
        noisy = limits(bounds, center, F(".01"), F(".25"))
        assert noisy[0] <= exact[0] <= exact[1] <= noisy[1]
        assert not noisy[2] or noisy[2] == exact[2]
        if abs(m) == 16:
            assert exact[2] == noisy[2] == m//16
        if m == 0 and (exact[2], noisy[2]) != (1, 0):
            misses.append("phase only")
        rows.append((m, *exact, *noisy))
    if sum(row[3] == 0 for row in rows) > 1:
        misses.append("exact undecided")
    counts = {i: sum(row[6] == i for row in rows) for i in (-1, 0, 1)}
    if counts[1] <= 300:
        misses.append("survival")
    if counts[-1] <= 160:
        misses.append("loss")
    if not 10 <= counts[0] <= 30:
        misses.append("undecided")
    return rows, counts


def save(name, header, rows):
    with (BASE/name).open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions")
    identities()
    margins()
    bounds = coefficients()
    misses = []
    roots = thresholds(bounds, misses)
    rows, counts = directions(bounds, misses)
    assert len(roots) == 2 and len(rows) == 513
    save("thresholds.csv", "index lower6 upper6 width6", roots)
    save("directions.csv", "m low high decision low_error high_error decision_error", rows)
    print("372 roots in millionths", roots, "with errors", counts)
    print("misses", misses)


if __name__ == "__main__":
    main()
