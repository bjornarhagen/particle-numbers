"""357. Exact brightness controls for clouds in prescribed backgrounds."""
import csv
from fractions import Fraction as F
from functools import cache
from itertools import product
from pathlib import Path


HERE = Path(__file__).resolve().parent
EPS = F(1, 10**8)
OMEGA2 = F(9, 16)
RHO = [F(0), F(1)]
C0 = [F(1), F(0), F(1, 32**2)]


def trim(p):
    while len(p) > 1 and not p[-1]:
        p.pop()
    return p


def add(*polys):
    answer = [F(0)]*max(map(len, polys))
    for p in polys:
        for i, a in enumerate(p):
            answer[i] += a
    return trim(answer)


def mul(*polys):
    answer = [F(1)]
    for p in polys:
        out = [F(0)]*(len(p)+len(answer)-1)
        for i, a in enumerate(p):
            if a:
                for j, b in enumerate(answer):
                    if b:
                        out[i+j] += a*b
        answer = trim(out)
    return answer


def derivative(p):
    return [i*p[i] for i in range(1, len(p))] or [F(0)]


def divide(p, count):
    """Cancel (1+(rho/32)^2)^count, requiring zero remainders."""
    for _ in range(count):
        work, quotient = p.copy(), [F(0)]*(len(p)-2)
        for i in range(len(p)-1, 1, -1):
            quotient[i-2] = work[i]*32**2
            work[i-2] -= quotient[i-2]
        assert not any(work[:2]) and quotient
        p = quotient
    return p


def integral(p, center):
    assert len(p) <= 44
    return sum(a*F((center+2)**i-(center-2)**i, i) for i, a in enumerate(p, 1))


def diff_num(p, base, power):
    """Numerator derivative of p/base^power over base^(power+1)."""
    return add(mul(base, derivative(p)), mul([-power], p, derivative(base)))


def radial(degree):
    p = degree+1
    top = [F(0)]*degree+[F(1, 16**degree)]
    gtop = mul([F(4*p, 32**2)], add(C0, [-1-p]))
    one = diff_num(top, C0, p)
    two = diff_num(one, C0, p+1)
    lhs = add(mul(RHO, RHO, two), mul(RHO, C0, one), mul([-degree**2], top, C0, C0))
    assert lhs == mul(RHO, RHO, top, gtop)
    assert 1 <= p and 4*p*p <= 32**2
    return top, gtop


def margins():
    base = [1, 0, 1]
    dd = diff_num(diff_num([1], base, 1), base, 2)
    assert dd == [-2, 0, 6]
    # Both signs of 2(1+z²)² ± (6z²−2) are nonnegative.
    assert add(mul([2], base, base), dd) == [0, 0, 10, 0, 2]
    assert add(mul([2], base, base), mul([-1], dd)) == [4, 0, -2, 0, 2]
    assert (-2)**2 < 4*4*2
    g = F(9, 2)
    assert 0 < 1+(OMEGA2-1-16*F(1, 8)**2-3)/g
    assert 1+(OMEGA2-1+3)/g < 2
    assert 5*F(1, 4)**2 <= F(1, 2)
    assert (F(16, 13)*F(21, 19))**2 < 2
    assert g+1+F(48, 64)+g/8 < 7
    slope = F(2, 3)
    assert F(2, 24)+F(18, 32) < slope
    assert slope**2+F(2, 24**2)+F(36, 32**2) < F(1, 2)
    assert 2+4*slope+F(1, 2)+(2+slope)/24 < 6
    assert 6*4+2+7 == 33
    for r in (24, 40):
        assert (F(r, 16)/(1+F(r, 32)**2)) >= F(24, 25)
        assert 1+F(r, 32)**2 <= F(41, 16)
    assert F(24, 25)**15/41 > F(1, 100)
    assert 33+OMEGA2+F(15**2, 24**2) < 35
    sep = F(1, 28**2)-F(1, 36**2)
    assert 70*EPS < (F(1, 100)-EPS)*sep/2


def aperture(degree, a, b):
    p = degree+1
    mean = (b**p-a**p)/(16**p*p*(b-a))
    lo = mean/(1+(b/32)**2)**p
    hi = mean/(1+(a/32)**2)**p
    assert 0 < lo <= hi
    return lo, hi


def accepts(degree, a, b, c, d):
    if min(a, c) <= 0:
        return False
    return (c/b)**2 > F(4**degree, 2) and (d/a)**2 < 2*4**degree


def apertures(m, misses):
    degree = abs(m)
    a, b = aperture(degree, F(1, 16), F(1, 8))
    c, d = aperture(degree, F(1, 8), F(1, 4))
    rel = accepts(degree, a*19, b*21, c*19, d*21)
    absolute = accepts(degree, a-EPS, b+EPS, c-EPS, d+EPS)
    black = max(b, d) <= EPS
    if not rel:
        misses.append(("relative", m))
    if absolute != (degree <= 2):
        misses.append(("absolute", m))
    if black != (degree >= 4):
        misses.append(("zero readings", m))
    if degree == 3 and not (c > EPS and ((d-EPS)/(a+EPS))**2 < F(4**degree, 2)):
        misses.append(("opposite shifts", m))
    if degree >= 4 and F(1, 8*64**degree) >= EPS:
        misses.append(("pointwise black", m))
    return [m, a, b, c, d, int(rel), int(absolute), int(black)]


@cache
def weight(center):
    x = [F(-center, 2), F(1, 2)]
    b = add([1], mul([-1], x, x))
    C = mul(RHO, RHO, *([C0]*18))
    w = mul(C, b, b)
    assert w[:2] == [0, 0]
    N = integral(mul(RHO, w), center)
    assert 0 < N <= integral(mul(RHO, C), center) < 4*N
    return w, 16*N


@cache
def triple(degree, center):
    top, gtop = radial(degree)
    w, norm = weight(center)
    qpoly = divide(mul(RHO, top, w), degree+1)
    spoly = divide(mul(top, w[1:]), degree+1)
    hpoly = add(divide(mul(top, derivative(mul(RHO, derivative(w)))), degree+1),
                mul([-OMEGA2], qpoly), divide(mul([-1], qpoly, gtop), 2))
    q, s, h = (integral(p, center)/norm for p in (qpoly, spoly, hpoly))
    assert q > F(1, 100)
    assert q/(center+2)**2 < s < q/(center-2)**2
    assert degree**2*s-OMEGA2*q == h
    return q, s, h


def measure(values):
    q, s, h, Q, S, H = values
    if min(q, Q) <= 0 or s/q <= S/Q:
        return None, None
    lam = (h/q-H/Q)/(s/q-S/Q)
    return lam, lam*s/q-h/q


def bands(m, misses):
    values = triple(abs(m), 26)+triple(abs(m), 38)
    assert measure(values) == (m*m, OMEGA2)
    allowance = (EPS, EPS/24**2, 33*EPS)*2
    good = 0
    for signs in product((-1, 1), repeat=6):
        point = [x+y*z for x, y, z in zip(values, allowance, signs, strict=True)]
        lam, _ = measure(point)
        if lam is not None and abs(lam-m*m) < F(1, 2):
            good += 1
    shifted = list(values)
    shifted[2] += 3300*EPS
    shifted[5] -= 3300*EPS
    loose = abs(measure(shifted)[0]-m*m) > F(1, 2)
    if good != 64:
        misses.append(("corners", m))
    if not loose:
        misses.append(("enlarged box", m))
    return [m, *values, int(good == 64), int(loose)]


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    margins()
    misses = []
    for reader, fields in (
        (apertures, "m inner_lo inner_hi outer_lo outer_hi relative absolute black"),
        (bands, "m q1 s1 h1 q2 s2 h2 corners loose"),
    ):
        rows = [reader(m, misses) for m in range(-15, 16)]
        assert len(rows) == 31
        assert all(a[1:] == b[1:] for a, b in zip(rows, reversed(rows), strict=True))
        with (HERE / (reader.__name__+".csv")).open("w", encoding="ascii", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(fields.split())
            writer.writerows(rows)
    print("357 wrote 31 aperture and 31 band rows")
    print(len(misses), "missed forecasts")
    for item in misses:
        print("miss", *item)


if __name__ == "__main__":
    main()
