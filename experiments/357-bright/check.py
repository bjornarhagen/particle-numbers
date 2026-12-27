"""357. Independent rational interpolation and brightness checks."""
import argparse
import csv
from fractions import Fraction as Q
from functools import cache
from math import comb
from pathlib import Path


BASE = Path(__file__).resolve().parent
E = Q(1, 100000000)
HALF = Q(1, 2)


def read(file, fields):
    with (BASE / file).open(encoding="ascii", newline="") as handle:
        reader = csv.reader(handle, strict=True)
        assert next(reader) == fields.split()
        rows = list(reader)
    assert len(rows) == 31
    for i in range(16):
        assert rows[i][1:] == rows[30-i][1:]
    return rows


def geometry():
    # f'=-2zf², f''=(-2(1+z²)+8z²)f³.
    def ratio(t):
        f = 1/(1+t)
        value = -2*f+8*t*f*f
        assert value == (6*t-2)/(1+t)**2
        return value

    # The ratio (6t−2)/(1+t)² has derivative (10−6t)/(1+t)³.
    assert ratio(Q(0)) == -2 and ratio(Q(10, 6)) < 2
    assert Q(4*16*16, 32**2) == 1
    assert Q(9, 2) > 1-Q(9, 16)+Q(16, 64)+3
    assert Q(9, 2) > Q(9, 16)-1+3
    assert Q(2+3, 16) <= HALF
    assert (Q(21, 19)/(1-Q(3, 16)))**2 < 2
    assert Q(11, 2)+Q(3, 4)+Q(9, 16) < 7
    assert Q(1, 12)+Q(9, 16) < Q(2, 3)
    assert Q(4, 9)+Q(1, 288)+Q(9, 256) < HALF
    assert Q(5, 2)+Q(8, 3)+Q(8, 3*24) < 6
    assert 4*6+2 == 26 and 26+7 == 33
    assert min(2*x/(1+x*x) for x in (Q(3, 4), Q(5, 4))) == Q(24, 25)
    assert 16*(1+Q(5, 4)**2) == 41
    assert 100*24**15 > 41*25**15
    assert 9*36+225 < 2*576
    assert 140*E/(Q(1, 100)-E) < Q(36**2-28**2, 36**2*28**2)


def profile(degree):
    # For H proportional to rho^l u(y), 32² L_l H/H equals
    # 4[(l+1)u' + y u'']/u. Use u=(1+y)^(-p).
    p = 1+degree
    constant = -4*(degree+1)*p
    slope = constant+4*p*(p+1)
    assert (constant, slope) == (-4*p*p, 4*p)
    assert p >= 1 and max(abs(constant), abs(slope)) <= 1024


def interval(degree, left):
    right = 2*left
    avg = sum(left**j*right**(degree-j) for j in range(degree+1))/(degree+1)
    avg /= 16**(degree+1)
    return [avg*(1024/(1024+t*t))**(degree+1) for t in (right, left)]


def within(degree, bounds):
    if min(bounds) <= 0:
        return False
    checks = []
    for bottom in bounds[:2]:
        for top in bounds[2:]:
            squared = (top/(2**degree*bottom))**2
            checks.append(HALF < squared < 2)
    return all(checks)


def near(m, results):
    degree = abs(m)
    profile(degree)
    limits = interval(degree, Q(1, 16))+interval(degree, Q(1, 8))
    assert 0 < limits[0] <= limits[1] and 0 < limits[2] <= limits[3]
    relative = within(degree, [v+(-1)**(i+1)*v/20 for i, v in enumerate(limits)])
    absolute = within(degree, [v+(-1)**(i+1)*E for i, v in enumerate(limits)])
    dark = all(v <= E for v in limits)
    results["relative", m] = relative
    results["absolute", m] = absolute == (degree < 3)
    results["zero readings", m] = dark == (degree > 3)
    if degree == 3:
        ratios = [(x-E)/(y+E) for x in limits[2:] for y in limits[:2]]
        results["opposite shifts", m] = min(ratios) > 0 and max(ratios)**2 < 32
    elif degree > 3:
        results["pointwise black", m] = 8*2**(6*degree) > 10**8
    return [m, *limits, int(relative), int(absolute), int(dark)]


def interpolation(n):
    """Integrate on [0,1] from n+1 samples. Use Newton's forward formula."""
    # basis(t) is binom(n*t,j) at step j.
    basis, weights = [Q(1)], [Q(0)]*(n+1)
    for j in range(n+1):
        area = sum(c/(i+1) for i, c in enumerate(basis))
        for i in range(j+1):
            weights[i] += area*comb(j, i)*(-1)**(j-i)
        basis = [(n*x-j*y)/(j+1) for x, y in zip([0]+basis, basis+[0], strict=True)]
    pairs = [(Q(i, n), w) for i, w in enumerate(weights)]
    for j in range(44):
        assert sum(t**j*w for t, w in pairs) == Q(1, j+1)
    return pairs


@cache
def samples(center):
    rows = []
    for t, weight in interpolation(43):
        r = center-2+4*t
        y = r*r/1024
        C = r*r*(1+y)**18
        dlog = 2/r+36*r/(1024+r*r)
        ddlog = -2/r**2+36*(1024-r*r)/(1024+r*r)**2
        assert abs(dlog) < Q(2, 3) and abs(ddlog+dlog**2) < HALF
        u = 2*t-1
        b, db, ddb = (1-u*u)**2, -2*u*(1-u*u), 3*u*u-1
        assert 0 <= b <= 1 and max(abs(db), abs(ddb)) <= 2
        w = C*b
        first = C*(db+dlog*b)
        second = C*(ddb+2*dlog*db+(dlog**2+ddlog)*b)
        if abs(u) == 1:
            assert w == first == 0
        rows.append((r, y, 4*weight*r, w, second+first/r, C))
    norm = sum(k*w for _, _, k, w, _, _ in rows)
    total = sum(k*C for _, _, k, _, _, C in rows)
    assert 0 < norm < total < 4*norm
    return norm, rows


@cache
def band(degree, center):
    norm, rows = samples(center)
    p = degree+1
    q = s = h = Q(0)
    for r, y, multiplier, w, lap, _ in rows:
        amplitude = (r/(16*(1+y)))**degree/(16*(1+y))
        potential = Q(4*p, 1024)*(p-y)/(1+y)**2-Q(9, 16)
        weighted = multiplier*amplitude/norm
        q += weighted*w
        s += weighted*w/(r*r)
        h += weighted*(lap+potential*w)
    assert Q(24, 25)**15/41 <= q <= Q(1, 16)
    assert 16*h == 16*degree**2*s-9*q
    return q, s, h


def determinants(vals):
    a, b, c, d, e, f = vals
    return b*d-e*a, c*d-f*a, c*e-f*b


def far(m, results):
    inside = band(abs(m), 26)
    outside = band(abs(m), 38)
    values = inside+outside
    den, angle, speed = determinants(values)
    assert den > 0 and angle == m*m*den and 16*speed == 9*den
    radii = (E, E/576, E*33)*2
    checks = []
    for index in range(64):
        vertex = [v+(dx if index & (1 << j) else -dx)
                  for j, (v, dx) in enumerate(zip(values, radii, strict=True))]
        det, num, _ = determinants(vertex)
        checks.append(min(vertex[0], vertex[3]) > 0 and 2*abs(num-m*m*det) < det)
    # Increasing h1 and decreasing h2 shifts the numerator by 3300*E*(q1+q2).
    loose = 6600*E*(inside[0]+outside[0]) > den
    results["corners", m] = all(checks)
    results["enlarged box", m] = loose
    return [m, *values, int(all(checks)), int(loose)]


def main(details):
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    geometry()
    apertures = read("apertures.csv", "m inner_lo inner_hi outer_lo outer_hi relative absolute black")
    bands = read("bands.csv", "m q1 s1 h1 q2 s2 h2 corners loose")
    results = {}
    for m in range(-15, 16):
        first, second = near(m, results), far(m, results)
        assert apertures[m+15] == list(map(str, first)), ("aperture discrepancy", m)
        assert bands[m+15] == list(map(str, second)), ("band discrepancy", m)
        if details and m >= 0:
            print("l", m, "inner upper", format(float(first[2]), ".6g"),
                  "outer upper", format(float(first[4]), ".6g"),
                  "absolute", first[6], "band corners", second[-2])
    print("357 checked 31 aperture and 31 band rows")
    print(len(results)-sum(results.values()), "missed forecasts")
    for key, agreed in results.items():
        if not agreed:
            print("miss", *key)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
