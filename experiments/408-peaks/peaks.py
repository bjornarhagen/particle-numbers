"""Bound the launch peaks and construct reflected, piecewise quadratic profiles."""
import csv
import hashlib
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
UNIT = 10**9
INPUT = "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48"
LEVELS = "i a_lo a_hi b_lo b_hi s_lo s_hi m_lo m_hi plus_lo plus_hi minus_lo minus_hi"
PULSES = ("n k support roots negative positive h_num h_den peak_num peak_den "
          "energy_num energy_den")
MISSES = []


def save(name, columns, rows):
    with (HERE/name).open("w", newline="", encoding="ascii") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(rows)


def crossing():
    path = HERE/"errors.csv"
    if not path.is_file():
        path = HERE.parent/"405-slip"/path.name
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert digest == "55c1fa3cd064f49ec5b78780a59db5aff359dba724e73efe53fe721f23d6e467"
    with path.open("r", newline="", encoding="ascii") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == INPUT.split()
        rows = [{key: int(v) for key, v in row.items()} for row in reader]
    assert [v["n"] for v in rows] == list(range(1, 161))
    assert [v["n"] for v in rows if v["stop"] > v["start"]] == [19]
    data = rows[18]
    lo, hi = data["start"], data["stop"]
    grid = 1 << 13
    assert 0 <= lo < hi <= grid and data["edge"] == 1
    pad = Q(1, 10**10)
    t = (Q(rows[0]["lo48"], 1 << 48)-pad, Q(rows[0]["hi48"], 1 << 48)+pad)
    assert Q(18*grid+lo, 8*grid) < t[0] < t[1] < Q(18*grid+hi, 8*grid)

    g = 1 << 96
    scale = 5*g
    units = 8*scale*(2*grid)**18
    h = Q(hi-lo, 16*grid)
    y, k = Q(data["y96"], g), Q(data["k96"], g)
    a, b = Q(-data["dt"], units), Q(data["dx"], units)
    da = 64*h*data["d"]/scale+k+y/4
    db = h*data["c"]/scale+k
    assert da >= 0 and db >= 0 and 0 < a-da and a+da < b-db
    return (a-da, a+da), (b-db, b+db), t, a, b


def exponential(x):
    assert 0 < x < 22
    term = total = Q(1)
    for j in range(1, 21):
        term *= x/j
        total += term
    return total, total+term*x/21/(1-x/22)


def outward(lo, hi):
    assert lo <= hi
    return (lo*UNIT)//1, -((-hi*UNIT)//1)


def roots(lo, hi, multiplier):
    assert 0 <= lo <= hi and multiplier >= 0
    scale = (UNIT*multiplier)**2
    lower = isqrt((lo*scale)//1)
    upper = isqrt((hi*scale)//1)
    return lower, upper+int(upper**2 < hi*scale)


def thresholds(a, b, t):
    exp = exponential(t[0]/4)[0], exponential(t[1]/4)[1]
    out = []
    for i in range(-4, 5):
        r = Q(i, 4)
        s = sorted([r*(a[0]/b[1])**2, r*(a[1]/b[0])**2])
        m2 = [(x*y*f)**2/(y*y+r*r*x*x) for x, y, f in zip(a, b, exp)]
        row = (i, *outward(*a), *outward(*b), *outward(*s), *roots(*m2, 1),
               *roots(*m2, 1+r), *roots(*m2, 1-r))
        out.append(row)

        _, al, ah, bl, bh, sl, sh, ml, mh, pl, ph, nl, nh = row
        if not (90_000_000 < al <= ah < 110_000_000 and 650_000_000 < bl <= bh < 750_000_000):
            MISSES.append(("slopes", i))
        if not (160_000_000 < ml <= mh < 190_000_000 and mh-ml < 100_000):
            MISSES.append(("average", i))
        if not -30_000_000 < sl <= sh < 30_000_000:
            MISSES.append(("direction", i))
        if i == 4 and not (330_000_000 < pl <= ph < 380_000_000 and nl == nh == 0):
            MISSES.append(("single", i))

    for j, row in enumerate(out):
        mirror = out[-1-j]
        assert row[0] == -mirror[0] and row[1:5] == mirror[1:5]
        assert row[5:7] == (-mirror[6], -mirror[5]) and row[7:9] == mirror[7:9]
        assert row[9:11] == mirror[11:] and row[11:] == mirror[9:11]
        if j > 4 and row[8] >= out[j-1][7]:
            MISSES.append(("separation", row[0]))
    return out


def pieces(n, eta, height):
    # Store length and the three powers in distance from the left endpoint.
    right = []
    for j in range(n):
        slope = (-1)**(n-j)*eta
        right.append((1, Q(0), slope, -slope))
    value = Q(0)
    for length, slope, end in ((1, eta, height), (2*n+1, height, height), (1, height, Q(1))):
        quadratic = (end-slope)/(2*length)
        right.append((length, value, slope, quadratic))
        value += length*(slope+quadratic*length)
    for length, base, slope, quad in reversed(right):
        yield (length, -base-length*(slope+quad*length), slope+2*length*quad, -quad)
    yield from right


def directions(a, b, peak, eta, slopes):
    for i in range(-4, 5):
        r = Q(i, 4)
        s = r*(a/b)**2
        norm2 = a*a+(b*s)**2
        assert abs(s) < 1 and norm2 == a*a*(1+r*s)
        wp = (1+r)*(1+s)/(2*(1+r*s))
        wm = (1-r)*(1-s)/(2*(1+r*s))
        assert wp+wm == 1 and min(wp, wm) >= 0
        for weight, sign in ((wp, 1), (wm, -1)):
            cost2 = a*a*(1+sign*r)**2/(1+r*s)
            measured2 = norm2*(2*weight/(1+sign*s))**2
            assert measured2 == cost2
            assert measured2*peak**2 == cost2*(1+eta)**2

        for slope in set(slopes):
            t = (slope-1)*(wp/(1+s)+wm/(1-s))
            x = (slope-1)*(wp/(1+s)-wm/(1-s))
            rt, it = -a*(1+t), b*s*t
            rx, ix = -a*x, b*(1+s*x)
            assert (rt+s*rx, it+s*ix) == (-a*slope, b*s*slope)
            assert rt*ix-it*rx == -a*b*slope


def profile(n, k, a, b):
    eta = Q(1, 2**k)
    height = (6*n+5-eta)/(4*n+4)
    assert 1 < height < Q(3, 2)
    support = 3*n+3
    pos, value, slope = -support, Q(-support), Q(1)
    peak = integral = Q(0)
    zeros = []
    for length, base, linear, quad in pieces(n, eta, height):
        assert (base, linear) == (value, slope)
        if base == 0:
            zeros.append((pos, linear))
        value = base+length*(linear+length*quad)
        slope = linear+2*length*quad
        if -n <= pos < n:
            assert length == 1 and base == value == 0 and linear == -quad
            assert linear == (-1)**(n-pos)*eta
        else:
            assert min(linear, slope) > 0
            assert (base < value <= 0 if pos < -n else 0 <= base < value)
        u = linear-1
        peak = max(peak, abs(u), abs(slope-1))
        integral += u*u*length+2*u*quad*length**2+4*quad**2*length**3/3
        pos += length

    assert (pos, value, slope) == (support, support, 1) and peak == 1+eta
    assert zeros == [(j, (-1)**(n-j)*eta) for j in range(-n, n+1)]
    slopes = [m for j, m in zeros]
    orientations = [-a*b*m for m in slopes]
    assert all((-1)**i*d < 0 for i, d in enumerate(orientations))
    directions(a, b, peak, eta, slopes)
    if not 2*n < integral < 6*n:
        MISSES.append(("energy", n, k))
    return (n, k, support, len(zeros), sum(x < 0 for x in orientations),
            sum(x > 0 for x in orientations), height.numerator, height.denominator,
            peak.numerator, peak.denominator, integral.numerator, integral.denominator)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    a, b, t, ca, cb = crossing()
    levels = thresholds(a, b, t)
    curves = [profile(2**j, k, ca, cb) for j in range(8) for k in range(0, 13, 3)]
    assert len(levels) == 9 and len(curves) == 40
    save("threshold.csv", LEVELS, levels)
    save("profiles.csv", PULSES, curves)
    print("408 threshold and profile rows", len(levels), len(curves))
    print("408 misses", MISSES)


if __name__ == "__main__":
    main()
