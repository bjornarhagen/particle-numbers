"""Reconstruct both enclosures, timing tests and sign controls independently."""
import argparse
import csv
from fractions import Fraction as F
from itertools import islice
from math import comb, factorial
from pathlib import Path

BASE = Path(__file__).resolve().parent
SOURCE = {
    "steps156": "156-persist/steps",
    "propagation": "168-scale/propagation",
    "steps316": "316-boundary/steps",
    "arcs312": "312-regions/arcs",
    "capture316": "316-boundary/capture",
}
S = 2**80
NINE = 10**9
SIX = 10**6
# All steps use v=j/16. Integer Horner evaluation adds a scale factor of 16^16.
FIELD = 16**16*S**3


def table(name):
    file = BASE/(name+".csv")
    if not file.exists():
        file = BASE.parent/(SOURCE[name]+".csv")
    csv.field_size_limit(10**6)
    with file.open(newline="") as f:
        yield from csv.DictReader(f)


def power_series(a, b, den):
    """Generate powers starting at exponent zero. Round Taylor's polynomial once."""
    x, y, d = 1, 0, 1
    for k in range(40, 0, -1):
        d *= k*den
        x, y = d+a*x-b*y, b*x+a*y
    a, b = S*x//d, S*y//d
    x, y = S, 0
    while True:
        yield x, y
        x, y = (a*x-b*y) >> 80, (a*y+b*x) >> 80


def angles(z):
    assert 0 < z < 3
    positive = list(islice(power_series(0, z.numerator, z.denominator), 129))
    return [(x, -y) for x, y in positive[:0:-1]]+positive


def clocks(h, mode, weighted, start):
    powers = power_series(-weighted, -mode, h*64)
    last = next(islice(powers, start, None))
    while True:
        group = [last, *islice(powers, 16)]
        yield group
        last = group[-1]


def weights():
    w = [0]*17
    for j in range(0, 16, 2):
        for i in range(3):
            w[i+j] += 4 if i == 1 else 1
    for i in range(4):
        assert sum(c*j**i for j, c in enumerate(w))*(i+1) == 48*16**i
    assert F(2, 24)*(F(1, 3)-F(1, 5)) == F(1, 90)
    return w


def envelope(h, pmax):
    # Derivatives scaled by (4h)^m. Differentiate v^p exp(z v) once per pass.
    by_mode = {}
    for k in range(8*h+1):
        v = [1]*(pmax+1)
        rows = [v]
        for _ in range(4):
            v = [(k+1)*a+4*h*i*v[i-1] for i, a in enumerate(v)]
            rows.append(v)
        by_mode[k] = rows
    return by_mode


def stream():
    for source, h, pmax, first, count in [
        ("steps156", 16, 16, 0, 208),
        ("propagation", 16, 16, 208, 112),
        ("steps316", 8, 12, 160, 416),
    ]:
        index = first
        for row in table(source):
            if source == "steps156" and int(row["id"]) != 2:
                continue
            assert int(row["step"]) == index+1-(160 if h == 8 else 0)
            width = 16*h+1
            data = list(map(int, row["coefficients"].split()))
            assert len(data) == width*(pmax+1)
            assert all(abs(a) <= 16*S for a in data)
            coeffs = [data[j:j+width] for j in range(0, len(data), width)]
            yield h, index, pmax, zip(*coeffs), int(row.get("E128", "0"))
            index += 1
        assert index == first+count


def reconstruct(centers):
    w = weights()
    angular = [angles(c) for c in centers]
    # Accumulate each Fourier coefficient for the linear integral.
    freq = [[0, 0] for _ in range(257)]
    integrals = [0, 0]
    errors = [F(0)]*4
    peak = last_h = 0
    for h, index, pmax, modes, bound in stream():
        if h != last_h:
            first = -8*h
            rates = envelope(h, pmax)
            clock = {n: (clocks(h, n, 0, 16*index), clocks(h, n, 1, 16*index))
                     for n in range(first, 1-first)}
            last_h = h
        peak = max(peak, bound)
        raw = [0]*5
        mt = 0
        samples = [[[0, 0] for i in w] for _ in centers]
        for k, column in enumerate(modes, first):
            sizes = list(map(abs, column))
            for i, factors in enumerate(rates[abs(k)]):
                raw[i] += sum(a*b for a, b in zip(sizes, factors))
            mt += abs(k)*sum(sizes)
            poly = [column[p] << (4*(16-p)) for p in range(pmax, -1, -1)]
            plain, damped = clock[k]
            arc = [row[k+128] for row in angular]
            part = freq[k+128]
            for j, ((a, b), (x, y)) in enumerate(zip(next(plain), next(damped))):
                v = 0
                for m in poly:
                    v = v*j+m
                weighted = v*w[j]*(16//h)
                part[0] += weighted*x
                part[1] += weighted*y
                va, vb = v*a, v*b
                for field, (co, si) in zip(samples, arc):
                    r = field[j]
                    r[0] += va*co-vb*si
                    r[1] += va*si+vb*co
        M = [F(val, S*(4*h)**i) for i, val in enumerate(raw)]
        assert M[0] < 100
        d = 360*16**4*h
        errors[0] += 2*M[4]/d
        errors[1] += sum(comb(4, j)*a*b for j, (a, b) in enumerate(zip(M, reversed(M))))/d
        errors[2] += M[0]/h
        errors[3] += M[0]*F(mt, S*h)
        for n, values in enumerate(samples):
            for j, (a, b) in enumerate(values):
                integrals[n] += w[j]*a*b*(16//h)
    assert peak > 0
    return freq, [F(x, 768*FIELD**2) for x in integrals], errors, F(99*peak, 8*2**128)


def assumptions():
    arcs = list(table("arcs312"))
    assert [int(r["start"]) for r in arcs] == [0, 342, 356, 632, 650]
    assert [int(r["end"]) for r in arcs] == [342, 356, 632, 650, 1610]
    assert [r["quantity"] for r in arcs] == ["J", "-J'", "-J", "J'", "J"]
    for r in arcs:
        # The slope margins in 312 include a 5/4 allowance for this error.
        assert 0 <= int(r["derivative_error"])*4 <= 5*SIX
        if "'" in r["quantity"]:
            assert F(int(r["margin"]), SIX) > F(47, 100)
        else:
            assert int(r["margin"]) > 0
        assert int(r["B2"])*1000+1250000000+2 < 30*NINE
    events = {int(r["time"]): r for r in table("capture316")}
    for t in (64, 68, 72):
        assert events[t]["sign"] == "-1" and int(events[t]["C_upper"]) < 0
    H = F(int(events[72]["H12"]), 10**12)
    assert 0 < H < F(1, 20000)
    assert 120*H+720*H*H < F(11, 10000)
    assert sum(F(18**i, factorial(i)) for i in range(51)) > 60000000
    # Taylor remainder and coordinate flooring. The base argument has modulus <3.
    assert 21*3**41*2**85 < factorial(41)
    assert 2 < F(3, 2)**2
    assert F(1, 2**85)+F(3, 2*S) < F(1, 2**79)
    assert 72*16*8 == 9216
    e = F(1, 2**79)
    assert (1+e)*9216*4*e+2*e <= 9217*4*e
    assert 9216*4*e < F(1, 2**63)
    assert (1+F(1, 2**63))**2-1 < F(1, 2**61)
    point = F(100, 2**61)
    assert 72*point < F(1, NINE)
    assert 72*point*(100+point/2)+F(1, 2**61) < F(1, NINE)
    assert F(24, 25)**2 < F(15, 16) < 1


def bisect(freq, i):
    def signed_value(c):
        real = sum(re*x-im*y for (re, im), (x, y) in zip(freq, angles(c)))
        return F(real, 768*FIELD)

    low, high = [(342, 356), (632, 650)][i]
    ends = [F(low, 256), F(high, 256)]
    for _ in range(20):
        z = sum(ends)/2
        sign = signed_value(z) < 0
        ends[int(sign) ^ i] = z
    c = sum(ends)/2
    assert F(low, 256) < c < F(high, 256)
    return c, signed_value(c)


def upward(x):
    return -(x.numerator//-x.denominator)


def interval(c, integral, radius, delta, errors):
    _, ei, mass, mt = errors
    x, y = angles(c)[130]
    a, b = next(islice(power_series(0, -9, 4), 16, None))
    cosine = F(a*x-b*y, S*S)
    L = -integral-F(15, 16)*(1+cosine)
    allowance = ei+delta*mass+72*delta**2+radius*mt+2*radius+F(1100001, NINE)
    return -upward(SIX*(allowance-L)), upward(SIX*(allowance+L))


def classify(left, right):
    assert right >= left
    if right < 0:
        gap = F(1)
        label = "above"
    elif 2*left > 1:
        gap = (2*left-1)/(2*left)
        label = "above"
    elif left > 0 and 2*right < 1:
        gap = min(F(1), (1-2*right)/(2*right))
        label = "below"
    else:
        return ["unresolved", "", "", ""]
    h = gap/2
    assert 0 < h <= F(1, 2)
    length = (h*h-(h/2)**2)*min(abs(left), abs(right))**2
    assert length > 0
    maximum = max(-left, right)
    assert 4*24*(2+2*maximum) > 25*(1+4*maximum)
    for endpoint in [left, right]:
        for z in [h, h/2]:
            p = (1-z*z)*endpoint**2
            for sign in (1, -1):
                f = -1/(2*endpoint*(1+sign*z))
                assert 1+4*endpoint*f+4*p*f*f == 0
                assert (1+f > 0 if label == "above" else 1+f < 0)
    return [label, str(h), str(length), str(length*F(4, 15))]


def controls():
    for L, side in [(F(-1), "above"), (F(1, 4), "below"), (F(1), "above")]:
        assert classify(L, L)[0] == side
        q = 2*L**2
        assert F(1, 4)-L*L/(4*q) > 0
    # Count crossings of the positive real axis along the two vertical legs.
    for goal in (*range(-4, 0), *range(1, 5)):
        d = 1 if goal > 0 else -1
        corners = [(-d, -1), (d, -1), (d, 1), (-d, 1)]
        winding = 0
        for _ in range(abs(goal)):
            for (x0, y0), (x1, y1) in zip(corners, corners[1:]+corners[:1]):
                if x0 == x1 and x1 > 0:
                    winding += (y1-y0)//2
        assert winding == goal


def main(details):
    assumptions()
    controls()
    roots = list(table("roots"))
    windows = list(table("windows"))
    assert len(roots) == len(windows) == 2
    centers = [F(r["center"]) for r in roots]
    # Use the supplied candidates once. Below we check both against the full bisection.
    freq, products, errors, delta = reconstruct(centers)
    err = errors[0]+4*delta+F(121, NINE)
    if details:
        print("320 field bound, quadrature bounds J and I, overall error for J",
              *map(float, [delta, *errors[:2], err]))
    failures = []
    spans = []
    for i, tag in enumerate("ab"):
        c, value = bisect(freq, i)
        assert c == centers[i]
        radius = upward((err+abs(value))*NINE*100/47)
        d = F(radius, NINE)
        spans.append((c-d, c+d))
        lower, upper = interval(c, products[i], d, delta, errors)
        expected = [tag, str(c), str(radius), str(-upward(-value*NINE)), str(upward(err*NINE)),
                    str(lower), str(upper)]
        assert list(roots[i]) == "root center radius9 value9 error9 lower6 upper6".split()
        assert list(roots[i].values()) == expected
        cases = classify(F(lower, SIX), F(upper, SIX))
        assert list(windows[i]) == "root case h q_gap time_factor".split()
        assert list(windows[i].values()) == [tag, *cases]
        if radius >= 10000:
            failures.append("location "+tag)
        if upper-lower >= 20000:
            failures.append("width "+tag)
        if cases[0] == "unresolved":
            failures.append("sign "+tag)
        if details:
            print("320", tag, "center", float(c), "radius", float(d),
                  "L in", lower/SIX, upper/SIX, cases[0])
            if cases[0] != "unresolved":
                print("320 h, q gap and time factor", *[float(F(v)) for v in cases[1:]])
    certain, possible = [], []
    for i in range(1, 403):
        x = F(i, 128)
        if spans[0][0] <= x <= spans[1][1]:
            possible.append(i)
        if spans[0][1] < x < spans[1][0]:
            certain.append(i)
    if certain != possible:
        failures.append("unresolved grid points")
    if len(certain) != 146:
        failures.append("grid count")
    if details:
        print("320 certain opposite pairs", len(certain),
              "range", certain[:1], certain[-1:], "uncertain", sorted(set(possible)-set(certain)))
    # After scoring, require the single observed rejection and the exact certified range.
    assert failures == ["grid count"], failures
    assert certain == possible == list(range(175, 320))
    print("320 rejected the prediction of 146 opposite pairs. Found 145 at indices 175 through 319.")
    print("320 checked two roots and moving windows, 402 grid points and sign controls.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
