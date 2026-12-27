"""Continuous ODE certificate with integer Taylor coefficients and exact events."""

import csv
from fractions import Fraction as Q
from math import factorial, isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"peaks600.csv"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"600-beats"/"tests.csv"
S = 10**56
U = 10000*S
DEN = 4*U*U*S
P = 32
NS = 10**9
SMALL = S//10**11


def targets():
    with SOURCE.open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == "a6 dk7 n t X Y velocity label margin".split()
        out = [(n, t, y, v) for a, d, n, t, x, y, v, label, margin
               in (map(int, row) for row in rows) if (a, d) == (100, 0)]
    assert len(out) == 512
    return out


def segment(state):
    # X and Z here are normalized individual displacements multiplied by S.
    x = [state[0], state[1]]+[0]*(P-1)
    z = [state[2], state[3]]+[0]*(P-1)
    r, s = [0]*(2*P+1), [0]*(2*P+1)
    residual = 0
    for j in range(3*P+1):
        if j <= 2*P:
            u = -2*U*x[j] if j <= P else 0
            v = -2*U*z[j] if j <= P else 0
            for i in range(max(0, j-P), min(P, j)+1):
                u -= x[i]*x[j-i]
                v -= z[i]*z[j-i]
            r[j], s[j] = 3*u-v, 4*v-2*u
            a, b = U*r[j], U*s[j]
        else:
            a = b = 0
        for i in range(max(0, j-2*P), min(j, P)+1):
            a += x[i]*r[j-i]
            b += z[i]*s[j-i]
        if j+2 <= P:
            scale = 64*U*U*(j+1)*(j+2)
            x[j+2] = (a+scale//2)//scale
            z[j+2] = (b+scale//2)//scale
            a -= x[j+2]*scale
            b -= z[j+2]*scale
        residual += 2*abs(a)+abs(b)
    nxt = (sum(x), sum(j*w for j, w in enumerate(x)),
           sum(z), sum(j*w for j, w in enumerate(z)))
    return nxt, x, z, residual


def evaluate(a, s):
    # Return the exact value at s / 10^9 as numerator, denominator.
    val, scale = a[-1], 1
    for c in reversed(a[:-1]):
        scale *= NS
        val = val*s+c*scale
    return val, scale


def derivative(a):
    return [j*x for j, x in enumerate(a) if j]


def event(i, x, z, n, peak):
    v = derivative([2*a+b for a, b in zip(x, z, strict=True)])
    end = sum(v)
    assert abs(end) > SMALL and (abs(v[0]) > SMALL if i else v[0] == 0)
    if abs(v[0]) > sum(map(abs, v[1:]))+SMALL:
        return 1, 0, 0
    curve = derivative(v)
    assert abs(curve[0]) > sum(map(abs, curve[1:]))+S//100
    if v[0] < 0 < end:
        return 0, 0, 1
    if v[0] >= 0 > end:
        assert peak is not None
        label, t, y, speed = peak
        assert label == n
        pos = 4*t-i*NS
        if i:
            assert 40 < pos < NS-40
            for side in (-1, 1):
                val, scale = evaluate(v, pos+side*40)
                assert -side*val > SMALL*scale
        else:
            assert t == 0
        ypoly = [a-b for a, b in zip(x, z, strict=True)]
        for terms, rate, reading in ((ypoly, 1, y), (derivative(ypoly), 4, speed)):
            val, scale = evaluate(terms, pos)
            assert abs(rate*NS*val-3*S*scale*reading) < 30*S*scale
        return 0, 1, 0
    return 0, 0, 0


def controls(peaks):
    state = 2*S, 0, -S, 0
    events = troughs = 0
    for block in range(73):
        defect = size = signed = maxima = minima = 0
        for i in range(block*176, (block+1)*176):
            state, x, z, residual = segment(state)
            defect = max(defect, residual)
            size = max(size, sum(map(abs, x)), sum(map(abs, z)))
            peak = peaks[events] if events < len(peaks) else None
            fixed, high, low = event(i, x, z, events, peak)
            events += high
            troughs += low
            signed += fixed
            maxima += high
            minima += low
        assert size <= 5*S and defect*10**22 < DEN
        row = (block, (defect*10**36+DEN-1)//DEN, (size+S-1)//S,
               signed, 176-signed, maxima, minima)
        if block % 12 == 0:
            print("block", row, "events", events, troughs, flush=True)
        yield row
    assert events == 512


def references():
    # One nominal rotation. The checker verifies every target directly
    # from a separate reduced-angle expansion.
    def arc(q):
        return sum(Q((-1)**i, (2*i+1)*q**(2*i+1)) for i in range(24))

    scale = 10**28
    pi = Q(round((16*arc(5)-4*arc(239))*scale), scale)
    w = Q(isqrt(5*scale*scale//2), scale)
    angle = 2*pi*(w-2)
    c = round(scale*sum((-1)**i*angle**(2*i)/factorial(2*i) for i in range(21)))
    s = round(scale*sum((-1)**i*angle**(2*i+1)/factorial(2*i+1) for i in range(20)))
    x, y = scale, 0
    for _ in range(512):
        yield round(Q(x*10**12, scale)), round(-w*y*10**12/scale)
        x, y = ((x*c-y*s+scale//2)//scale, (x*s+y*c+scale//2)//scale)


def rows(peaks):
    for (n, t, y, v), (a, b) in zip(peaks, references(), strict=True):
        radius = isqrt((1000*y-a)**2+2*(1000*v-b)**2//5)//1000+73
        yield n, t, y, v, a, b, radius


def save(name, header, data):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(data)
    print(name, len(data), data[0], data[-1])


if __name__ == "__main__":
    observations = targets()
    tests = list(rows(observations))
    checks = list(controls(observations))
    worst = max((row[-1], row[0]) for row in tests)
    print("deviation and index", worst, "disk pass", worst[0]+1050000 < 2170000)
    print("max defect", max(row[1] for row in checks), "max amplitude",
          max(row[2] for row in checks), "total counts", [sum(r[i] for r in checks)
                                                             for i in range(3, 7)])
    save("tests.csv", "n t9 Y9 V9 c12 v12 deviation9", tests)
    save("controls.csv", "block defect amplitude sign curved maxima minima", checks)
