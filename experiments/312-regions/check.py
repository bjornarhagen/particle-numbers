"""Independently recover angular coefficients and certify the five sign tests."""
import argparse
import csv
from fractions import Fraction as F
from math import factorial, floor, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
BASE = 2**96
SCALE = 2**80
DEN = factorial(40)*64**40*lcm(*range(1, 58))
TOTAL = 16*SCALE*BASE*DEN


def inequalities():
    a, b = F(5, 4), F(9, 5)
    assert 25*(a*a-1)**2/4 > F(939, 1000)
    area = (b-a)*((b*b+b*a+a*a)/3-1)
    assert area > 0 and 2*area*area > F(939, 1000)**2
    assert b*(b*b-F(13, 16)) < F(9, 2) and b*F(13, 16) < F(9, 2)
    e5 = 1
    for k in range(19, 0, -1):
        e5 = 1+e5*F(5, k)
    assert e5 > 148 and F(1, 256)+4*b/148 < F(53, 1000)
    assert (12*1024+1)*64 < 1024**2 and 6*128+1 < 28**2
    assert 1610*7 > 44*256 and 1610*128 < 210000
    assert (1+128**2)*100**2 < (64*201)**2
    assert 9*201**41*2**98 < factorial(41)*100**41
    assert F(1, 4)+F(3, 2) < 2
    assert 210000*2**75 < 2**93
    assert (2**75+1)**3-2**225 < 2**152
    assert 128*10000*10**9 < 2**73


def exponential(a, b):
    # Horner for E(a+ib), using rational coordinates.
    u, v = F(1), F(0)
    for k in range(40, 0, -1):
        u, v = 1+(u*a-v*b)/k, (u*b+v*a)/k
    return u, v


def product(u, v):
    a, b = u
    c, d = v
    return (a*c-b*d) >> 96, (a*d+b*c) >> 96


def rounded(z):
    return tuple(floor(x*BASE) for x in z)


def kernels(n):
    a, b = F(-1, 64), F(-n, 64)
    u, v = exponential(a, b)
    re, im = F(1), F(0)
    for _ in range(41):
        re, im = a*re-b*im, b*re+a*im
    norm = a*a+b*b
    x, y = 0, 0
    for p in range(17):
        # z I_p = E(z) - 1_{p=0} - p I_{p-1} + z^41 / [40!(41+p)].
        factor = factorial(40)*(41+p)
        r, s = u-(p == 0)-p*x+re/factor, v-p*y+im/factor
        x, y = (a*r+b*s)/norm, (a*s-b*r)/norm
        assert (x*DEN).denominator == (y*DEN).denominator == 1
        yield int(x*DEN), int(y*DEN)


def records():
    csv.field_size_limit(1000000)
    for leaf, origin in (("steps156.csv", "156-persist/steps.csv"),
                         ("propagation.csv", "168-scale/propagation.csv")):
        path = ROOT/leaf
        if not path.is_file():
            path = ROOT.parent/origin
        with path.open(newline="") as f:
            for row in csv.DictReader(f):
                if "id" in row and int(row["id"]) != 2:
                    continue
                yield row


def reconstruct():
    freq = list(range(-128, 129))
    unit = {n: rounded(exponential(F(-1, 64), F(-n, 64))) for n in freq}
    phase = {n: (BASE, 0) for n in freq}
    data = {n: ([0]*17, [0]*17) for n in freq}
    weights = []
    residual = F(0)
    mass = 0
    for row in records():
        assert int(row["step"]) == 1+len(weights)
        upper = int(row["upper"])
        assert 0 <= upper <= 36*2**160
        weights.append(67*2**154+3*upper)
        residual += F(int(row["integral"]), 2**248*lcm(*range(1, 50)))
        vals = list(map(int, row["coefficients"].split()))
        assert len(vals) == 4369
        mass += sum(abs(x) for x in vals)
        for k, n in enumerate(freq):
            x, y = phase[n]
            u, v = data[n]
            for p in range(17):
                number = vals[257*p+k]
                u[p] += number*x
                v[p] += number*y
            phase[n] = product((x, y), unit[n])
    assert len(weights) == 320 and mass < 10000*2**84
    weighted = F(0)
    for weight in reversed(weights):
        weighted = F(weight, 2**164)+F(64, 65)*weighted
    boundary = 0
    for i, n in enumerate(freq):
        value = slope = 0
        for p in range(16, -1, -1):
            slope += value
            value += vals[p*257+i]
        boundary += (3+abs(n))*abs(value)+64*abs(slope)
    err = weighted/256+112*residual+(72+F(boundary, SCALE))/148
    sums = {}
    for n, (u, v) in data.items():
        re = im = 0
        for a, b, (c, d) in zip(u, v, kernels(n)):
            re += a*c-b*d
            im += b*c+a*d
        sums[n] = (re, im)
    return sums, err


def enclosures():
    coeff, err = reconstruct()
    increments = rounded(exponential(F(0), F(1, 256)))
    trig = [(BASE, 0)]
    for _ in range(1610*128):
        trig.append(product(trig[-1], increments))
    # Combine positive and negative harmonics before evaluating the circle.
    values = [coeff[0][0]*BASE]*1611
    slopes = [0]*1611
    curvature = 0
    for k in range(1, 129):
        a, b = coeff[k]
        c, d = coeff[-k]
        cosine, sine = a+c, d-b
        curvature += k*k*sum(map(abs, (a, b, c, d)))
        for i in range(1611):
            x, y = trig[k*i]
            values[i] += x*cosine+y*sine
            slopes[i] += k*(x*sine-y*cosine)
    return values, slopes, F(curvature, TOTAL), err


def up(x):
    return -((-x.numerator*10**6)//x.denominator)


def verify(details):
    inequalities()
    samples, derivatives, b2, err = enclosures()
    stationary = [0, 342, 356, 632, 650, 1610]
    names = ["J", "-J'", "-J", "J'", "J"]
    with (ROOT/"arcs.csv").open(newline="") as file:
        records = csv.reader(file)
        assert next(records) == ("start end quantity index minimum allowance "
                                 "margin B2 derivative_error").split()
        lines = list(records)
    assert len(lines) == len(names)
    passed = err < F(5, 4)
    for j, label in enumerate(names):
        i, stop = stationary[j:j+2]
        row = lines[j]
        assert row[:3] == [str(i), str(stop), label]
        data = derivatives if label.endswith("'") else samples
        if data is derivatives:
            fee = F(5, 4)+b2/512
        else:
            fee = F(53, 1000)+b2/2**19
        signed = data[i:stop+1]
        if label.startswith("-"):
            signed = [-v for v in signed]
        worst = min(signed)
        index = i+signed.index(worst)
        value = worst*10**6//(TOTAL*BASE)
        budget = up(fee+F(1, 500000000))
        margin = value-budget
        assert list(map(int, row[3:])) == [index, value, budget, margin, up(b2), up(err)]
        passed &= margin > 0
        if details:
            print(label, i, stop, "minimum at", index, "margin in millionths", margin)
    if details:
        print("B2 and derivative error upper bounds in millionths", up(b2), up(err))
        print("control at 1538/256", float(F(samples[1538], TOTAL*BASE)))
    unresolved = abs(samples[1538])*100 <= 6*TOTAL*BASE
    print("312 checked five arcs. All positive with slope error below 5/4:", passed)
    print("Control unresolved at .060:", unresolved)
    assert err < F(5, 4), "The slope allowances require an error below 5/4."
    assert passed, "A sign or slope margin failed on at least one arc."
    assert unresolved, "The .060 control should leave index 1538 unresolved."


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
