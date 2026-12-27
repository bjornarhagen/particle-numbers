"""Bound J and its slope on five arcs of the arrival circle."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor, lcm
from pathlib import Path

BASE = Path(__file__).resolve().parent
S = 1 << 80
Q = 1 << 96
MODES = range(-128, 129)
MULTIPLE = lcm(*range(1, 58))
D = factorial(40)*64**40
UNIT = 16*S*D*MULTIPLE*Q


def controls():
    def primitive(t):
        return t**3/3-t
    assert F(1414, 1000)**2 < 2
    assert F(1414, 1000)*(primitive(F(9, 5))-primitive(F(5, 4))) > F(939, 1000)
    assert F(25, 4)*(F(5, 4)**2-1)**2 > F(939, 1000)
    assert sum(F(5**i, factorial(i)) for i in range(20)) > 148
    assert F(4, 1024)+F(4*9, 5*148) < F(53, 1000)
    assert F(9, 5)*max(F(13, 16), F(9, 5)**2-F(13, 16)) < F(9, 2)
    assert F(12*1024+1, 1024**2) < F(1, 64)
    assert 769 < 28**2 and F(1610, 256) > F(44, 7)
    assert 1+128**2 < (64*F(201, 100))**2
    assert F(11, 4)**2 * F(100, 99) < 9
    assert 9*F(201, 100)**41/factorial(41) < F(1, 2**98)
    assert F(1, 2**98)+F(3, 2*Q) < F(1, 2**95)
    assert 128*1610 < 210000 < 2**18
    assert (1+F(1, 2**75))**3-1 < F(1, 2**73)
    assert 10000*128*10**9 < 2**73


def terms(a, b, den):
    """Taylor terms for exp((a+ib)/den), scaled by 40! den^40."""
    x, y = 1, 0
    for k in range(41):
        factor = factorial(40)//factorial(k)*den**(40-k)
        yield factor*x, factor*y
        x, y = a*x-b*y, a*y+b*x


def powers(series, divisor, size):
    a = sum(x for x, y in series)*Q//divisor
    b = sum(y for x, y in series)*Q//divisor
    x, y = Q, 0
    for i in range(size):
        yield x, y
        x, y = (x*a-y*b)//Q, (x*b+y*a)//Q


def moments(series):
    for p in range(17):
        x = y = 0
        for k, (a, b) in enumerate(series):
            multiplier = MULTIPLE//(1+p+k)
            x += a*multiplier
            y += b*multiplier
        yield x, y


def trajectory():
    csv.field_size_limit(1_000_000)
    for study, name, alias in (("156-persist", "steps", "steps156"),
                               ("168-scale", "propagation", "propagation")):
        source = BASE/(alias+".csv")
        if not source.exists():
            source = BASE.parent/study/(name+".csv")
        with source.open(newline="") as f:
            for row in csv.DictReader(f):
                if row.get("id", "2") == "2":
                    yield row


def coefficients():
    series = {n: list(terms(-1, -n, 64)) for n in MODES}
    kernels = {n: list(moments(series[n])) for n in MODES}
    phases = {n: powers(series[n], D, 320) for n in MODES}
    result = {n: (0, 0) for n in MODES}
    weighted = residual = mass = 0
    for j, row in enumerate(trajectory()):
        assert j+1 == int(row["step"])
        upper = F(int(row["upper"]), S*S)
        assert 0 <= upper <= 36
        weighted += F(64, 65)**j*(1+3*(upper+F(1, 64)))/16
        residual += int(row["integral"])
        flat = list(map(int, row["coefficients"].split()))
        assert len(flat) == 17*len(MODES)
        mass += sum(map(abs, flat))
        for i, n in enumerate(MODES):
            x = y = 0
            for coef, (re, im) in zip(flat[i::257], kernels[n]):
                x += coef*re
                y += coef*im
            a, b = next(phases[n])
            u, v = result[n]
            result[n] = u+x*a-y*b, v+x*b+y*a
    assert j == 319 and mass < 10000*16*S
    endpoint = 0
    for i, n in enumerate(MODES):
        a = flat[i::257]
        endpoint += (3+abs(n))*abs(sum(a))
        endpoint += 64*abs(sum(p*x for p, x in enumerate(a)))
    integral = F(residual, 16**2*S**3*lcm(*range(1, 50)))
    slope_error = 4*weighted/1024+112*integral+(72+F(endpoint, S))/148
    return result, slope_error


def sample():
    coeff, err = coefficients()
    angles = list(powers(list(terms(0, 1, 256)), factorial(40)*256**40, 128*1610+1))
    b2 = F(sum(n*n*(abs(x)+abs(y)) for n, (x, y) in coeff.items()), UNIT)
    raw, slopes = [], []
    for l in range(1611):
        x = y = 0
        for n, (u, v) in coeff.items():
            a, b = angles[l*abs(n)]
            if n < 0:
                b = -b
            x += a*u-b*v
            y -= n*(a*v+b*u)
        raw.append(F(x, UNIT*Q))
        slopes.append(F(y, UNIT*Q))
    print("Control unresolved at .060:", abs(raw[1538]) <= F(60, 1000))
    print("Derivative error below 5/4:", err < F(5, 4))
    return raw, slopes, b2, err


def table():
    raw, slopes, b2, err = sample()
    arcs = [(0, 342, "J", raw, 1), (342, 356, "-J'", slopes, -1),
            (356, 632, "-J", raw, -1), (632, 650, "J'", slopes, 1),
            (650, 1610, "J", raw, 1)]
    for start, end, label, readings, sign in arcs:
        minimum, pos = min((sign*readings[i], i) for i in range(start, end+1))
        allowance = F(2, 10**9)
        if readings is raw:
            allowance += F(53, 1000)+b2/(8*256**2)
        else:
            allowance += F(5, 4)+b2/512
        lo, cost = floor(minimum*10**6), ceil(allowance*10**6)
        yield (start, end, label, pos, lo, cost, lo-cost, ceil(b2*10**6), ceil(err*10**6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    with (BASE/"arcs.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("start end quantity index minimum allowance margin B2 derivative_error".split())
        writer.writerows(table())
