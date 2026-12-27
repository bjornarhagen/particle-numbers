"""Independent verification with a position, speed and squared-field lift."""

import argparse
import csv
from fractions import Fraction as Q
from itertools import accumulate
from math import ceil, factorial
from operator import mul
from pathlib import Path

ROOT = Path(__file__).resolve().parent
J, L, D, K = 20, 10, 24, 16
S = 2**125
B = 2**272
LENGTH = 4*L+1
HALF = B//2
OFFSET = HALF*(B**LENGTH-1)//(B-1)
ZERO = [0]*(2*L+1)
EPSILON = Q(1, 10**6)
ROOT_GRID = 2**48


def weight(m):
    return (K+abs(m))**2


def size(values):
    return sum(weight(i)*abs(x) for i, x in enumerate(values, -(len(values)//2)))


def encode(values):
    assert len(values) == 2*L+1 and max(map(abs, values)) <= 4*S
    return sum(x << (272*j) for j, x in enumerate(values))


def multiply(a, b, i):
    left, right = max(i-D, 0), min(D, i)+1
    packed = sum(map(mul, a[left:right], reversed(b[left:right])))
    # Offset every signed base-B digit so the shifted coefficients are
    # ordinary nonnegative digits. A global bound excludes any carry.
    digits = (packed+OFFSET).to_bytes(34*LENGTH, "little")
    return [int.from_bytes(digits[j:j+34], "little")-HALF
            for j in range(0, len(digits), 34)]


def initial():
    # Multiply the two series in exp(iz) and exp(-iz) through
    # total degree L-1, then shift the resulting frequencies by one.
    amp = Q(3, 2000000)
    series = [amp**i/factorial(i) for i in range(L)]
    a = [Q(0)]*(2*L+1)
    for j in range(L):
        for i in range(L-j):
            a[L+1+i-j] += (-1)**j*series[i]*series[j]
    p = [(x*S)//1 for x in a]
    v = [(-5*x*S)//4 for x in a]
    delta = 2*amp*weight(1)/K**2
    assert delta < Q(1, 2)
    omitted = Q(9, 4)*2*Q(weight(1), K**2)*delta**L/factorial(L)
    rounding = 2*sum(weight(j) for j in range(-L, L+1))
    return p, v, ceil(S*omitted+Q(rounding, K**2))


def step(pos, vel):
    # A,Bv,Z below represent position, velocity and |position|^2.
    A, Bv, Z = [pos], [vel], []
    pa, cp, pv, pz = [], [], [], []
    amp = r0 = r1 = defect = 0
    for i in range(2*D+1):
        if i <= D:
            pa.append(encode(A[i]))
            cp.append(encode(A[i][::-1]))
            pv.append(encode(Bv[i]))
            amp += size(A[i])
        square = multiply(pa, cp, i)
        if i == 0:
            Z.append([x//S for x in square[L:3*L+1]])
        if i <= D:
            pz.append(encode(Z[i]))
            for m, x in enumerate(Z[i], L):
                square[m] -= S*x
        defect += size(square)
        mixed = multiply(pa, pz, i)
        current = A[i] if i <= D else ZERO
        speed = Bv[i] if i <= D else ZERO
        force = [-2*x for x in mixed]
        for j, (p, v) in enumerate(zip(current, speed)):
            force[j+L] += S*((2-8*(j-L)**2)*p-v)
        if i < D:
            unit = J*(i+1)
            q = multiply(pv, cp, i)
            Z.append([(q[j]+q[-1-j])//(unit*S) for j in range(L, 3*L+1)])
            A.append([x//unit for x in speed])
            Bv.append([x//(2*S*unit) for x in force[L:3*L+1]])
            r0 += size([v-unit*p for v, p in zip(speed, A[-1])])
            for j, value in enumerate(Bv[-1], L):
                force[j] -= 2*S*unit*value
        elif i == D:
            r0 += size(speed)
        r1 += size(force)
    maximum = Q(amp, K*K*S)
    defect0 = Q(r0, K*K*S)
    defect1 = Q(r1, 2*K*K*S*S)+maximum*Q(defect, K*K*S*S)
    return A, Bv, maximum, defect0, defect1


def horner(poly, x):
    value = 0
    for coeff in reversed(poly):
        value = value*x//ROOT_GRID+coeff
    return value


def strict(a, margin):
    assert abs(a) > margin
    return 1 if a > 0 else -1


def sign_on_unit_interval(poly, tolerance):
    # (1-r) times the partial sums times r^j, with endpoint term
    # r^d times the last sum, is a convex combination for 0 <= r <= 1.
    sums = list(accumulate(poly))
    if min(sums) > tolerance:
        return 1
    if max(sums) < -tolerance:
        return -1
    return 0


def fields(A, lo, hi, radius):
    subsets = [range(2*L+1), (L,), (L+1,), [j for j in range(2*L+1) if j not in (L, L+1)]]
    result = []
    for indices in subsets:
        # Directed interval Horner, including all terms throughout [lo,hi].
        x = y = 0
        for a in reversed(A):
            val = sum(a[j] for j in indices)
            x = val+min(x*lo, x*hi)//ROOT_GRID
            y = val-(-max(y*lo, y*hi)//ROOT_GRID)
        result.append((Q(x-radius, S), Q(y+radius, S)))
    return result


def peak(A, Bv, radius, defect, index):
    speed = list(map(sum, Bv))
    guard = 8*radius
    left = strict(speed[0], guard)
    right = strict(sum(speed), guard)
    if sign_on_unit_interval(speed, guard):
        assert left == right
        return None
    slope = [j*x for j, x in enumerate(speed) if j]
    derivative = [J*x for x in slope]
    direction = sign_on_unit_interval(derivative, 1100*radius+ceil(S*defect))
    assert direction != 0, ("velocity not resolved", index)
    if left == right:
        return None
    assert direction == right
    # Newton proposes a center. Only enclosures of speed at the two
    # outer points of the bracket are used as proof.
    r = ROOT_GRID//2
    for _ in range(9):
        dx = horner(speed, r)*ROOT_GRID//horner(slope, r)
        r = max(0, min(ROOT_GRID, r-dx))
    for j in range(49):
        lo = max(0, r-2**j)
        hi = min(ROOT_GRID, r+2**j)
        if min(left*horner(speed, lo), right*horner(speed, hi)) > guard+len(speed):
            break
    else:
        raise AssertionError("Missing root bracket")
    time = (Q(index*ROOT_GRID+lo, J*ROOT_GRID), Q(index*ROOT_GRID+hi, J*ROOT_GRID))
    values = fields(A, lo, hi, radius)
    x, y = values[0]
    assert x*y > 0
    return time, values, (x*direction < 0)


def solve():
    assert 16*S*S*(D+1)*(2*L+1) < HALF
    assert 4*K*K+5+3*(2+EPSILON)**2 <= 1100
    assert K <= 16 and Q(3, 10**6)*16 < Q(1, 4)
    pos, vel, radius = initial()
    peaks = []
    controls = []
    for i in range(16*J):
        A, Bv, mag, err0, err1 = step(pos, vel)
        assert mag <= 2
        z = (1+3*(mag+EPSILON)**2)/J
        assert 0 < z < 1
        radius = ceil((radius+S*(err0+err1)/J)/(1-z))
        assert radius < EPSILON*S, ("first exit", i, radius)
        event = peak(A, Bv, radius, err1, i)
        if event:
            peaks.append(event)
        pos = list(map(sum, zip(*A)))
        vel = list(map(sum, zip(*Bv)))
        if i+1 in (20, 80, 160, 240, 320):
            controls.append(((i+1)//J, fields([pos], 0, 0, radius)))
    return peaks, controls, Q(radius, S)


SCALE = 2**200


def frac(n, d=1):
    assert d > 0
    return n*SCALE//d, -(-n*SCALE//d)


def plus(*args):
    return sum(x[0] for x in args), sum(x[1] for x in args)


def times(a, b, *rest):
    values = [x*y for x in a for y in b]
    p = min(values)//SCALE, -(-max(values)//SCALE)
    return times(p, *rest) if rest else p


def arc(q):
    y = frac(0)
    for j in range(156):
        old, y = y, plus(y, frac((-1)**j, (2*j+1)*q**(2*j+1)))
    return y[0], old[1]


def divide(a, b):
    assert b[0] > 0
    return times(a, (SCALE**2//b[1], -(-SCALE**2//b[0])))


def exponential(y):
    assert 0 <= y[0] <= y[1] <= 14*SCALE
    val = term = frac(1)
    for j in range(1, 146 if y[1] > 4*SCALE else 92):
        term = times(term, y, frac(1, j))
        val = plus(val, term)
    # Tail bounded by another copy of the last term.
    return val[0], val[1]+term[1]


def decay(y):
    return divide(frac(1), exponential(y))


def threshold(T, j):
    # j=0 is the single full-lap marker. The others are the earlier reader.
    z = T if j == 0 else times(T, frac(2*j+1, 4*j))
    return tuple(Q(x, SCALE) for x in decay(z))


def down(interval, decimals):
    a, b = [(x*10**decimals)//1 for x in interval]
    assert a == b, ("rounding", interval, decimals)
    return a


def inside(interval, low, high):
    return Q(low) < interval[0] <= interval[1] < Q(high)


def square_interval(z):
    assert z[0]*z[1] > 0
    return tuple(sorted(x*x for x in z))


def higher(interval, limit):
    assert interval[0] > limit[1] or interval[1] < limit[0]
    return interval[0] > limit[1]


def assess(peaks, controls):
    T = times(frac(10), plus(arc(2), arc(3)))
    marker = threshold(T, 0)
    assert inside(marker, ".000388", ".000389")
    tests, checks, failures = [], [], []
    if len(peaks) != 9:
        failures.append(("number", len(peaks)))
    previous = Q(0)
    for j, (t, values, maximum) in enumerate(peaks, 1):
        assert t[0] > previous
        previous = t[1]
        f, mean, carrier, remaining = values
        light = square_interval(f)
        high = int(higher(light, marker)) if maximum else -1
        row = [j, down(t, 5), *(down(v, 7) for v in values), down(light, 8), high]
        tests.append(tuple(row))
        if high != int(j <= 8) or (-1)**j*f[0] < 0:
            failures.append(("peak", j))
        if j < 7:
            if higher(light, threshold(T, j)) != (j < 6):
                failures.append(("earlier", j))
            if j == 6:
                if not inside(light, ".007", ".01"):
                    failures.append("sixth below high gate")
            elif light[0] <= Q(1, 100):
                failures.append(("gate", j))
        if j == 8 and not inside(light, ".00149", ".00150"):
            failures.append("eighth height")
        if j == 9:
            if not (inside(light, ".000108", ".000109") and inside(t, "15.695", "15.696")):
                failures.append("ninth height or time")
            no_mean = tuple(x+y for x, y in zip(carrier, remaining))
            if not (inside(mean, ".010", ".014") and inside(carrier, "-.024", "-.021")
                    and inside(remaining, "-.0001", ".0001") and higher(square_interval(no_mean), marker)):
                failures.append("mean cancellation")
    for t, values in controls:
        checks.append((t, *(down(v, 7) for v in values)))
        if t in (12, 16):
            target = (".00064", ".00065") if t == 12 else (".0145", ".0147")
            if not inside(sorted(map(abs, values[1])), *target):
                failures.append(("mean size", t))
    return tests, checks, failures


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    events, samples, radius = solve()
    tests, checks, misses = assess(events, samples)
    rows = table("tests.csv", "j time field mean carrier other peak high", len(tests))
    controls = table("controls.csv", "time field mean carrier other", 5)
    assert list(rows) == tests
    assert len(checks) == 5 and list(controls) == checks
    if details:
        for row in tests:
            print("493 event", *row)
        for row in checks:
            print("493 control", *row)
        print("493 position error bound through 16", radius)
    print("493 verified full Fourier residual and", len(tests), "events plus 5 controls. Misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
