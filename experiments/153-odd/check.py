"""Verify the saved space-time polynomials and terminal winding for 153."""
import csv
from fractions import Fraction
from math import ceil, isqrt
from pathlib import Path
import sys


if not __debug__:
    raise SystemExit("Checks require assertions.")
HERE = Path(__file__).resolve().parent
TRIALS = [(8, 6, 16, 24), (32, 12, 32, 64), (64, 14, 32, 72),
          (96, 16, 64, 80), (144, 18, 64, 88), (192, 20, 64, 96)]
Q = 2**128


def rows(name, headers):
    csv.field_size_limit(1_000_000)
    with (HERE/(name+".csv")).open(newline="") as source:
        reader = csv.reader(source)
        assert next(reader) == headers.split()
        for line in reader:
            assert len(line) == len(headers.split())
            yield tuple(line)


def cubic(a, k, degree):
    # Direct bivariate multiplication in a single integer. Leave enough
    # room in each time row for every spatial frequency of the product.
    stride = 6*k+1
    amplitude = max(abs(x) for row in a for x in row)
    size = ((degree+1)*(2*k+1))**2*amplitude**3
    width = (size.bit_length()+10)//8
    midpoint = 2**(width*8-1)
    assert midpoint > size

    def number(flip):
        def parts(sign):
            buf = bytearray()
            for row in a:
                for x in reversed(row) if flip else row:
                    buf.extend(max(0, sign*x).to_bytes(width, "little"))
                buf.extend(bytes(width*(stride-len(row))))
            return int.from_bytes(buf, "little")
        return parts(1)-parts(-1)

    count = stride*(3*degree+1)
    offset = int.from_bytes(midpoint.to_bytes(width, "little")*count, "little")
    u = number(False)
    cube = (u*u*number(True)+offset).to_bytes(width*count, "little")
    return [int.from_bytes(cube[i:i+width], "little")-midpoint
            for i in range(0, len(cube), width)]


def residual(a, k, degree, rate, scale):
    stride = 6*k+1
    error = [1000*x for x in cubic(a, k, degree)]
    for j, row in enumerate(a):
        for i, x in enumerate(row):
            m = i-k
            pos = j*stride+m+3*k
            x *= scale**2
            error[pos] += 1000*(m*m-1)*x
            if j >= 1:
                error[pos-stride] += 61*j*rate*x
            if j >= 2:
                error[pos-2*stride] += 1000*j*(j-1)*rate**2*x
    # Check nearest rounding independently of the driver's recurrence.
    for j in range(2, degree+1):
        denominator = 1000*j*(j-1)*rate**2*scale**2
        start = (j-2)*stride+2*k
        for x in error[start:start+2*k+1]:
            assert -denominator < 2*x <= denominator
    return sum(map(abs, error))


def value(c, k, a, b, n):
    # Multiply the Laurent polynomial by z^k to use Horner's rule.
    x, y, factor = c[-1], 0, 1
    for v in reversed(c[:-1]):
        factor *= n
        x, y = a*x-b*y+v*factor, a*y+b*x
    # Undo the shift with conjugate powers of z.
    for _ in range(k):
        x, y = a*x+b*y, a*y-b*x
        factor *= n
    return x, y, factor


def terminal(c, k, scale, p, details):
    deriv = sum(abs(m*x) for m, x in enumerate(c, -k))
    lower = None
    polygon = []
    for index in range(4*p):
        q, j = divmod(index, p)
        a, b, n = (p-j)*(p+j), 2*j*p, p*p+j*j
        for _ in range(q):
            a, b = -b, a
        assert a*a+b*b == n*n
        x, y, den = value(c, k, a, b, n)
        modulus2 = x*x+y*y
        if modulus2*1024*p*p <= (den*(64*deriv+p*scale))**2:
            return None
        floor = isqrt((modulus2 << 80)//(den*scale)**2)
        lower = min(lower, floor) if lower is not None else floor
        polygon.append((x, y))
    # Count crossings of the positive imaginary axis, including one
    # endpoint of each crossing interval. The arc bound excludes zero.
    winding = 0
    for j, (x, y) in enumerate(polygon):
        a, b = polygon[j-1]
        if (a < 0) != (x < 0):
            # Linear interpolation at real part zero has positive
            # imaginary part exactly when the following product is > 0.
            det = a*y-b*x
            assert det
            if det*(a-x) > 0:
                winding += 1 if x < 0 else -1
    left, right = polygon[0], polygon[2*p]
    assert left[1] == right[1] == 0
    assert bool(winding % 2) == (left[0]*right[0] < 0)
    if details:
        print("153 terminal axes", sum(c)/scale,
              sum((-1 if m % 2 else 1)*v for m, v in enumerate(c, -k))/scale,
              "winding", winding, "radius floor", lower/2**40,
              "derivative", deriv/scale)
    return winding, lower, deriv


def advance(y, bound, delta, rate, scale):
    if bound >= 8*rate:
        return None
    error = Fraction(delta, 1000*scale**3*rate)
    growth = 1-Fraction(bound, 8*rate)
    return ceil((y+Q*error)/growth)


def check(replay, details):
    steps = rows("steps", "id step residual cap energy128 coefficients")
    final = rows("endpoint", "id mode coefficient")
    attempts = rows("attempts", "id K degree rate bits input status steps points polygon floor40 derivative")
    total = 0
    success = False
    for trial, params in enumerate(TRIALS, 1):
        k, order, rate, bits = params
        scale = 2**bits
        width = 2*k+1
        end = rate*3//2
        trace = []

        def decision(which, why, when, p="", result=("", "", "")):
            ref = (trial, *params, which, why, when, p, *result)
            assert next(attempts) == tuple(map(str, ref)), ref
            if details:
                print("153 attempt", trial, which, why, when, p)

        y = 0
        position = [scale*int(m == 0) for m in range(-k, k+1)]
        initial = {-2: -2, -1: -5, 1: 5, 2: 2}
        speed = [scale*initial.get(m, 0)//(2*rate) for m in range(-k, k+1)]
        for t in range(1, end+1):
            idx, num, err, lip, printed, vector = next(steps)
            total += 1
            assert (int(idx), int(num)) == (trial, t)
            flat = list(map(int, vector.split()))
            assert len(flat) == width*(order+1) and max(map(abs, flat)) <= 16*scale
            a = [flat[i:i+width] for i in range(0, len(flat), width)]
            assert a[:2] == [position, speed]
            position = [sum(col) for col in zip(*a)]
            speed = [sum(j*x for j, x in enumerate(col)) for col in zip(*a)]
            radius = Fraction(sum(map(abs, flat)), scale)+Fraction(1, 32)
            bound = ceil(max(17, 3*radius**2-17))
            delta = int(err)
            assert int(lip) == bound and delta >= 0
            if replay:
                assert residual(a, k, order, rate, scale) == delta, (trial, t)
            trace.append((bound, delta))
            y = advance(y, bound, delta, rate, scale)
            assert printed == ("" if y is None else str(y))
            if y is None or 48*y >= Q:
                decision("exact", "growth" if y is None else "energy", t)
                break
        else:
            for m, v in enumerate(position, -k):
                assert tuple(map(int, next(final))) == (trial, m, v)
            if details:
                print("153 final Y", y/Q, "max step cap", max(v for v, _ in trace))
            for p in [256, 512, 1024, 2048]:
                result = terminal(position, k, scale, p, details)
                if result is None:
                    decision("exact", "angular", end, p)
                    continue
                decision("exact", "covered", end, p, result)
                for power in (8, 12, 16, 20, 24, 32, 48, 64):
                    y = 2**(128-power)
                    status = "covered"
                    for j, (bound, delta) in enumerate(trace, 1):
                        y = advance(y, bound, delta, rate, scale)
                        if y*48 >= Q:
                            status = "energy"
                            break
                    decision(power, status, j, p, result)
                    if details:
                        print("153 perturbed Y", power, y/Q)
                success = True
                break
        if success:
            break
    for remaining in (steps, attempts, final):
        assert next(remaining, None) is None
    print("153 verified", total, "steps", "with full residual" if replay else
          "conditional on stored residuals", "certificate found", success)


if __name__ == "__main__":
    check("--replay" in sys.argv, "--details" in sys.argv)
