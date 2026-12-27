"""Check a permanent winding certificate on a length 8pi wave."""
import csv
from fractions import Fraction as F
from math import ceil, isqrt, lcm
from pathlib import Path
import sys


if not __debug__:
    raise SystemExit("The proof checks require assertions.")
HERE = Path(__file__).resolve().parent
Q = 2**128


def data(file, labels):
    csv.field_size_limit(1_000_000)
    with (HERE/(file+".csv")).open(newline="") as source:
        rows = csv.reader(source)
        assert next(rows) == labels.split()
        for line in rows:
            assert len(line) == len(labels.split())
            yield line


def proof():
    m = F(3, 2)
    alpha = F(1, 4)
    pi = F(22, 7)
    assert 1/m**2+8*pi/m < 25
    a = F(5, 4096)
    assert a*(12+a) < F(1, 64)
    assert 1+alpha**2+m**2 == F(53, 16)
    assert 1+(alpha/m)**2+(12+a)**2/(2*m*m) < 36
    radius = F(19, 20)
    q = F(7071, 5000)
    assert q*q < 2
    assert q*(radius-radius**3/3) > F(939, 1000)
    cuts = [0, F(1, 2), F(4, 5), F(9, 10), radius]
    assert sum((y-x)/(1-y*y) for x, y in zip(cuts, cuts[1:])) < 3
    assert 6**2 > 4**2*2 and 2*q/3 > F(939, 1000)


def multiply(rows, k, degree):
    # One multiplication of the whole bivariate series by its conjugate,
    # then another by the field. The time stride accommodates all modes.
    stride = 6*k+1
    top = max(abs(z) for row in rows for z in row)
    bound = ((degree+1)*(2*k+1))**2*top**3
    width = (bound.bit_length()+9)//8
    mid = 2**(8*width-1)
    assert mid > bound and top > 0

    def pack(reverse):
        def unsigned(polarity):
            buf = bytearray()
            for row in rows:
                for x in reversed(row) if reverse else row:
                    buf.extend(max(polarity*x, 0).to_bytes(width, "little"))
                buf.extend(bytes((stride-len(row))*width))
            return int.from_bytes(buf, "little")
        return unsigned(1)-unsigned(-1)

    def unpack(x, count):
        bias = int.from_bytes(mid.to_bytes(width, "little")*count, "little")
        buf = (x+bias).to_bytes(width*count, "little")
        return [int.from_bytes(buf[i:i+width], "little")-mid
                for i in range(0, len(buf), width)]

    field = pack(False)
    squared = field*pack(True)
    pair = unpack(squared, (2*degree+1)*stride)
    cube = unpack(squared*field, (3*degree+1)*stride)
    return pair, cube


def full_bounds(rows, k, degree, rate, scale):
    stride = 6*k+1
    pair, cube = multiply(rows, k, degree)
    upper = sum(map(abs, pair))
    lower = max(0, 2*pair[2*k]-upper)
    error = [16*x for x in cube]
    for j, row in enumerate(rows):
        for m, x in enumerate(row, -k):
            pos = j*stride+m+3*k
            x *= scale**2
            error[pos] += (m*m-16)*x
            if j >= 1:
                error[pos-stride] += 8*j*rate*x
            if j >= 2:
                error[pos-2*stride] += 16*j*(j-1)*rate**2*x
    for j in range(2, degree+1):
        denom = 16*j*(j-1)*rate**2*scale**2
        start = (j-2)*stride+2*k
        assert all(-denom < 2*x <= denom for x in error[start:start+2*k+1])
    value = F(0)
    for j in range(3*degree+1):
        total = sum(x*x for x in error[j*stride:(j+1)*stride])
        bound = isqrt(total)
        value += F(bound+int(bound**2 < total), j+1)
    return upper, lower, value*lcm(*range(1, 3*degree+2))


def interval(y, summary, degree, rate, scale):
    upper, lower, integral = summary
    assert 0 <= lower <= upper and integral >= 0
    if upper > 36*scale**2:
        return "amplitude", None
    U, V = F(upper, scale**2), F(lower, scale**2)
    A = F(53, 16)
    B = max(A-V+F(1, 64), 3*(U+F(1, 64))-A)
    factor = max(F(0), B/3-F(1, 4))/(8*rate)
    if factor >= 1:
        return "growth", None
    I = F(integral, 16*scale**3*rate*lcm(*range(1, 3*degree+2)))
    next_y = ceil((F(y, Q)+I)*Q*((1+factor)/(1-factor))**4)
    return ("error" if next_y*4096 >= Q else "pass"), next_y


def terminal(wave, slope, k, rate, scale, detail):
    norm = [0]*(4*k+1)
    norm[2*k] = scale**2
    for i, a in enumerate(wave):
        for j, b in enumerate(wave):
            norm[2*k+i-j] -= a*b
    j = (sum(F(rate*x, scale)**2 for x in slope)
         +sum(F(m*x, 4*scale)**2 for m, x in enumerate(wave, -k))
         +sum(F(x, scale**2)**2 for x in norm)/2)
    low = isqrt(int(j*2**160))
    root = low+int(low**2 < j*2**160)
    energy = F(88, 7)*(F(root, 2**80)+F(6, 4096))**2
    margin = abs(wave[k-1])-sum(abs(x) for i, x in enumerate(wave) if i != k-1)
    sufficient = F(margin, scale) > F(5, 4096)
    if detail:
        print("terminal energy bound", float(energy), "margin", margin/scale)
    return j*16*scale**4, root, margin, int(energy < F(939, 1000)), int(sufficient)


def verify(full, details):
    proof()
    steps = data("steps", "id step upper lower integral Y128 coefficients")
    attempts = data("attempts", "id K degree rate bits input step status Y128")
    targets = data("targets", "id step J root80 margin energy dominance")
    trials = [(32, 10, 8, 48), (128, 16, 16, 80)]
    count = 0
    success = False
    checkpoints = {}
    perturbations = {}
    for number, params in enumerate(trials, 1):
        k, degree, rate, bits = params
        scale = 2**bits
        wave = [scale if m == 0 else 0 for m in range(-k, k+1)]
        v = {-2: -1, -1: -2, 1: 2, 2: 1}
        slope = [v.get(m, 0)*scale//(2*rate) for m in range(-k, k+1)]
        history = []
        y = 0

        def report(which, t, status, value):
            want = [number, *params, which, t, status, value if value is not None else ""]
            assert next(attempts) == list(map(str, want)), want
            if details:
                print("156", number, "initial", which, "step", t,
                      status, "Y", None if value is None else value/Q)

        for t in range(1, 24*rate+1):
            idx, tick, upper, lower, integral, energy, vector = next(steps)
            count += 1
            assert int(idx) == number and int(tick) == t
            width = 2*k+1
            flat = list(map(int, vector.split()))
            assert len(flat) == width*(degree+1) and max(map(abs, flat)) <= 16*scale
            rows = [flat[j:j+width] for j in range(0, len(flat), width)]
            assert rows[:2] == [wave, slope]
            wave = [sum(col) for col in zip(*rows)]
            slope = [sum(i*x for i, x in enumerate(col)) for col in zip(*rows)]
            bound = int(upper), int(lower), int(integral)
            if full:
                assert bound == full_bounds(rows, k, degree, rate, scale), (number, t)
                if t % rate == 0:
                    print("156 full trial and elapsed time", number, t//rate, flush=True)
            history.append(bound)
            reason, y = interval(y, bound, degree, rate, scale)
            assert energy == (str(y) if y is not None else "")
            if reason != "pass":
                report("exact", t, reason, y)
                break
            if t % rate == 0 and t//rate >= 8:
                if details:
                    print("156 case", number, "T", t//rate, "Y", y/Q)
                values = terminal(wave, slope, k, rate, scale, details)
                assert tuple(map(int, next(targets))) == (number, t, *values)
                checkpoints[number, t] = values
                if values[-2:] == (1, 1):
                    report("exact", t, "permanent", y)
                    success = True
                    break
        else:
            report("exact", 24*rate, "endpoint", y)
        if success:
            exact_y = y
            for power in (16, 24, 32, 40, 48, 56, 64, 72, 80):
                y = 2**(128-power)
                for j, entry in enumerate(history, 1):
                    reason, y = interval(y, entry, degree, rate, scale)
                    if reason != "pass":
                        break
                else:
                    reason = "permanent"
                report(power, j, reason, y)
                perturbations[power] = (j, reason, y)
            break
    for table in (steps, attempts, targets):
        assert next(table, None) is None
    print("156 checked", count, "steps", "with full residuals and radii" if full
          else "conditional on saved residuals and radii", "certificate found", success)
    assert success and number == 2 and t == 208, "Missing time-13 winding certificate"
    assert checkpoints[2, 160][-1] == 1, "Missing time-10 harmonic dominance"
    assert exact_y*40000 < Q, "Time-12 argument requires the tighter error bound"
    for power, (step, status, bound) in perturbations.items():
        if power >= 32:
            assert (step, status) == (208, "permanent"), (power, step, status)
            assert bound*40000 < Q, (power, bound)
        else:
            assert (step, status) == ({16: 24, 24: 130}[power], "error"), (power, step, status)
    # The guide uses the nondecreasing error bound for the time-12 argument.
    _, root, _, _, dominance = checkpoints[2, 192]
    assert dominance and F(88, 7)*(F(root, 2**80)+F(6, 40000))**2 < F(939, 1000)


if __name__ == "__main__":
    verify("--replay" in sys.argv, "--details" in sys.argv)
