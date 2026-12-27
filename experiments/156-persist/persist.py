"""Construct a rigorous permanent turn from two imaginary velocity harmonics."""
import csv
from math import isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
SCHEDULE = ((32, 10, 8, 48), (128, 16, 16, 80))
POWERS = range(16, 81, 8)
UNIT = 1 << 128


def write(name, fields, data):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(fields.split())
        out.writerows(data)


def root(x):
    return isqrt(x-1)+1 if x else 0


def launch(k, rate, scale):
    wave, slope = [0]*(2*k+1), [0]*(2*k+1)
    wave[k] = scale
    for m in (1, 2):
        slope[k+m] = scale//(m*rate)
        slope[k-m] = -slope[k+m]
    return wave, slope


def join(rows):
    displacement = list(map(sum, zip(*rows)))
    slope = [sum(i*x for i, x in enumerate(col)) for col in zip(*rows)]
    return displacement, slope


def build(k, order, rate, scale, wave, slope):
    """One polynomial with a complete residual and squared modulus bounds."""
    cap = 16*scale
    size = cap**3*((order+1)*(2*k+1))**2
    width = (size.bit_length()+8)//8
    base = 1 << (width*8)
    half = (base//2).to_bytes(width, "little")
    pair_bias = int.from_bytes(half*(4*k+1), "little")
    triple_bias = int.from_bytes(half*(6*k+1), "little")
    front, back, square, rows = [], [], [], []

    def register(row):
        assert len(row) == 2*k+1 and max(map(abs, row)) <= cap
        front.append(sum(z << (8*width*i) for i, z in enumerate(row)))
        back.append(sum(z << (8*width*i) for i, z in enumerate(reversed(row))))
        rows.append(row)

    def unpack(x, bias, count):
        digits = (x+bias).to_bytes(width*count, "little")
        return [int.from_bytes(digits[t:t+width], "little")-base//2
                for t in range(0, len(digits), width)]

    register(wave)
    register(slope)
    multiple = lcm(*range(1, 3*order+2))
    upper = integral = 0
    for j in range(3*order+1):
        if j <= 2*order:
            pair = sum(front[i]*back[j-i] for i in range(max(0, j-order), min(j, order)+1))
            square.append(pair)
            digits = unpack(pair, pair_bias, 4*k+1)
            if j == 0:
                center = digits[2*k]
            upper += sum(map(abs, digits))
        cube = sum(front[i]*square[j-i] for i in range(max(0, j-2*order), min(j, order)+1))
        residual = [16*x for x in unpack(cube, triple_bias, 6*k+1)]
        if j <= order:
            newrow = []
            den = 16*rate**2*(j+2)*(j+1)*scale**2
            for i, m in enumerate(range(-k, k+1)):
                pos = i+2*k
                linear = (m*m-16)*rows[j][i]
                if j < order:
                    linear += 8*rate*(j+1)*rows[j+1][i]
                residual[pos] += scale**2*linear
                if j+2 <= order:
                    v = (den//2-residual[pos])//den
                    residual[pos] += den*v
                    newrow.append(v)
            if newrow:
                register(newrow)
        integral += root(sum(x*x for x in residual))*(multiple//(j+1))
    lower = max(0, 2*center-upper)
    return rows, (upper, lower, integral)


def advance(y, bound, rate, scale, multiple):
    upper, lower, integral = bound
    if upper > 36*scale**2:
        return "amplitude", None
    # lambda in units of 1/(192 S^2).
    growth = max(0, 165*scale**2-64*lower, 192*upper-257*scale**2)
    limit = 1536*rate*scale**2
    if growth >= limit:
        return "growth", None
    den = 16*scale**3*rate*multiple
    y = -(-((den*y+UNIT*integral)*(limit+growth)**4)//(den*(limit-growth)**4))
    return ("error" if y*4096 >= UNIT else "pass"), y


def target(k, rate, scale, wave, slope):
    # 16 S^4 times the normalized energy J.
    kinetic = 16*rate**2*sum(x*x for x in slope)
    gradient = sum(((i-k)*x)**2 for i, x in enumerate(wave))
    potential = 0
    for shift in range(2*k+1):
        z = sum(x*y for x, y in zip(wave, wave[shift:]))
        potential += (scale**2-z)**2 if not shift else 2*z*z
    j = scale**2*(kinetic+gradient)+8*potential
    root80 = (root(j << 160)+4*scale**2-1)//(4*scale**2)
    margin = 2*abs(wave[k-1])-sum(map(abs, wave))
    energy = 88000*(root80+(6 << 68))**2 < 939*7*(1 << 160)
    dominance = 4096*margin > 5*scale
    return j, root80, margin, int(energy), int(dominance)


def conduct():
    attempts, steps, targets = [], [], []
    for number, params in enumerate(SCHEDULE, 1):
        k, order, rate, bits = params
        scale = 1 << bits
        multiple = lcm(*range(1, 3*order+2))
        wave, slope = launch(k, rate, scale)
        y = 0
        history = []
        prefix = (number, *params)
        print("156 starting", number, params, flush=True)
        for tick in range(1, 24*rate+1):
            rows, bound = build(k, order, rate, scale, wave, slope)
            history.append(bound)
            status, y = advance(y, bound, rate, scale, multiple)
            field = " ".join(str(x) for row in rows for x in row)
            steps.append((number, tick, *bound, y, field))
            if status != "pass":
                attempts.append((*prefix, "exact", tick, status, y))
                print("156 trial", number, "failure", tick, status, flush=True)
                break
            wave, slope = join(rows)
            if tick >= 8*rate and tick % rate == 0:
                values = target(k, rate, scale, wave, slope)
                targets.append((number, tick, *values))
                print("156 trial", number, "candidate", tick//rate,
                      "passed energy and dominance", *values[-2:], flush=True)
                if all(values[-2:]):
                    attempts.append((*prefix, "exact", tick, "permanent", y))
                    for power in POWERS:
                        y = UNIT >> power
                        for t, b in enumerate(history, 1):
                            label, y = advance(y, b, rate, scale, multiple)
                            if label != "pass":
                                break
                        else:
                            label = "permanent"
                        attempts.append((*prefix, power, t, label, y))
                    return attempts, steps, targets
        else:
            attempts.append((*prefix, "exact", tick, "endpoint", y))
    return attempts, steps, targets


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("The coefficient bounds require assertions.")
    summary, slabs, terminal = conduct()
    write("attempts", "id K degree rate bits input step status Y128", summary)
    write("steps", "id step upper lower integral Y128 coefficients", slabs)
    write("targets", "id step J root80 margin energy dominance", terminal)
