"""Exact direct convolution controls for the selected steps in study 156."""
from collections import defaultdict
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE if (HERE/"steps.csv").is_file() else HERE.parent/"156-persist"
SETTINGS = {1: (32, 10, 8, 48), 2: (128, 16, 16, 80)}
ONE = 2**128


def save(name, fields, data):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        for row in data:
            writer.writerow(row)


def read(name):
    csv.field_size_limit(1000000)
    with (SOURCE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def inequalities():
    # Coordinates in half units. A, radius squared and slopes in sixteenths.
    counts = defaultdict(lambda: [0, 0, 0])
    for a, b, c, d in product(range(-4, 5), repeat=4):
        r, s = 4*(a*a+b*b), 4*(c*c+d*d)
        left = ((53-r)*a-(53-s)*c)**2+((53-r)*b-(53-s)*d)**2
        delta = (a-c)**2+(b-d)**2
        low, high = min(r, s), max(r, s)
        entry = counts[r, s]
        entry[0] += 1
        entry[1] += int(left > max(53-low, 3*high-53)**2*delta)
        entry[2] += int(left > max(53-low, high-53)**2*delta)
    for key in sorted(counts):
        yield (*key, *counts[key])


def root(n):
    q = isqrt(n)
    return q+(q*q < n)


def ordinary(a, b, n):
    # Direct polynomial multiplication. The indices are (time, mode)
    # flattened into an array with a stride wide enough for the cubic.
    out = [0]*n
    for i, x in a:
        for j, y in b:
            out[i+j] += x*y
    return out


def slab(rows, k, p, h, S):
    width = 6*k+1
    fwd = [(i*width+j, x) for i, row in enumerate(rows) for j, x in enumerate(row) if x]
    rev = [(i*width+2*k-j, x) for i, row in enumerate(rows) for j, x in enumerate(row) if x]
    square = ordinary(fwd, rev, (2*p+1)*width)
    U = sum(map(abs, square))
    V = max(0, 2*square[2*k]-U)
    nonzero = [(i, x) for i, x in enumerate(square) if x]
    cube = ordinary(nonzero, fwd, (3*p+1)*width)
    total = short = narrow = failures = 0
    multiple = lcm(*range(1, 3*p+2))
    for j in range(3*p+1):
        error = [16*x for x in cube[j*width:(j+1)*width]]
        if j <= p:
            den = 16*h*h*S*S*(j+2)*(j+1)
            for i, m in enumerate(range(-k, k+1)):
                value = (m*m-16)*rows[j][i]
                if j+1 <= p:
                    value += 8*h*(j+1)*rows[j+1][i]
                z = i+2*k
                error[z] += value*S*S
                if j+2 <= p:
                    error[z] += den*rows[j+2][i]
                    failures += int(not -den < 2*error[z] <= den)
                    if j == m == 0:
                        mutated = int(not -den < 2*(error[z]+den) <= den)
        full = root(sum(x*x for x in error))*(multiple//(j+1))
        total += full
        if j <= p:
            short += full
        narrow += root(sum(x*x for x in error[2*k:4*k+1]))*(multiple//(j+1))
    return U, V, total, total-short, total-narrow, failures, mutated


def terminal(wave, speed, k, h, S):
    def split(values):
        c = [values[k]]+[values[k+m]+values[k-m] for m in range(1, k+1)]
        s = [0]+[values[k+m]-values[k-m] for m in range(1, k+1)]
        return c, s

    c, s = split(wave)
    u, v = split(speed)
    kinetic = F(h*h*(u[0]*u[0]+sum(x*x+y*y for x, y in zip(u, v))), 2*S*S)
    gradient = F(sum(m*m*(x*x+y*y) for m, (x, y) in enumerate(zip(c, s))), 32*S*S)
    coeff = [0]*(2*k+1)
    coeff[0] = 2*S*S
    for i in range(k+1):
        for j in range(k+1):
            coeff[i+j] -= c[i]*c[j]-s[i]*s[j]
            coeff[abs(i-j)] -= c[i]*c[j]+s[i]*s[j]
    potential = F(coeff[0]**2+sum(x*x for x in coeff), 16*S**4)
    J = kinetic+gradient+potential
    x = J*(1 << 160)
    sq = isqrt(int(x))
    sq += int(sq*sq < x)
    margin = abs(wave[k-1])-sum(abs(z) for i, z in enumerate(wave) if i != k-1)
    energy = F(88, 7)*(F(sq, 1 << 80)+F(6, 4096))**2
    return J*16*S**4, sq, margin, int(energy < F(".939")), int(margin > F(5*S, 4096))


def charge(y, upper, lower, integral, p, h, S):
    if upper > 36*S*S:
        return None
    B = max(F(53, 16)-F(lower, S*S)+F(1, 64), 3*F(upper, S*S)-F(209, 64))
    ratio = max(F(0), B/3-F(1, 4))/(8*h)
    if ratio >= 1:
        return None
    I = F(integral, 16*S**3*h*lcm(*range(1, 3*p+2)))
    return ceil((y+ONE*I)*((1+ratio)/(1-ratio))**4)


def audit():
    sizes = {}
    for row in read("steps"):
        sizes[int(row["id"])] = int(row["step"])
    targets = {(int(r["id"]), int(r["step"])):
               tuple(int(r[t]) for t in ("J", "root80", "margin", "energy", "dominance"))
               for r in read("targets")}
    slabs, ends = [], []
    index = 0
    for row in read("steps"):
        key, t = int(row["id"]), int(row["step"])
        if key != index:
            assert key == index+1
            index = key
            k, p, h, b = SETTINGS[key]
            S, y, tick = 2**b, 0, 0
            wave = [int(j == k)*S for j in range(2*k+1)]
            speed = [0]*(2*k+1)
            speed[k+1], speed[k-1] = S//h, -S//h
            speed[k+2], speed[k-2] = S//(2*h), -S//(2*h)
            selected = {1, *((j*sizes[key]+3)//4 for j in range(1, 5))}
        tick += 1
        assert tick == t
        values = list(map(int, row["coefficients"].split()))
        width = 2*k+1
        assert len(values) == (p+1)*width
        coeff = [values[j:j+width] for j in range(0, len(values), width)]
        assert coeff[:2] == [wave, speed]
        wave = list(map(sum, zip(*coeff)))
        speed = [sum(i*z for i, z in enumerate(col)) for col in zip(*coeff)]
        summary = tuple(int(row[tag]) for tag in ("upper", "lower", "integral"))
        y = charge(y, *summary, p, h, S)
        assert row["Y128"] == ("" if y is None else str(y))
        if t in selected:
            print("166 step", key, t, flush=True)
            actual = slab(coeff, k, p, h, S)
            slabs.append((key, t, *actual, int(actual[:3] == summary)))
        if t >= 8*h and t % h == 0 and y is not None and y*4096 < ONE:
            calc = terminal(wave, speed, k, h, S)
            ends.append((key, t, *calc, int(calc == targets.pop((key, t)))))
    assert not targets
    return slabs, ends


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("The audit requires assertions.")
    panels, checks = audit()
    save("slabs", "id step upper lower integral time_tail space_tail failures mutated match", panels)
    save("endpoints", "id step J root80 margin energy dominance match", checks)
    save("inequalities", "first16 second16 pairs failures tangent_failures", inequalities())
