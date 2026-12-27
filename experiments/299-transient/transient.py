"""Enclose pairs of incoming ray integrals for the unperturbed launch."""
import csv
from fractions import Fraction as F
from math import ceil, factorial, floor
from pathlib import Path

BASE = Path(__file__).resolve().parent
S = 1 << 64
MODES = range(-128, 129)


def times(a, b):
    x, y = a
    u, v = b
    return x*u-y*v, x*v+y*u


def powers(x, y, last):
    """Taylor sum for exp((x+i*y)/128), then rounded fixed-point powers."""
    denom = factorial(20)*128**20
    re = im = 0
    z = (1, 0)
    for k in range(21):
        weight = denom//(factorial(k)*128**k)
        re += weight*z[0]
        im += weight*z[1]
        z = times(z, (x, y))
    base = S*re//denom, S*im//denom
    p = (S, 0)
    yield p
    for _ in range(last):
        a, b = times(p, base)
        p = (a//S, b//S)
        yield p


def trajectory():
    for directory, stem, alias in (("156-persist", "steps", "steps156"),
                                   ("168-scale", "propagation", "propagation")):
        source = BASE/(alias+".csv")
        if not source.exists():
            source = BASE.parent/directory/(stem+".csv")
        with source.open(newline="") as f:
            for r in csv.DictReader(f):
                if r.get("id", "2") == "2":
                    yield int(r["step"]), list(map(int, r["coefficients"].split()))


def midpoint():
    oscillations = {n: powers(-1, -n, 639) for n in MODES}
    sums = {n: (0, 0) for n in MODES}
    mass = error = 0
    for step, coeff in trajectory():
        assert len(coeff) == 17*257
        for i, n in enumerate(MODES):
            b = abs(n)+1
            value = 0
            for p, a in enumerate(coeff[i::257]):
                value = 2*value+a
                error += abs(a)*(p*(p-1)*4096 + 128*p*b + b*b)
            mass += abs(value)
            next(oscillations[n])  # even exponent
            re, im = next(oscillations[n])
            x, y = sums[n]
            sums[n] = x+re*value, y+im*value
    assert step == 320 and mass < 10000 << 100
    d0 = F(error, 24 << 96)
    d1 = F(1, 1000) + F(sum(abs(n)*(abs(a)+abs(b)) for n, (a, b) in sums.items()), 1 << 164)
    return sums, d0, d1


def controls():
    assert sum(F(5**n, factorial(n)) for n in range(20)) > 148
    assert F(4, 1024)+F(8, 148) < F(59, 1000)
    assert 4*F(101, 100)**21/factorial(21)+F(2, S) < F(1, 2**59)
    assert 52000*2**40 < 2**57 and 128*10000*1000 < 2**40
    for q in (-1, 1):
        for m in range(-4, 5):
            sign = 1 if m >= 0 else -1
            x = -sign
            loop = [(x, 1)]
            for _ in range(abs(m)):
                for height in (-2, 2):
                    direction = sign if height < 0 else -sign
                    coefficient = q if direction == q else -q
                    speed = 1+coefficient*height**2
                    y = 1+height
                    assert y*height > 0 and speed*direction > 0
                    assert speed-coefficient*height**2 > 0
                    loop.append((x, y))
                    x += speed*F(2, abs(speed))
                    assert x == direction
                    loop.append((x, y))
            loop.append(loop[0])
            # Count oriented crossings of the positive real half-axis.
            winding = sum((1 if y < 0 else -1) for (x, y), (u, v) in zip(loop, loop[1:])
                          if x == u and x > 0 and y*v < 0)
            assert winding == m


def table():
    coeff, d0, d1 = midpoint()
    error = F(3, 50)+d0
    spatial = list(powers(0, 1, 402*128))
    for l in range(403):
        blocks = [0, 0]
        for n, (x, y) in coeff.items():
            a, b = spatial[l*abs(n)]
            blocks[n % 2] += x*a - y*(b if n >= 0 else -b)
        values = [F(blocks[0]+s*blocks[1], 1 << 228) for s in (1, -1)]
        limits = []
        for budget in (error, error+d1/256):
            for v in values:
                limits.extend([floor((v-budget)*10**6), ceil((v+budget)*10**6)])
        yield (l, *limits, ceil(10**6*d0), ceil(10**6*d1))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
    with (BASE/"rays.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow("l low high opposite_low opposite_high cell_low cell_high "
                        "opposite_cell_low opposite_cell_high D0 D1".split())
        writer.writerows(table())
