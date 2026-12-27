"""Certify the discrete wave from exact launch through all later time."""
import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import isqrt
from pathlib import Path

import protect


HERE = Path(__file__).resolve().parent
CASES = {
    "A": (0, 1, 6, 10, 12, 19),
    "B": (0, 6, 7, 12, 16, 25),
    "C": (0, 2, 5, 12, 20, 23),
    "D": (0, 2, 5, 9, 12, 21),
}
L, H, D, GAMMA = 216, F(1, 16), F(1, 40), F(3, 50)
CELLS, STEPS = 128, 6000
UNIT = 1 << 40
PROFILE = "case bits tick cap energy_bits safe_bits next_chord_units"
PATCH = "case bits tick site positive negative unresolved depth ax ay bx by cx cy dx dy"
TRIAL = ("case bits ticks peak_cap safe_bits candidates positive negative unresolved "
         "last_tick winding energy error certified "+protect.PROOF)
CONTROL = "case bits tick safe_bits first_defect mirrored_winding mirrored_ok"
STATE = "case side real imag"


def sqrt_up(x):
    a, b = x.numerator, x.denominator
    z = isqrt(a//b)
    return z+(a > b*z*z)


def signed_root(x, divisor, scale):
    # Round x*scale/sqrt(divisor) to nearest. A tie rounds up.
    squared = (x*scale)**2/divisor
    a, b = squared.numerator, squared.denominator
    k = isqrt(a//b)
    c = 4*a-b*(2*k+1)**2
    return k+(c >= 0) if x >= 0 else -(k+(c > 0))


@lru_cache(None)
def block(p):
    x = [F(2*j+1, CELLS) for j in range(CELLS)]
    times = [min(t, 2-t) for t in x]
    pulse = [t**3*(10-15*t+6*t*t) for t in times]
    density = F(2, 9)
    mu = density*sum(pulse)/CELLS
    var = density*sum(t*t for t in pulse)/CELLS-mu*mu
    factor = -D*(1+GAMMA*D/2)*F(11, 5)
    def older(v):
        return signed_root(factor*(v-mu), var, 1 << p)
    return [older(0)]*CELLS, list(map(older, pulse))


def initial(marks, bits):
    arms = block(bits)
    older = [v for i in range(27) for v in arms[int(i in marks)]]
    ones = [1 << bits]*len(older)
    return (ones, older), (ones, [0]*len(older))


def advance(b, u, previous, precision, next_precision):
    # Store the current layer in units of 2^(-precision). Only the
    # old layer may have one EXTRA bit. Its coefficient 7994 is even.
    a, c = b
    x, y = u
    n = len(x)
    shift = 2*precision
    prior = 7994 >> (previous-precision)
    divisor = 8006 << (precision-next_precision)
    bias = divisor//2
    X, Y = [0]*n, [0]*n
    peak = 0
    for i in range(n):
        j = i+1 if i+1 < n else 0
        r, s = x[i], y[i]
        sq = r*r+s*s
        if sq > peak:
            peak = sq
        weight = -5*sq
        R = 13445*r+1280*(x[i-1]+x[j])-prior*a[i]
        I = 13445*s+1280*(y[i-1]+y[j])-prior*c[i]
        X[i] = (R+((weight*r) >> shift)+bias)//divisor
        Y[i] = (I+((weight*s) >> shift)+bias)//divisor
    cap = 1-((-peak) >> (shift-16))
    return (X, Y), cap


@lru_cache(None)
def factors(lam):
    a = 1-(D/H)**2-D**2*lam/4
    U2 = F(1, lam)+D**2/(4*a)
    growth = sqrt_up(UNIT**2*D**2*U2/a)
    position = sqrt_up(UNIT**2*2*U2/H)
    source = sqrt_up((1+D*GAMMA/2)**2*L/(4*a*D**2))
    return a, growth, position, source


def level(i):
    return 6 if i < 800 else 4 if i < 1600 else 2


def rescale(bound, old, new):
    if old == new:
        return bound
    a = factors(old)[0]
    ratio = sqrt_up(UNIT**2*(1+D*D*(old-new)/(4*a)))
    return -((-bound*ratio) >> 40)


def margin(bound, precision, lam):
    scaled = bound*factors(lam)[2]
    return precision+40-(scaled-1).bit_length()


def propagate(bound, cap, lam, drop):
    _, growth, _, source = factors(lam)
    B16 = max((1+lam) << 16, 3*cap-((1+lam) << 16))
    ratio = (1 << 56)+growth*B16
    return -((-bound*ratio) >> (56+drop))+source


def separated(points, error):
    directions = [(1, 0), (-1, 0), (0, 1), (0, -1), *points]
    for (x, y), (u, v) in combinations(points, 2):
        directions.append((v-y, x-u))
        directions.append((y-v, u-x))
    for a, b in directions:
        edge = error*(abs(a)+abs(b))
        if all(x*a+y*b > edge for x, y in points):
            return True
    return False


def oriented(p, q, error):
    a, b = p
    c, d = q
    det = a*d-b*c
    slack = error*(abs(a)+abs(b)+abs(c)+abs(d)+2*error)
    return int(det > slack)-int(det < -slack)


def classify(points, error=2, depth=0):
    if separated(points, error):
        return 0, 0, 0, depth
    sides = [(x-a, y-b) for (a, b), (x, y) in zip(points, points[1:]+points[:1])]
    signs = {oriented(points[i-1], points[i], error) for i in range(4)}
    signs.update(oriented(sides[i-1], sides[i], 2*error) for i in range(4))
    if signs == {1}:
        return 1, 0, 0, depth
    if signs == {-1}:
        return 0, 1, 0, depth
    if depth == 8:
        return 0, 0, 1, depth
    # Each child uses one new integer unit equal to a quarter of the old one.
    center = tuple(map(sum, zip(*points)))
    mid = [(2*(x+a), 2*(y+b)) for (a, b), (x, y) in zip(points, points[1:]+points[:1])]
    out = []
    for i, (x, y) in enumerate(points):
        child = [(4*x, 4*y), mid[i], center, mid[i-1]]
        out.append(classify(child, 4*error, depth+1))
    p, m, unresolved, levels = zip(*out)
    return sum(p), sum(m), sum(unresolved), max(levels)


def candidates(before, after):
    x, y = before
    r, s = after
    low = 1 << 64
    edge = 1 << 32
    found = []
    for i in range(len(x)):
        if ((r[i] > edge and r[i-1] > edge) or (r[i] < -edge and r[i-1] < -edge) or
            (s[i] > edge and s[i-1] > edge) or (s[i] < -edge and s[i-1] < -edge)):
            pass
        else:
            a, b, u, v = r[i-1], s[i-1], r[i], s[i]
            sq = min(a*a+b*b, u*u+v*v)
            if a*u+b*v < sq:
                sq = (a*v-b*u)**2//((a-u)**2+(b-v)**2)
            low = min(low, sq)
        if ((x[i] > 2 and x[i-1] > 2 and r[i] > 2 and r[i-1] > 2) or
            (x[i] < -2 and x[i-1] < -2 and r[i] < -2 and r[i-1] < -2) or
            (y[i] > 2 and y[i-1] > 2 and s[i] > 2 and s[i-1] > 2) or
            (y[i] < -2 and y[i-1] < -2 and s[i] < -2 and s[i-1] < -2)):
            continue
        points = [(x[i-1], y[i-1]), (r[i-1], s[i-1]), (r[i], s[i]), (x[i], y[i])]
        found.append(((i-1) % len(x), points))
    return found, max(0, isqrt(low)-3)


def coarse(layer, precision):
    return tuple([v >> (precision-40) for v in channel] for channel in layer)


def nearest(layer, precision):
    shift = precision-40
    half = 1 << (shift-1)
    return [((x+half) >> shift, (y+half) >> shift) for x, y in zip(*layer)]


def certify(old, current):
    wind, lower, H0, error = protect.box(L, H, D, old, current)
    decision = protect.proof(L, H, D, GAMMA, wind, H0+error, lower)
    return wind, H0, error, int(lower > 0 and any(decision[-2:])), *decision


def precision(bits, i):
    return bits-max(0, i)//5 if bits > 128 else bits


def trajectory(name, bits):
    b, u = initial(CASES[name], bits)
    coarse_u = coarse(u, bits)
    bound = sqrt_up(F(L, 8*D**2))
    worst, defect = bits, 0
    profile, cells = [], []
    for i in range(STEPS+1):
        prev, p, after = (precision(bits, i+t) for t in (-1, 0, 1))
        lam = level(i)
        bound = rescale(bound, level(i-1), lam)
        room = margin(bound, p, lam)
        worst = min(worst, room)
        if room < 80 or i == STEPS:
            break
        nxt, cap = advance(b, u, prev, p, after)
        if cap >= 256 << 16:
            raise ArithmeticError("Amplitude ceiling too high")
        if not i:
            # Residual at step one, holding the rounded initial pair fixed.
            defect = max(abs(8006*new+7994*old) for new, old in zip(nxt[1], b[1]))
        bound = propagate(bound, cap, lam, p-after)
        if bits > 128:
            coarse_v = coarse(nxt, after)
            found, chord = candidates(coarse_u, coarse_v)
            profile.append((name, bits, i, cap, bound.bit_length(), room, chord))
            for j, points in found:
                cells.append((name, bits, i+1, j, *classify(points),
                              *(v for point in points for v in point)))
            coarse_u = coarse_v
        b, u = u, nxt
        if bits > 128 and (i+1) % 1000 == 0:
            print(name, bits, "tick", i+1, "safe bits so far", worst, flush=True)
    control = (name, bits, i, worst, defect)
    if bits == 128 or i != STEPS or worst < 80:
        return (*control, "", ""), None
    previous, current = nearest(b, prev), nearest(u, p)
    result = certify(previous, current)
    reflected = certify(previous[::-1], current[::-1])
    control += (reflected[0], reflected[3])
    counts = [sum(row[k] for row in cells) for k in (4, 5, 6)]
    last = max((row[2] for row in cells if row[4] or row[5]), default=0)
    peak = max(row[3] for row in profile)
    row = (name, bits, i, peak, worst, len(cells), *counts, last, *result)
    states = [(name, label, *(" ".join(map(str, channel)) for channel in zip(*data)))
              for label, data in (("old", previous), ("current", current))]
    return control, (row, profile, states, cells)


def save(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            assert len(row) == len(header.split())
            writer.writerow(row)


def main():
    controls = []
    output = [], [], [], []
    for name in CASES:
        for bits in (128, 1536, 2048, 2560):
            control, values = trajectory(name, bits)
            controls.append(control)
            if values is not None:
                row, *tables = values
                output[0].append(row)
                for rows, data in zip(output[1:], tables, strict=True):
                    rows.extend(data)
                print("119", name, "checkpoint", row[:14], flush=True)
                break
        else:
            print("119", name, "no valid enclosure", flush=True)
    save("trials", TRIAL, output[0])
    save("envelope", PROFILE, output[1])
    save("states", STATE, output[2])
    save("patches", PATCH, output[3])
    save("controls", CONTROL, controls)


if __name__ == "__main__":
    main()
