"""Prove a uniform time split for a reflected pair. Run python run.py 213."""
import csv
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def source(name, folder):
    path = HERE/(name+".py")
    if not path.is_file():
        path = HERE.parent/folder/path.name
    return run_path(str(path))


WAVE = source("packet", "203-packet")
LINEAR = source("perturb", "189-perturb")
S, UNIT, DEN = WAVE["S"], WAVE["UNIT"], WAVE["DEN"]
DELTA = F(1, 2**44)
assert (S, UNIT, DEN) == (LINEAR["S"], LINEAR["UNIT"], LINEAR["DEN"])
RADII = [1000, 2000, 4000, 10000, 32768]
SITES = {64: (F("3.94010"), F(".09333")), 68: (F("4.22032"), F(0))}


def center(data, tangent, step):
    t, y = SITES[step]
    s = 16*t-(step-1)
    unit = WAVE["trig"](y.numerator, y.denominator, 0)

    def at(rows, dt=False, dx=False):
        result = [F(0), F(0)]
        for j, row in enumerate(rows):
            factor = 16*j*s**(j-1) if dt else s**j
            x, z = WAVE["evaluate"](row, unit, dx=dx)
            result[0] += factor*x
            result[1] += factor*z
        scale = S*unit[-1]*(4 if dx else 1)
        return tuple(v/scale for v in result)
    field = at(data)
    v = at(data, dt=True)
    w = at(data, dx=True)
    padded = [[(0, 0)]*48+[(0, a) for a in row]+[(0, 0)]*48 for row in tangent]
    return field, v, w, at(padded)


def det(x, y):
    return x[0]*y[1]-x[1]*y[0]


def box(center, radius):
    return [(x-radius, x+radius) for x in center]


def area(x, y):
    values = [a*d-b*c for a in x[0] for b in x[1] for c in y[0] for d in y[1]]
    return min(values), max(values)


def ratio(x, y):
    values = [-a/b for a in x for b in y]
    return min(values), max(values)


def display(lo, hi):
    unit = 2**64
    return F(lo*unit//1, unit), F(ceil(hi*unit), unit)


def event(i, w, xi, measures, e, d, response):
    f, v, z, a = center(w, xi, i)
    det0 = det(v, z)
    assert det0 != 0
    inv = max(sum(map(abs, v)), sum(map(abs, z)))/abs(det0)
    residual = max(abs(det(f, z)), abs(det(v, f)))/abs(det0)
    tt, tx, xx = (F(value, S) for value in measures[2:])
    dt = F(16*sum(j*sum(map(abs, row)) for j, row in enumerate(xi)), S)
    dx = F(sum(abs(k*x) for row in xi for k, x in enumerate(row, -80)), 4*S)
    target = ((F("-.60"), F("-.25"), -1, F("-.4")) if i == 64 else
              (F("-.1"), F(".1"), F("-2.5"), F("-1.7")))
    for n in RADII:
        r = F(1, n)
        t, _ = SITES[i]
        assert i-1 < 16*(t-r) and 16*(t+r) < i
        dv = d+r*(256*tt+4*tx)
        dz = d+r*(4*tx+xx/16)
        da = 5*response+r*(dt+dx)
        l = inv*(dv+dz)
        spare = r*(1-l)-residual-inv*e
        v1, z1, a1 = box(v, dv), box(z, dz), box(a, da)
        denominator = area(v1, z1)
        metrics = [display(l, l)[1], display(spare, spare)[0], *display(*denominator)]
        if denominator[0] <= 0 <= denominator[1]:
            yield i, n, *metrics, *([""]*6), 0
            continue
        time = ratio(area(a1, z1), denominator)
        space = ratio(area(v1, a1), denominator)
        projected = [(F(0), F(0)), a1[1]]
        altered = ratio(area(projected, z1), denominator)
        lower, upper, left, right = target
        passed = (l < 1 and spare > 0 and lower < time[0] <= time[1] < upper
                  and left < space[0] <= space[1] < right)
        yield (i, n, *metrics, *display(*time), *display(*space),
               *display(*altered), int(passed))


def tangent(data, state, row, y):
    assert all(b == 0 for coeff in data for _, b in coeff)
    real = [[a for a, _ in coeff] for coeff in data]
    field, cost = LINEAR["build"](state, -1, *LINEAR["pairs"](real))
    total = sum(sum(map(abs, col)) for col in field)
    entry = F(cost, DEN)+42*F(row["position"], DEN)*F(total, S*16)
    next_y = LINEAR["step"](y, LINEAR["growth"](row), entry)
    pos = [sum(c) for c in zip(*field)]
    speed = [sum(i*v for i, v in enumerate(c)) for c in zip(*field)]
    return field, (pos, speed), (cost, total, next_y)


def comparisons(events):
    for step, n, l, left, lo, hi, a, b, x, y, q, r, good in events:
        if not good:
            continue
        if step == 64:
            # Intervals use the recorded outward rounding of the parent event.
            yield "left", step, n, -b, -a, x, y, "", "", "", int(-b > 0 and y < 0)
            yield "gap", step, n, -2*b, -2*a, "", "", "", "", "", int(-2*b > F(".5") and -2*a < F("1.2"))
            yield "imag_only", step, n, q, r, "", "", "", "", "", int(q > F("-.6") and r < F("-.25"))
        else:
            yield "center_time", step, n, 0, 0, "", "", "", "", "", int(a <= 0 <= b)


def run():
    steps, tangents, boxes, events, controls = [], [], [], [], []
    field = [(0, 0)]*257
    field[128] = S, 0
    speed = [(0, 0)]*257
    for sign in (-1, 1):
        speed[128+sign] = sign*S//16, 0
        speed[128+2*sign] = sign*5*S//128, 0
    state = LINEAR["initial"](-1)
    y = int(DELTA*UNIT)
    total = 0
    z = F(0)
    for i in range(1, 321):
        data, upper, lower, cost = WAVE["build"](field, speed)
        y = WAVE["propagate"](y, upper, lower, cost)
        total += cost
        e = 5*y*(DEN//UNIT)
        d = 596*e+e//4+28*total+int(DELTA*DEN)
        steps.append((i, upper, lower, cost, y, e, d))
        if 4096*y >= UNIT:
            print("213 Y bound failed at", i, flush=True)
            break
        coefficients = WAVE["norms"](data)
        if i <= 68:
            row = dict(upper=upper, lower=lower, position=e)
            xi, state, record = tangent(data, state, row, z)
            z = record[2]
            tangents.append((i, *record))
            if i in SITES:
                events.extend(event(i, data, xi, coefficients, F(e, DEN), F(d, DEN), z))
        orientation = {64: -1, 68: 1}.get(i, 0)
        for chart in range(4):
            boxes.append(WAVE["cover"](i, data, coefficients, e, d, chart, 0, 0, orientation))
        field, speed = WAVE["join"](data)
        done = False
        if i % 16 == 0:
            print("213 checked bounds through", i//16, flush=True)
            if i >= 208:
                end = WAVE["terminal"](field, speed)
                controls.append(("energy", i, 0, *end[:-1], "", "", "", end[-1]))
                done = bool(end[-1])
        if i in (66, 72) or done or i == 320:
            row = WAVE["polygon"](i, field, coefficients[-1], e)
            good = not row[4] and row[5] == (-2 if i == 66 else -1)
            controls.append(("polygon", i, 0, *row[1:], int(good)))
        if done:
            break
    controls.extend(comparisons(events))
    # The imported generator's directory need not be this study's directory.
    def write(name, header, rows):
        with (HERE/(name+".csv")).open("w", newline="") as stream:
            dest = csv.writer(stream, lineterminator="\n")
            dest.writerow(header.split())
            for row in rows:
                assert len(row) == len(header.split())
                dest.writerow(row)
    write("steps", "step upper lower integral Y128 position derivative", steps)
    write("tangent", "step integral total Y", tangents)
    write("boxes", "step start depth chart orientation visited excluded oriented unresolved "
                   "time_depth angle_depth", boxes)
    write("events", "step denominator Lipschitz spare det_lo det_hi dt_lo dt_hi dx_lo dx_hi "
                    "restricted_lo restricted_hi passed", events)
    write("controls", "kind step denominator a b c d e f g passed", controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
