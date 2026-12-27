"""Audit the global critical launch. Pass --replay for the complete finite test."""
import argparse
import csv
from fractions import Fraction as R
from functools import lru_cache
from math import ceil, factorial, floor, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
S, UNIT = 1 << 80, 1 << 128
DEN = 16*S**3*16*lcm(*range(1, 50))


def resource(local, study, source):
    path = HERE/local
    return path if path.exists() else HERE.parent/study/source


def records(filename, names):
    with (HERE/filename).open(newline="") as stream:
        table = csv.DictReader(stream)
        assert table.fieldnames == names.split()
        for line in table:
            assert None not in line.values() and None not in line
            yield line


def inputs(terminal):
    source = resource("bounds246.csv", "246-critical", "bounds.csv")
    with source.open(newline="") as file:
        rows = list(csv.DictReader(file))
    bounds = {r["name"]: (R(int(r["lo80"]), S), R(int(r["hi80"]), S)) for r in rows}
    assert len(rows) == len(bounds) and all(lo <= hi for lo, hi in bounds.values())
    assert bounds["s_left"][0] > 0 > bounds["s_right"][1]
    assert max(bounds[k][1] for k in ("v", "D", "H")) < 0
    assert min(bounds[k][0] for k in ("A", "B")) > 0
    first, last = bounds["T_star"]
    assert 70 < first*16 <= last*16 < R(141, 2)
    lo, hi = bounds["b_star"]
    mid = (lo+hi)/2
    k = floor(mid*2**48)
    center = R(k+(mid-k*R(1, 2**48) >= R(1, 2**49)), 2**48)
    width = max(center-lo, hi-center)
    assert center-width <= lo <= hi <= center+width
    assert (width*UNIT).denominator == 1
    for name, value in zip(("lo", "hi", "first", "last", "center", "eta"),
                           (lo, hi, first, last, center, width)):
        assert terminal.pop(name) == (value, "")
    return center, width


def sums(poly):
    moments = {}
    for dt in range(3):
        for dx in range(5-dt):
            total = sum(factorial(j)//factorial(j-dt)*sum(
                abs(v*l**dx) for l, v in enumerate(poly[j], -128))
                        for j in range(dt, 17))
            moments[dt, dx] = R(total*16**dt, 4**dx*S)
    return moments


def candidates(center):
    build = run_path(str(resource("persist.py", "156-persist", "persist.py")))["build"]
    test = run_path(str(resource("replay156.py", "156-persist", "check.py")))
    pos = [int(k == 0)*S for k in range(-128, 129)]
    assert (center*S/32).denominator == 1
    v = int(center*S/32)
    inputs = {-2: -v, -1: -S//16, 1: S//16, 2: v}
    speed = [inputs.get(k, 0) for k in range(-128, 129)]
    for count in range(208):
        poly = build(128, 16, 16, S, pos.copy(), speed.copy())[0]
        assert len(poly) == 17 and all(len(row) == 257 for row in poly)
        assert poly[:2] == [pos, speed]
        assert all(type(a) is int and abs(a) <= 16*S for row in poly for a in row)
        summary = test["full_bounds"](poly, 128, 16, 16, S)
        pos, speed = [], []
        for column in zip(*poly, strict=True):
            x = dx = 0
            for coeff in reversed(column):
                dx += x
                x += coeff
            pos.append(x)
            speed.append(dx)
        yield poly, summary, sums(poly)
    yield test["terminal"](pos, speed, 128, 16, S, False)


def growth(u, v):
    u, v = R(u, S*S), R(v, S*S)
    assert 0 <= v <= u <= 6
    shift = R(53, 16)
    lip = max(shift-v+R(1, 64), 3*(u+R(1, 64))-shift)
    arg = max(R(0), lip/3-R(1, 4))/128
    assert arg < 1
    return ((1+arg)/(1-arg))**4


def partials(bounds, e, m, mm, cost):
    current = [e]
    for j in range(3):
        rhs = 27*current[j]
        if j == 1:
            rhs += 18*m*e
        if j == 2:
            dx = current[1]
            rhs += 18*(e*mm+2*dx*m+dx*dx)+6*m*m*e
        value = bounds[j]+rhs/16+28*(96**j)*cost
        current.append(R(ceil(value*UNIT), UNIT))
    return current[1:]


def evaluate(row, denominator, y, reflect, order):
    # Horner separately on the two sides of frequency zero.
    a, b = y.numerator, y.denominator
    x, z, unit = b*b-a*a, 2*a*b, b*b+a*a
    if reflect:
        x = -x
    values = [c*k**order for k, c in enumerate(row, -128)] if order else row
    first, second, i, j, scale = values[-1], values[0], 0, 0, 1
    for k in range(127, -1, -1):
        scale *= unit
        first, i = first*x-i*z+values[k+128]*scale, first*z+i*x
        second, j = second*x+j*z+(values[128-k]*scale if k else 0), j*x-second*z
    re, im = first+second, i+j
    for _ in range(order):
        re, im = -im, re
    return re, im, denominator*scale*4**order


def parts(step, chart):
    if step == 71 and chart == 0:
        return [-1, 1, 2, 3, 4, 5, 6, 7]
    return [0]


def audit_box(record, poly, m, e, d):
    part, reflect = int(record["part"]), int(record["chart"])
    visited = resolved = failed = t_depth = y_depth = 0
    margin = None

    @lru_cache(maxsize=128)
    def horner(s):
        a, b = s.numerator, s.denominator
        values, slopes, weight = poly[16], [0]*257, 1
        for row in poly[-2::-1]:
            weight *= b
            slopes = [dx*a+x*b for dx, x in zip(slopes, values)]
            values = [x*a+y*weight for x, y in zip(values, row)]
        return values, [16*v for v in slopes], weight*S

    def visit(tlo, thi, ylo, yhi, p, q):
        nonlocal visited, resolved, failed, t_depth, y_depth, margin
        visited += 1
        t_depth, y_depth = max(t_depth, p), max(y_depth, q)
        time, y = (tlo+thi)/2, (ylo+yhi)/2
        ht, hx = (thi-tlo)/32, 4*(yhi-ylo)
        values, slopes, den = horner(time)
        vt = evaluate(slopes, den, y, reflect, 0)
        if part == -1:
            xt = evaluate(slopes, den, y, reflect, 1)
            xx = evaluate(values, den, y, reflect, 2)
            xxx = evaluate(values, den, y, reflect, 3)
            change = [ht*m[2, 0]+hx*m[1, 1]+d[0]+e/4,
                      ht*m[2, 1]+hx*m[1, 2]+d[1]+d[0]/4,
                      ht*m[1, 2]+hx*m[0, 3]+d[1],
                      ht*m[1, 3]+hx*m[0, 4]+d[2]]
            signed = [-R(vt[0], vt[2]), -R(xt[1], xt[2]),
                      -R(xx[0], xx[2]), R(xxx[1], xxx[2])]
            gap = min(value-radius for value, radius in zip(signed, change))
        else:
            u = evaluate(values, den, y, reflect, 0)
            vx = evaluate(values, den, y, reflect, 1)
            penalty = e+ht*hx*m[1, 1]+(ht**2*m[2, 0]+hx**2*m[0, 2])/2
            gap = max((abs(u[r])-ht*abs(vt[r])-hx*abs(vx[r])/4)/u[2]
                      for r in (0, 1))-penalty
        if gap > 0:
            resolved += 1
            value = floor(S*gap)
            margin = value if margin is None else min(value, margin)
        elif p == q == 22:
            failed += 1
        elif q < 22 and (hx > ht or p == 22):
            visit(tlo, thi, ylo, y, p, q+1)
            visit(tlo, thi, y, yhi, p, q+1)
        else:
            visit(tlo, time, ylo, yhi, p+1, q)
            visit(time, thi, ylo, yhi, p+1, q)

    if part == 0:
        visit(R(0), R(1), R(0), R(1), 0, 0)
    elif part == 7:
        visit(R(1, 2), R(1), R(0), R(1), 1, 0)
    elif part == -1:
        visit(R(0), R(1, 2), R(0), R(1, 64), 1, 6)
    else:
        visit(R(0), R(1, 2), R(1, 2**part), R(2, 2**part), 1, part)
    horner.cache_clear()
    fields = "visited resolved failed t_depth y_depth margin80".split()
    expected = [visited, resolved, failed, t_depth, y_depth, margin]
    assert [int(record[k]) for k in fields] == expected, (record, expected)


def verify(full, details):
    terminal = {}
    for row in records("terminal.csv", "metric value passed"):
        name = row["metric"]
        assert name not in terminal
        terminal[name] = R(row["value"]), row["passed"]
    center, width = inputs(terminal)
    if full:
        trajectory = candidates(center)
    steps = records("steps.csv", "step upper lower integral Y128 stress128 M01 M02 d1 d2 d3")
    boxes = records("boxes.csv", "step chart part visited resolved failed t_depth y_depth margin80")
    y, stress = width, R(1, 2**26)
    d = [width, width/2, width/4]
    failure = total = patch = missing = 0
    for j in range(1, 209):
        line = next(steps)
        assert int(line["step"]) == j
        evidence = tuple(int(line[k]) for k in ("upper", "lower", "integral"))
        upper, lower, residual = evidence
        assert residual >= 0
        x, xx = R(line["M01"]), R(line["M02"])
        assert min(x, xx) >= 0
        if full:
            data, measured, m = next(trajectory)
            assert measured == evidence and (x, xx) == (m[0, 1], m[0, 2])
        g = growth(upper, lower)
        cost = R(residual, DEN)
        y = R(ceil(UNIT*g*(y+cost)), UNIT)
        assert int(line["Y128"]) == y*UNIT and y*4096 < 1
        if not failure:
            stress = R(ceil(UNIT*g*(stress+cost)), UNIT)
            assert int(line["stress128"]) == stress*UNIT
            if stress*4096 >= 1:
                failure = j
        else:
            assert line["stress128"] == ""
        if j <= 71:
            d = partials(d, 5*y, x, xx, cost)
            assert d == [R(line[k]) for k in ("d1", "d2", "d3")]
        else:
            assert not any(line[k] for k in ("d1", "d2", "d3"))
        for side in (0, 1):
            for part in parts(j, side):
                box = next(boxes)
                assert tuple(int(box[k]) for k in ("step", "chart", "part")) == (j, side, part)
                a, b, c = [int(box[k]) for k in ("visited", "resolved", "failed")]
                assert a == 2*(b+c)-1 and min(a, b, c) >= 0
                assert all(0 <= int(box[k]) <= 22 for k in ("t_depth", "y_depth"))
                assert int(box["margin80"]) >= 0
                total += b
                missing += c
                if part == -1:
                    patch += b
                if full:
                    audit_box(box, data, m, 5*y, d)
        if j % 16 == 0 and details:
            print("248 time", j//16, "Y", float(y), "resolved", total, flush=True)
    assert next(steps, None) is None and next(boxes, None) is None
    assert terminal.pop("stress_failure_step") == (failure, str(int(failure > 0)))
    scaled, status = terminal.pop("J_scaled")
    root, blank = terminal.pop("root80")
    assert not status and not blank and root > 0 and root.denominator == 1
    assert (root-1)**2 < scaled/(16*S*S) <= root**2
    energy = R(88, 7)*(root/S+R(6, 4096))**2
    ok = int(energy < R(939, 1000))
    strict = int(energy < R(925, 1000))
    assert terminal.pop("energy") == (energy, str(ok))
    assert terminal.pop("strict") == (energy, str(strict))
    assert not terminal
    if full:
        end = next(trajectory)
        assert (end[0], end[1], end[3]) == (scaled, root, ok)
    print("248", "full replay" if full else "conditional on polynomial and box summaries",
          "exclusions", total-patch, "patch", patch, "unresolved", missing,
          "stress failure step", failure, "energy", float(energy),
          "strict target", bool(strict), "requires 246", flush=True)
    assert ok and patch and not missing


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    options = parser.parse_args()
    verify(options.replay, options.details)
