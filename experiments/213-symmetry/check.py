"""Recompute the whole polynomial and paired event-time bounds independently."""
import argparse
import csv
from fractions import Fraction as R
from math import ceil, floor
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent


def module(folder, file, alias=None):
    path = HERE/((alias or file)+".py")
    if not path.exists():
        path = HERE.parent/folder/(file+".py")
    return run_path(str(path))


SOURCE = module("203-packet", "packet")
TANGENT = module("189-perturb", "perturb")
CHECK = module("203-packet", "check", "packet_check")
LINEAR = module("189-perturb", "check", "perturb_check")
EPS = R(1, 2**44)
S, UNIT, SCALE = 2**80, 2**128, CHECK["DIVISOR"]
assert SOURCE["S"] == TANGENT["S"] == S
assert SCALE == LINEAR["DENOM"] == TANGENT["DEN"] == SOURCE["DEN"]


def read(name, *keys):
    with (HERE/(name+".csv")).open(newline="") as f:
        output = {}
        for r in csv.DictReader(f):
            key = tuple(r[k] if k == "kind" else int(r[k]) for k in keys)
            assert key not in output
            output[key] = r
    return output


def candidate(i, data, tangent):
    tick, parameter = ((R(39401, 10000), R(9333, 100000)) if i == 64
                       else (R(52754, 12500), R(0)))
    local = 16*tick-i+1
    assert R(16, 1000) < local < 1-R(16, 1000)
    val, rate, den = CHECK["time_coefficients"](data, local, True)
    gradient = [(-j*b, j*a) for j, (a, b) in enumerate(val, -128)]
    padded = [[(0, 0)]*48+[(0, v) for v in r]+[(0, 0)]*48 for r in tangent]
    measured, _, other = CHECK["time_coefficients"](padded, local, False)
    assert other == den

    def field(points, divisor):
        a, b, c = CHECK["angle"](points, parameter, 0)
        return R(a, c*den*divisor), R(b, c*den*divisor)
    return field(val, 1), field(rate, 1), field(gradient, 4), field(measured, 1), CHECK["sums"](padded)


def stretch(a, b):
    return min(a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1]), max(
        a[0]*b[0], a[0]*b[1], a[1]*b[0], a[1]*b[1])


def determinant(a, b):
    p = stretch(a[0], b[1])
    q = stretch(a[1], b[0])
    return p[0]-q[1], p[1]-q[0]


def enclosure(center, radius):
    return [(a-radius, a+radius) for a in center]


def event_data(i, data, tangent, e, d, y, u):
    f, t, x, z, estimates = candidate(i, data, tangent)
    area = t[0]*x[1]-x[0]*t[1]
    p, q = (x[1]/area, -x[0]/area), (-t[1]/area, t[0]/area)
    inv = max(abs(i)+abs(j) for i, j in (p, q))
    center = max(abs(i*f[0]+j*f[1]) for i, j in (p, q))
    for size in (1000, 2000, 4000, 10000, 32768):
        dt, dx = R(16, size), R(1, 4*size)
        et = d+16*(dt*u[2, 0]+dx*u[1, 1])
        ex = d+(dt*u[1, 1]+dx*u[0, 2])/4
        ez = 5*y+dt*estimates[1, 0]+dx*estimates[0, 1]
        contraction = (et+ex)*inv
        spare = (1-contraction)/size-center-inv*e
        dxbox, dtbox, zbox = enclosure(x, ex), enclosure(t, et), enclosure(z, ez)
        jac = determinant(dtbox, dxbox)
        values = [contraction, spare, *jac]
        ok = False
        if jac[0] > 0 or jac[1] < 0:
            mult = -1/jac[0], -1/jac[1]
            duration = stretch(determinant(zbox, dxbox), mult)
            change = stretch(determinant(dtbox, zbox), mult)
            hidden = stretch(determinant([(0, 0), zbox[1]], dxbox), mult)
            if i == 64:
                ok = (-R(3, 5) < duration[0] and duration[1] < -R(1, 4)
                      and -1 < change[0] and change[1] < -R(2, 5))
            else:
                ok = (-R(1, 10) < duration[0] and duration[1] < R(1, 10)
                      and -R(5, 2) < change[0] and change[1] < -R(17, 10))
            ok = ok and contraction < 1 and spare > 0
            values.extend((*duration, *change, *hidden))
        # First two metrics are an upper bound and a lower bound. All later pairs
        # are lower then upper.
        for j, v in enumerate(values):
            toward = ceil if j == 0 or j >= 3 and j % 2 else floor
            values[j] = R(toward(v*(1 << 64)), 1 << 64)
        yield size, values, ok


def fields(record):
    return [R(record[k]) for k in "abcdefg" if record[k]]


def local(i, values, passed, tests, size):
    if not passed:
        return
    l, reserve, low, high, time0, time1, x0, x1, cut0, cut1 = values
    assert l < 1 and reserve > 0
    if i == 64:
        assert high < 0
        record = tests.pop(("left", i, size))
        assert fields(record) == [-time1, -time0, x0, x1]
        assert int(record["passed"]) == (-time1 > 0 and x1 < 0)
        record = tests.pop(("gap", i, size))
        assert fields(record) == [-time1*2, -time0*2]
        assert int(record["passed"]) == (-time1 > R(1, 4) and -time0 < R(3, 5))
        record = tests.pop(("imag_only", i, size))
        assert fields(record) == [cut0, cut1]
        assert int(record["passed"]) == (cut0 > -R(3, 5) and cut1 < -R(1, 4))
    else:
        assert low > 0
        record = tests.pop(("center_time", i, size))
        assert fields(record) == [0, 0]
        assert int(record["passed"]) == (time0 <= 0 <= time1)


def join(tangent):
    left, slope = [], []
    for col in zip(*tangent, strict=True):
        x = y = 0
        for v in col[::-1]:
            y += x
            x += v
        left.append(x)
        slope.append(y)
    return left, slope


def run(replay, details):
    CHECK["basic_checks"]()
    steps = read("steps", "step")
    tangents = read("tangent", "step")
    boxes = read("boxes", "step", "chart")
    events = read("events", "step", "denominator")
    tests = read("controls", "kind", "step", "denominator")
    y = int(EPS*UNIT)
    total = missing = 0
    z = R(0)
    pos = [(0, 0)]*257
    pos[128] = S, 0
    vel = [(0, 0)]*257
    vel[126:131] = [(m*2**73, 0) for m in (-5, -8, 0, 8, 5)]
    start = [0]*161
    speed = [0]*161
    speed[79] = speed[81] = S//32
    turns, results, done = [], set(), False
    for i in range(1, 321):
        step = steps.pop((i,))
        if replay:
            data = SOURCE["build"](pos.copy(), vel.copy())[0]
            assert len(data) == 17 and all(len(r) == 257 for r in data)
            assert data[0] == pos and data[1] == vel
            assert CHECK["residual"](data) == tuple(int(step[k]) for k in ("upper", "lower", "integral"))
        adjusted = dict(step, derivative=int(step["derivative"])-int(EPS*SCALE))
        y, total, e, d = CHECK["advance"](adjusted, y, total)
        d += EPS
        if y*4096 >= UNIT:
            print("213 Y threshold failed at", i)
            break
        if replay:
            u = CHECK["sums"](data)
        if i <= 68:
            record = tangents.pop((i,))
            cost, size = int(record["integral"]), int(record["total"])
            assert min(cost, size) >= 0
            if replay:
                assert all(not b for line in data for a, b in line)
                background = [[a for a, b in line] for line in data]
                pair = TANGENT["pairs"](background)
                xi = TANGENT["build"]((start.copy(), speed.copy()), -1, *pair)[0]
                assert xi[:2] == [start, speed]
                assert len(xi) == 17 and all(len(r) == 161 for r in xi)
                assert sum(abs(v) for line in xi for v in line) == size
                assert LINEAR["residual"](background, xi, True) == cost
                start, speed = join(xi)
            bound = z+R(cost, SCALE)+R(42*size, 16*S)*e
            z = R(ceil(bound*UNIT*LINEAR["weight"](step)), UNIT)
            assert z == R(record["Y"])
            if i in (64, 68):
                audit = {n: (vals, ok) for n, vals, ok in event_data(i, data, xi, e, d, z, u)} if replay else {}
                for scale in (1000, 2000, 4000, 10000, 32768):
                    row = events.pop((i, scale))
                    values = [R(b) for a, b in row.items() if a not in {"step", "denominator", "passed"} and b]
                    ok = int(row["passed"])
                    if replay:
                        assert audit[scale] == (values, ok), (i, scale, audit[scale], row)
                    local(i, values, ok, tests, scale)
                    if ok:
                        results.add(i)
                    if details:
                        print("event", i, scale, list(map(float, values[4:])), ok, flush=True)
        for j in range(4):
            tile = boxes.pop((i, j))
            assert int(tile["start"]) == int(tile["depth"]) == 0
            orientation = int(i == 68)-int(i == 64)
            assert int(tile["orientation"]) == orientation
            a, b, c = (int(tile[k]) for k in ("excluded", "oriented", "unresolved"))
            assert min(a, b, c) >= 0 and (orientation or not b)
            assert int(tile["visited"]) == 2*(a+b+c)-1
            missing += c
            if replay:
                CHECK["replay_box"](tile, data, u, e, d)
        if replay:
            pos, vel = CHECK["endpoint"](data)
        if i >= 208 and i % 16 == 0:
            end = tests.pop(("energy", i, 0))
            done = bool(int(end["passed"]))
            record = dict(zip(("J", "root80", "margin80", "dominance"), fields(end), strict=True))
            record["energy"] = int(done)
            if replay:
                CHECK["energy"](record, pos, vel)
            else:
                assert done == (R(88, 7)*(record["root80"]/S+R(6, 4096))**2 < R(939, 1000))
        if i in (66, 72) or done or i == 320:
            row = tests.pop(("polygon", i, 0))
            names = "vertices tolerance minimum80 unresolved winding conjugate reflected".split()
            poly = dict(zip(names, fields(row), strict=True))
            if replay:
                value = CHECK["polygon"](poly, pos, u[0, 2], e)
            else:
                value = None if poly["unresolved"] else int(poly["winding"])
            turns.append(value)
            assert int(row["passed"]) == (value == (-2 if i == 66 else -1))
        if details and i % 16 == 0:
            print("213 verified step", i, flush=True)
        if done:
            break
    assert not (steps or tangents or boxes or events or tests)
    print("213", "full replay" if replay else "conditional on stored evidence",
          "steps", i, "windings", turns, "protected", done, "unresolved rectangles", missing,
          "local successes", sorted(results), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
