"""Verify the two step bounds and cover. Use --details to audit all polynomials."""
import argparse
import hashlib
import importlib.util
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent
G = 1 << 96
S = 5*G
M = 192
ROOT = 1 << 48


def earlier(local, folder, filename):
    source = HERE/local
    if not source.is_file():
        source = HERE.parent/folder/filename
    spec = importlib.util.spec_from_file_location(source.stem, source)
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


a395 = earlier("audit395.py", "395-oneleft", "check.py")
a399 = earlier("audit399.py", "399-singlezero", "check.py")


def read_cut():
    folder = HERE if (HERE/"handoff.csv").is_file() else HERE.parent/"402-branch"
    launch = a399.table(folder, "handoff.csv", "m field step_velocity", 385)
    assert tuple(row[0] for row in launch) == tuple(range(-192, 193))
    raw = (folder/"handoff.csv").read_bytes()
    assert hashlib.sha256(raw).hexdigest() == (
        "4ac5d03a3d0da300db7d4317adc057eac2937885b8c4f72601e20a97cfa51a2d")
    lines = ["m,field,step_velocity"]+[f"{m},{x},{u}" for m, x, u in launch]
    assert raw == ("\n".join(lines)+"\n").encode("ascii")
    _, field, speed = zip(*launch)
    assert max(map(abs, field+speed)) <= 2*S and sum(field) > 0
    return list(field), list(speed)


def check_growth(steps, errors, misses):
    y = z = F(1, 2**45)
    k = F(1, 2**42)
    working = [True, True]
    bounds = {}
    for n, (step, error) in enumerate(zip(steps, errors), 1):
        assert step[0] == error[0] == n
        assert min(step) >= 0 and min(error[1:10]) >= 0
        _, b, v, e0, e1, e2, j, cap, yi, zi = step
        assert error[1] == yi
        valid = [i for i, t in enumerate(a395.CAPS, 1)
                 if t*S >= v and (t*S-v)**2 >= b]
        assert cap == min(valid, default=0)
        # Square-root and convolution data for these costs are checked in replay.
        tail = e1+64*e2
        r = F(e0+tail, 64*S**3)
        small = (F(j, a395.PERIOD)+F(tail, 18))/(64*S**3)
        assert yi-1 < G*(y+r)*9/8 <= yi
        assert zi-1 < G*(z+small)*a395.FACTORS[cap-1] <= zi
        y, z = F(yi, G), F(zi, G)
        ki = error[2]
        assert ki-1 < G*(k+y+r/8) <= ki
        k = F(ki, G)
        for method, (value, ok) in enumerate(((y, cap == 1), (z, cap != 0))):
            if working[method] and (not ok or 256*value >= 1):
                working[method] = False
                misses.append((("first coarse failure", "first refined failure")[method], n))
        if n in (48, 160):
            bounds[n] = min((w for w, live in zip((y, z), working) if live), default=None)
    if y >= F(1, 10**5):
        misses.append("coarse error forecast")
    if k >= F(1, 10**4):
        misses.append("characteristic forecast")
    return bounds


def check_cover(errors, boxes, ends, misses):
    groups = []
    offset = 0
    for row in errors:
        group = boxes[offset:offset+row[8]]
        a399.tree(row, group)
        groups.append(group)
        offset += len(group)
    assert offset == len(boxes)
    bracketed = sum(x for n, m, x, v in ends if n == 48) < 0
    remaining = sum(row[9] for row in errors)
    if bracketed and remaining:
        estimates = a399.verify_hull(errors, boxes, misses)
    else:
        assert all(row[10:] == (0,)*7 for row in errors)
        estimates = None
        if not bracketed:
            misses.append("reference signs")
        if not remaining:
            misses.append("empty box")
        if len(boxes) >= 50000:
            misses.append("leaf count")
    return groups, estimates


def detailed(field, speed, steps, ends, errors, groups):
    data = earlier("series.py", "395-oneleft", "series.py")
    a395.check_short()
    assert data.M == M and data.S == S and data.P == 18
    lo, hi = errors[0][-2:]
    ticks = {} if not hi else {lo: None, hi: None}
    for n in range(1, 161):
        w, cubic, density = data.propose(field[:], speed[:])
        assert w[0] == field and w[1] == speed
        a395.check_series(steps[n-1], w, cubic, density)
        a399.coefficients(w, errors[n-1])
        a399.centers(w, groups[n-1])
        for time in ticks:
            tau = F(8*time, ROOT)-(n-1)
            if 0 < tau <= 1:
                ticks[time] = a399.on_axis(w, tau)[0]

        field, speed = [], []
        for col in zip(*w):
            a, b = 0, 0
            for v in reversed(col):
                b += a
                a += v
            field.append(a)
            speed.append(b)
        if n in (48, 160):
            assert [(x, 8*u) for x, u in zip(field, speed)] == [
                (x, u) for i, _, x, u in ends if i == n]
        if n % 20 == 0:
            print("405 independently verified through step", n, flush=True)
    if ticks:
        if lo == hi:
            assert ticks[lo] == 0
        else:
            assert hi == lo+1 and ticks[lo] > 0 > ticks[hi]


def report_energy(ends, error):
    """For display, round the tested final bound upward via an integer square."""
    entries = [(m, x, v) for n, m, x, v in ends if n == 160]
    values = {m: x for m, x, v in entries}
    moment = sum((m*x)**2+64*v*v for m, x, v in entries)
    potential = 0
    for k in range(-2*M, 2*M+1):
        value = sum(x*values.get(m+k, 0) for m, x in values.items())
        potential += (value-(S*S if k == 0 else 0))**2
    energy = F(352, 7)*(F(moment, 128*S*S)+F(potential, 4*S**4))
    scale = 10**24
    root = isqrt((energy*scale**2)//1)+1
    upper = (F(root, scale)+2*error)**2
    assert F(root**2, scale**2) > energy
    print("upper energy in 10^-24", -((-upper*scale)//1))
    separation = -values[1]-sum(abs(values.get(1+k, 0)+values.get(1-k, 0))
                                for k in range(1, M+2))
    print("lower half-plane margin in 10^-24", ((F(separation, S)-error)*scale)//1)


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    details = parser.parse_args().details

    assert a395.S == a399.S == S and a395.M == a399.M == M
    assert a395.P == a399.P == 18 and a399.ROOT == ROOT
    a395.check_constants()
    a399.math_checks()
    launch = read_cut()
    steps = a399.table(HERE, "steps.csv", "n b v e0 e1 e2 j cap coarse96 refined96", 160)
    ends = a399.table(HERE, "endpoint.csv", "n m field velocity", 770)
    errors = a399.table(HERE, "errors.csv",
                        "n y96 k96 b a d c h leaves unresolved start stop edge dt dx lo48 hi48", 160)
    boxes = a399.table(HERE, "boxes.csv", "n i j l r real40 imag40 clear",
                       sum(row[8] for row in errors))
    misses = []
    cut_errors = check_growth(steps, errors, misses)
    a395.endpoint_tests(ends, cut_errors, misses)
    groups, estimates = check_cover(errors, boxes, ends, misses)
    if details:
        detailed(*launch, steps, ends, errors, groups)
        print("405 audited the joins, full residual checks and every rectangle.")
        if cut_errors[160] is not None:
            report_energy(ends, cut_errors[160])
        if not misses and estimates:
            a399.report(errors, estimates)
    else:
        print("405 checked the tables. Full verification requires --details.")
    print("405 misses", misses)


if __name__ == "__main__":
    main()
