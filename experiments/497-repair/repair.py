"""Compare two repairs on the same 493 trajectory."""

import csv
from fractions import Fraction as Q
import importlib.util
from math import ceil
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def direct_solver():
    path = HERE.parent/"493-witness"/"witness.py"
    if not path.is_file():
        path = HERE/"source493.py"
    spec = importlib.util.spec_from_file_location("wave493_direct", path)
    assert spec is not None and spec.loader is not None
    solver = importlib.util.module_from_spec(spec)
    previous = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(solver)
    finally:
        sys.dont_write_bytecode = previous
    return solver


s = direct_solver()


def project(poly, p):
    if p == 0:
        return poly
    return [[v if (m != 0 if p == 1 else m % 2) else 0
             for m, v in enumerate(row, -s.L)] for row in poly]


def record(t, pos, bound):
    raw = sum(pos)
    mean = pos[s.L]
    odd = sum(x for m, x in enumerate(pos, -s.L) if m % 2)
    fields = raw, mean, raw-mean, odd, raw-mean-odd
    vals = [s.box(Q(x-bound, s.S), Q(x+bound, s.S)) for x in fields]
    return [t, *(v.display(7) for v in vals)], vals[1]


def evolve():
    assert 16*s.S**2*(s.DEG+1)*(2*s.L+1) < s.HALF
    assert s.K <= 16 and 4*s.K**2+5+3*(2+s.EPS)**2 < 1100
    pos, slope, bound = s.initial()
    peaks = [[], [], []]
    controls, misses = [], []
    worst = Q(0)
    for i in range(18*s.J):
        # A single full nonlinear evolution. Project copies at the cameras.
        poly, mag, residual = s.advance(pos, slope)
        assert mag <= 2
        y = (1+3*(mag+s.EPS)**2)/s.J
        assert 0 < y < 4
        bound = ceil((bound+s.S*residual/s.J)/(1-y/4)**4)
        assert bound < s.EPS*s.S, (i, "first exit", bound)
        for p in range(3):
            if p == 0 and i >= 16*s.J:
                continue
            event = s.stationary(i, project(poly, p), bound, residual)
            if event:
                peaks[p].append(event)
        even = [sum(x for m, x in enumerate(row, -s.L) if m and not m % 2) for row in poly]
        worst = max(worst, Q(sum(map(abs, even))+bound, s.S))
        pos = list(map(sum, zip(*poly)))
        slope = [sum(j*x for j, x in enumerate(col)) for col in zip(*poly)]
        step, rem = divmod(i+1, s.J)
        if rem == 0 and step in [1, 4, 8, 12, 16, 18]:
            row, mean = record(step, pos, bound)
            controls.append(row)
            if step == 18 and not mean.inside(".05", ".09"):
                misses.append("final mean")
    if not (worst < Q(".0001") and 2*(2+s.EPS)*worst < Q(".00041")):
        misses.append("uniform difference")
    print("497 position and difference bounds", Q(bound, s.S), worst)
    return peaks, controls, misses


def trials():
    T = Q(5, 2)*(16*s.atan(5)-4*s.atan(239))
    mark = s.decay(T)
    assert mark.inside(".000388", ".000389")
    results, controls, misses = evolve()
    tests = []
    for p, events in enumerate(results):
        count = 9 if p == 0 else 10
        if len(events) != count:
            misses.append(("stationary count", p, len(events)))
        for j, (time, fields, maximum) in enumerate(events, 1):
            f = fields[0]
            h = f*f
            high = int(s.above(h, mark)) if maximum else -1
            margin = h-mark
            tests.append([p, j, time.display(5), f.display(7), h.display(8), margin.display(8), high])
            if (f.lo > 0) != (j % 2 == 0) or high != int(j < count):
                misses.append(("event", p, j))
            if j <= 6:
                if s.above(h, s.decay(T/2+T/(4*j))) != (j < 6):
                    misses.append(("early", p, j))
                if (j < 6 and not s.above(h, Q(".01"))) or (j == 6 and not h.inside(".007", ".01")):
                    misses.append(("gate", p, j))
            if p > 0 and j == 9 and not h.inside(".00046", ".00055"):
                misses.append(("ninth", p))
            if p > 0 and j == 10 and not h.inside(".00017", ".00024"):
                misses.append(("tenth", p))
    assert len(controls) == 6
    print("497 forecast misses", misses)
    return tests, controls


def save(name, header, rows):
    with (HERE/name).open("w", encoding="ascii", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tests, controls = trials()
    save("tests.csv", "p j time field peak margin high", tests)
    save("controls.csv", "time raw mean centered odd extra", controls)
