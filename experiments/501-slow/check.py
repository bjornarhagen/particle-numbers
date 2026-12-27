"""501. Verify the shifted Fourier equations by a first-order lift."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from itertools import accumulate
from math import ceil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def load_equations():
    original = ROOT.parent/"493-witness"/"check.py"
    file = original if original.exists() else ROOT/"replay493.py"
    spec = spec_from_file_location("wave493_lifted", file)
    assert spec is not None and spec.loader is not None
    module = module_from_spec(spec)
    saved = sys.dont_write_bytecode
    try:
        sys.dont_write_bytecode = True
        spec.loader.exec_module(module)
    finally:
        sys.dont_write_bytecode = saved
    return module


s = load_equations()
ALL = tuple(range(2*s.L+1))
SIDE = (s.L,)
NONZERO = tuple(j for j in ALL if j != s.L)
ODD = tuple(j for j in ALL if (j-s.L) % 2)
EXTRA = tuple(j for j in NONZERO if j not in ODD)


def step(pos, vel):
    # A,Bv,Z below represent position, velocity and |position|^2.
    S, L, D, K, J = s.S, s.L, s.D, s.K, s.J
    encode, multiply, size, ZERO = s.encode, s.multiply, s.size, s.ZERO
    A, Bv, Z = [pos], [vel], []
    pa, cp, pv, pz = [], [], [], []
    amp = r0 = r1 = defect = 0
    for i in range(2*D+1):
        if i <= D:
            pa.append(encode(A[i]))
            cp.append(encode(A[i][::-1]))
            pv.append(encode(Bv[i]))
            amp += size(A[i])
        square = multiply(pa, cp, i)
        if i == 0:
            Z.append([x//S for x in square[L:3*L+1]])
        if i <= D:
            pz.append(encode(Z[i]))
            for m, x in enumerate(Z[i], L):
                square[m] -= S*x
        defect += size(square)
        mixed = multiply(pa, pz, i)
        current = A[i] if i <= D else ZERO
        speed = Bv[i] if i <= D else ZERO
        force = [-50*x for x in mixed]
        for j, (p, v) in enumerate(zip(current, speed)):
            r = j-L
            # 50 times 1 minus the squared frequency in the shifted equation.
            force[j+L] += S*((42-64*r-128*r*r)*p-25*v)
        if i < D:
            unit = J*(i+1)
            q = multiply(pv, cp, i)
            Z.append([(q[j]+q[-1-j])//(unit*S) for j in range(L, 3*L+1)])
            A.append([x//unit for x in speed])
            Bv.append([x//(50*S*unit) for x in force[L:3*L+1]])
            r0 += size([v-unit*p for v, p in zip(speed, A[-1])])
            for j, value in enumerate(Bv[-1], L):
                force[j] -= 50*S*unit*value
        elif i == D:
            r0 += size(speed)
        r1 += size(force)
    maximum = Q(amp, K*K*S)
    defect0 = Q(r0, K*K*S)
    defect1 = Q(r1, 50*K*K*S*S)+maximum*Q(defect, K*K*S*S)
    return A, Bv, maximum, defect0, defect1


def observe(state, selected):
    return [[x if j in selected else 0 for j, x in enumerate(row)] for row in state]


def value(vector, selected, error):
    x = sum(vector[j] for j in selected)
    return Q(x-error, s.S), Q(x+error, s.S)


def solve():
    assert 16*s.S*s.S*(s.D+1)*(2*s.L+1) < s.HALF
    assert s.K <= 16 and 4*s.K**2+5+3*(2+s.EPSILON)**2 <= 1100
    assert set(NONZERO) == set(ODD).union(EXTRA) and not set(ODD).intersection(EXTRA)
    assert 1+Q(2*s.K, 5) < 8
    events = [[], [], []]
    snapshots = []
    a, v, radius = s.initial()
    largest = 0
    for i in range(18*s.J):
        A, V, mag, defect0, defect1 = step(a, v)
        assert mag <= 2
        z = (1+3*(mag+s.EPSILON)**2)/s.J
        assert 0 < z < 1
        radius = ceil((radius+s.S*(defect0+defect1)/s.J)/(1-z))
        assert radius < s.EPSILON*s.S, ("first exit", i, radius)
        # The residual is on the full force in both projected cases.
        for p, indices in enumerate((ALL, NONZERO, ODD)):
            if p or i < 16*s.J:
                event = s.peak(observe(A, indices), observe(V, indices), radius, defect1, i)
                if event:
                    events[p].append(event)
        # On [0,1] a polynomial lies in the convex hull of its
        # partial coefficient sums, including its value at one.
        signed = [sum(row[j] for j in EXTRA) for row in A]
        local = max(map(abs, accumulate(signed)))+radius
        largest = max(largest, local)
        a = list(map(sum, zip(*A)))
        v = list(map(sum, zip(*V)))
        if i+1 in (20, 80, 160, 240, 320, 360):
            groups = ALL, SIDE, NONZERO, ODD, EXTRA
            snapshots.append(((i+1)//s.J, [value(a, group, radius) for group in groups]))
    return events, snapshots, Q(largest, s.S), Q(radius, s.S)


def score(events, snapshots, limit):
    T = s.times(s.frac(10), s.plus(s.arc(2), s.arc(3)))
    M = s.threshold(T, 0)
    assert s.inside(M, ".000388", ".000389")
    tests, controls, misses = [], [], []
    for p, items in zip((0, 3, 4), events):
        count = 10 if p else 9
        if len(items) != count:
            misses.append(("stationary count", p, len(items)))
        before = Q(0)
        for j, (t, data, maximum) in enumerate(items, 1):
            assert t[0] > before
            before = t[1]
            if p:
                data[1] = (Q(0), Q(0))
            f, side, carrier, other = data
            light = s.square_interval(f)
            high = int(s.higher(light, M)) if maximum else -1
            tests.append((p, j, s.down(t, 5), *(s.down(field, 7) for field in data),
                          s.down(light, 8), high))
            if p == 0 and j == 9:
                if not s.inside(t, "15.764", "15.766") or not s.inside(light, ".000271", ".000272"):
                    misses.append("raw ninth")
                without = tuple(x+y for x, y in zip(carrier, other))
                if not (s.inside(side, ".005", ".007") and s.inside(carrier, "-.024", "-.021")
                        and s.inside(other, "-.0001", ".0001") and s.higher(s.square_interval(without), M)):
                    misses.append("cancellation")
            if f[0]*(-1)**j < 0 or high != int(j < count):
                misses.append(("event", p, j))
            if j < 7:
                if s.higher(light, s.threshold(T, j)) != (j <= 5):
                    misses.append(("early", p, j))
                if j == 6 and not s.inside(light, ".007", ".01"):
                    misses.append(("gate", p, j))
                if j <= 5 and light[0] <= Q(1, 100):
                    misses.append(("gate", p, j))
            ranges = {9: (".00046", ".00055"), 10: (".00020", ".00021")}
            if p and j in ranges and not s.inside(light, *ranges[j]):
                misses.append(("height", p, j))
    for t, fields in snapshots:
        controls.append((t, *(s.down(field, 7) for field in fields)))
        if t == 16 and not s.inside(fields[1], ".00697", ".00698"):
            misses.append("side amplitude")
    if limit >= Q(1, 10000):
        misses.append("uniform difference")
    return tests, controls, misses


def table(name, header, length):
    with (ROOT/name).open(newline="", encoding="ascii") as handle:
        reader = csv.reader(handle)
        assert next(reader) == header.split()
        rows = [tuple(map(int, line)) for line in reader]
    assert len(rows) == length
    return iter(rows)


def audit(details):
    events, snapshots, bound, error = solve()
    tests, controls, misses = score(events, snapshots, bound)
    observed = table("tests.csv", "p j time field side carrier other peak high", len(tests))
    fixed = table("controls.csv", "time raw side removed odd extra", 6)
    assert list(observed) == tests and list(fixed) == controls
    if details:
        for row in tests:
            print("501 return", *row)
        for row in controls:
            print("501 control", *row)
        print("501 uniform position and difference bounds", error, bound)
    print("501 verified all three projections,", len(tests), "events and 6 controls. Misses", misses)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--details", action="store_true")
    audit(cli.parse_args().details)
