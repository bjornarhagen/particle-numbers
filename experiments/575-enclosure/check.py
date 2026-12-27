"""Replay the energy bound. Check interpolation, winding and a second scheme."""

import argparse
import csv
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from math import comb, factorial, hypot, prod, sqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
SPEC = spec_from_file_location("shared", ROOT/"enclosure.py")
m = module_from_spec(SPEC)
old = sys.dont_write_bytecode
sys.dont_write_bytecode = True
try:
    SPEC.loader.exec_module(m)
finally:
    sys.dont_write_bytecode = old
old = ROOT/"replay566.py"
fd = m.load("alternate", old if old.exists() else ROOT.parent/"566-invariants"/"check.py")


def interpolation():
    nodes = [Q(2*j, 5)-1 for j in range(6)]
    assert list(m.NODES) == nodes
    coeff = [m.basis(a) for a in nodes]
    for i, p in enumerate(coeff):
        for j, x in enumerate(nodes):
            assert sum(a*x**k for k, a in enumerate(p)) == int(i == j)
        assert all(float(a) == m.C[k, i] for k, a in enumerate(p))
    assert max(sum(map(abs, row)) for row in zip(*coeff, strict=True)) < 500
    # Rational interval enclosure on 4096 equal pieces of [-1,1].
    denom = [prod(abs(a-b) for b in nodes if a != b) for a in nodes]
    largest = peak = 0
    for j in range(-2048, 2048):
        x, y = Q(j, 2048), Q(j+1, 2048)
        distances = [max(abs(x-a), abs(y-a)) for a in nodes]
        hull = prod(distances)
        peak = max(peak, hull)
        largest = max(largest, sum(hull/(d*q) for d, q in zip(distances, denom, strict=True)))
    print("absolute weights and monic product", float(largest), float(peak))
    assert largest < Q(16, 5) and peak < Q(2, 25)
    # Check every saved x weight by independent rational Horner evaluation.
    for j in range(-512, 513):
        for a, p in zip(m.weights(j), coeff, strict=True):
            value = Q(0)
            for b in reversed(p):
                value = b+Q(j, 512)*value
            assert a == float(value)


def constants():
    assert (m.N, m.c.RATE, m.c.DEGREE, m.c.ORDER, m.BASE) == (3073, 64, 12, 11, 919)
    assert 2**-53 < m.c.UNIT < 1.13e-16 and m.UP >= 1+1e-8
    assert m.c.TUBE == .00005 and m.DX == 96/3073
    j = Q(16*comb(32, 16), 4**16)
    assert j == m.c.J and 5*j*j*Q(11, 96)**4 > Q(65, 1000)**2
    assert (.736**2+.66**2)*.714+(11/96)**2*(.9*.714+5*2.24)+4*(11/96)**4*2.24 < .87
    assert 20*200*Q(factorial(15), 2**15)/100**14 < Q(1, 10**16)
    assert .08*.002**6*(2*7+3*4)/720 < 1e-18
    assert hypot(.7*(1+16*.21**2), .7) < 25*.065
    assert hypot(1+48*.2**2, 1) < 4
    assert hypot(.7*(1+16*.2**2), .7) < 2
    assert (2.49+25*.00005+1e-6)/(1-9/4096) < 2.5


def read(name, header, n):
    with (ROOT/name).open(newline="") as f:
        records = csv.reader(f)
        assert next(records) == header.split()
        data = [tuple(map(int, r)) for r in records]
    assert len(data) == n and all(len(row) == len(header.split()) for row in data)
    return data


def polygon(rows, controls):
    # Require a simple traversal of the domain boundary in positive order.
    assert rows[0][:2] == (0, -512) and len(set(r[:2] for r in rows)) == 2304
    turn, least = 0, 10**22
    for r, s in zip(rows, rows[1:]+rows[:1], strict=True):
        q, x, e, p, a, b = r
        assert 0 <= q <= 128 and abs(x) <= 512 and max(e, a) < 249*10**8
        dq, dx = s[0]-q, s[1]-x
        assert (abs(dq)+abs(dx) == 1
                and ((dq and x == -512*dq) or (dx and q == 64+64*dx)))
        # Count vertical-ray crossings and project onto every closed segment.
        u, v = e-a, p-b
        du, dv = s[2]-s[4]-u, s[3]-s[5]-v
        if u <= 0 < u+du or u+du <= 0 < u:
            if v-Q(u*dv, du) > 0:
                turn += 1 if du < 0 else -1
        t = min(1, max(0, Q(-u*du-v*dv, du*du+dv*dv))) if du or dv else 0
        least = min(least, (u+t*du)**2+(v+t*dv)**2)
    # Allow another displayed unit on every replayed component and budget.
    limits = [max(sum((r[5], max(r[6:]))) for r in part)+200
              for part in (controls[:9], controls[9:])]
    print("winding", turn, "clearance", sqrt(least)*1e-10, "vector costs", limits)
    assert turn != 0 and 10000*least > sum(limits)**2
    print("predictions", turn > 0, least > 200000**2, max(limits) < 10**7)
    gaps = [max(a[2]-b[3], b[2]-a[3]) for a, b in zip(controls[:9], controls[9:], strict=True)]
    print("intensity gaps in units of 1e-12", gaps)
    # The plan asked for one site. The measured conclusion covers all nine.
    assert min(gaps) > 2
    plus, minus = controls[4], controls[13]
    assert (plus[:2], minus[:2]) == ((1, 0), (-1, 0))
    # Retain the fixed threshold and its .00042 raw intensity margin.
    assert plus[3]+1 < 8080000000 and minus[2]-1 > 8920000000
    assert max(r[4] for r in controls)+1 < 40000


def alternative(sign, vectors, ctrl):
    # A different evolution and independent readout. Interpolate v locally
    # on its own spatial mesh to compare intensities at all nine sites.
    sim = fd.Flux(24, 512)
    worst = 0.
    for t in (-512, 0, 512):
        a = .7336+.002*t/512
        y, p = sim.begin((96/11, 0, 100*a, 66, 1, sign))
        for tick, count in [(0, Q(919, 8)), (128, Q(2, 8))]:
            sim.advance(y, p, 2, count)
            e, momentum, charge = sim.values(y, p)[0]
            v, w = vectors[tick, t]
            worst = max(worst, hypot(e/abs(charge)-v*1e-10, momentum/abs(charge)-w*1e-10))
            for _, j, lo, hi, *_ in ctrl:
                k = sim.cells*(44+96*j/3073)
                near = range(round(k)-6, round(k)+7)
                z = sum(y[1, i]*prod((k-l)/(i-l) for l in near if i != l) for i in near)
                assert lo*1e-12 < abs(sim.b*z)**2 < hi*1e-12
    print("sign", sign, "maximum alternate discrepancy", worst, flush=True)
    assert worst < 1e-6


def verify(details):
    constants()
    interpolation()
    rows = read("tests.csv", "q_tick x_tick Aplus Bplus Aminus Bminus", 2304)
    ctrl = read("controls.csv", "rho j low high radius readout time amplitude", 18)
    polygon(rows, ctrl)
    for sign, offset, part in [(1, 2, ctrl[:9]), (-1, 4, ctrl[9:])]:
        vectors = {r[:2]: r[offset:offset+2] for r in rows}
        assert [r[:2] for r in part] == [(sign, j) for j in range(-32, 33, 8)]
        assert all(r[2] < r[3] and min(r[4:]) >= 0 for r in part)
        alternative(sign, vectors, part)
        computed, controls = m.propagate(sign, verbose=details)
        assert vectors.keys() == computed.keys()
        d = max(abs(a-b) for k in vectors for a, b in zip(vectors[k], computed[k], strict=True))
        b = max(abs(x-y) for p, q in zip(part, controls, strict=True)
                for x, y in zip(p, q, strict=True))
        print("sign", sign, "maximum last-digit changes", d, b, flush=True)
        assert d <= 1 and b <= 1
    print("575 verified", len(rows), len(ctrl))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
