"""Independent scaled detector evolution and ratio calculations for 564."""

import argparse
import csv
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE/"replay556.py"
if not SOURCE.exists():
    SOURCE = HERE.parent/"556-parity"/"check.py"
SPEC = spec_from_file_location("replay556", SOURCE)
probe = module_from_spec(SPEC)
SPEC.loader.exec_module(probe)
fd = probe.fd


def evaluate(power, site, initial, n, target):
    middle = power[site]
    contrast = [2-(power[site+h]+power[site-h])/middle for h in (1, 3, 5, 4)]
    c1, c3, c5, c = contrast
    t = 67/1000
    margin = target*(t-c)/(4-c-t)
    d = .001
    r = n*n*1e-7
    # Test the adverse corner directly in W intensity units.
    first = power[site-4]*(1-target*d)-target*r
    last = power[site+4]*(1-target*d)-target*r
    mid = middle*(1+target*d)+target*r
    score = target*(first+last-(2-t)*mid)
    assert abs(score-(middle*((4-c-t)*(margin-d))-(4-t)*r)) < 1e-12

    def sign(x):
        return 1 if x >= 0 else -1

    old = sign(57453/100000-middle/initial)
    a, b, e = [sign(t-16*z/(i*i)) for z, i in zip(contrast[:3], (1, 3, 5))]
    return (middle/initial, old, c, sign(t-c), margin, int(score > 0),
            c1, c3, c5, a, b, e, sign(t-c3), sign(t-c5))


def partial(integrator, y, p, g, ticks):
    dt = 1/integrator.rate
    for _ in range(integrator.rate*ticks//16):
        a = integrator.field(y, g)
        b = integrator.field(y+dt*p/2, g)
        c = integrator.field(y+dt*p/2+dt*dt*a/4, g)
        d = integrator.field(y+dt*p+dt*dt*b/2, g)
        y += dt*p+dt*dt*(a+b+c)/6
        p += dt*(a+2*b+2*c+d)/6


def trial(method, key, left, work, results):
    n, a, amp, ref, s, r = key
    method.b = 1/n
    x = method.x
    y, p = fd.incident(x, 3, 1.)
    u, du = fd.shape(x+9-a*.125)
    v, dv = fd.shape(x-9)
    angle = (s*amp*u+r*ref*v)/100
    y[0] = np.cos(angle)+1j*np.sin(angle)
    p[0] = 1j*y[0]*(r*ref*dv-s*amp*du)/100
    initial = fd.size2(y[1, 57*method.cells])
    expected = method.true_energy(y, p, 2)
    method.run(y, p, 2, 16)
    jump = np.dot(1-fd.size2(y[0]), fd.size2(y[1]))/(method.cells*n*n)
    assert abs(method.true_energy(y, p, 0)-method.true_energy(y, p, 2)-jump) < 1e-12
    work.append(jump)
    history = []

    def observe(field, velocity, active, group):
        energy = method.true_energy(field, velocity, active)
        method.drift = max(method.drift, abs(energy/(expected+(0 if active else jump))-1))
        tails = field[:, method.edge]
        tails[0] -= 1
        method.boundary = max(method.boundary, np.max(abs(tails)),
                              np.max(abs(velocity[:, method.edge])))
        history.append(np.array([*field, *velocity]))
        profile = fd.size2(field[1, ::method.sample])
        left[group] = min(left[group], sum(profile[fd.L])/sum(profile))
        return profile

    observe(y, p, 2, 16)
    for g in (2, 0):
        z, q = y.copy(), p.copy()
        method.run(z, q, g, 3)
        for j in range(-2, 3):
            partial(method, z, q, g, 14 if j == -2 else 1)
            data = observe(z, q, g, g)
            for i in (-1, 0, 1):
                results[key+(g, j, i)] = evaluate(data, 317+i, initial, n, s*r)
    return np.array(history)


def simulate(cells, rate, detail):
    scheme = probe.Scaled(cells, rate)
    left = {x: 1. for x in (16, 2, 0)}
    work, table = [], {}
    for n in (24, 48, 72):
        for a, amp, ref in product((-6, 5), (67, 74), (67, 74)):
            key = (n, a, amp, ref)
            for r in (1, -1):
                plus = trial(scheme, key+(1, r), left, work, table)
                minus = trial(scheme, key+(-1, -r), left, work, table)
                minus[:, ::2] = minus[:, ::2].conj()
                scheme.symmetry = max(scheme.symmetry, np.max(abs(minus-plus)))
        if detail:
            print(cells, n, "drift", scheme.drift, "edge", scheme.boundary,
                  "sign", scheme.symmetry, "left", left, "work", min(work), max(work),
                  flush=True)
    assert len(table) == 2880
    assert scheme.drift < 1e-5 and scheme.boundary < 1e-7 and scheme.symmetry < 1e-8
    return table


def check_csv(name, fields, cols, records):
    header = "den a signal reference sigma rho g j i "+fields
    worst = 0.
    with (HERE/name).open(newline="") as h:
        reader = csv.reader(h)
        assert next(reader) == header.split()
        for key, row in zip(sorted(records), reader, strict=True):
            assert tuple(map(int, row[:9])) == key, (name, key, row)
            for col, cell in zip(cols, row[9:], strict=True):
                factor = 1e7 if col in (0, 2, 4, 6, 7, 8) else 1
                delta = abs(int(cell)/factor-records[key][col])
                assert delta < 1e-5, (name, key, col, delta)
                worst = max(worst, delta)
    return worst


def verify(detail):
    low = simulate(16, 128, detail)
    high = simulate(24, 256, detail)
    refinement = max(abs(a-b) for k in high for a, b in zip(low[k], high[k]))
    assert refinement < 1e-5, refinement
    main = check_csv("tests.csv", "center old curve answer gain robust", range(6), high)
    ctrl = check_csv("controls.csv", "c1 c3 c5 a1 a3 a5 f3 f5", range(6, 14), high)
    if detail:
        print("max refinement", refinement, "cross main", main, "controls", ctrl)
        for g in (0, 2):
            for mode in ("central", "all"):
                group = [(k, v) for k, v in high.items()
                         if k[6] == g and (mode == "all" or k[7:] == (0, 0))]
                print("g", g, mode, "correct old, new, adjusted, fixed",
                      [sum(v[i] == k[4]*k[5] for k, v in group)
                       for i in (1, 3, 9, 10, 11, 12, 13)],
                      "safe", sum(v[5] for k, v in group),
                      "min signed gain", min(v[4] for k, v in group),
                      "min |C−T|", min(abs(v[2]-.067) for k, v in group))
    print("564 verified 2880 measurements + 2880 spacing controls")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
