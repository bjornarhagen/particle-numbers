"""Replay in modal variables and find errors by scanning every direction."""

import argparse
import csv
import importlib.util
from cmath import exp, phase
from math import cos, fsum, pi, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"check600.py"
if not PATH.exists():
    PATH = ROOT.parent/"600-beats"/"check.py"
SPEC = importlib.util.spec_from_file_location("check600", PATH)
ODE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ODE)
W = sqrt(10)/2


def trace(a, k, omega, angle=0., change=None):
    """Integrate modes by extrapolation. Refine each peak by fresh steps."""
    q = (1., cos(angle), 0., -omega*sin(angle))
    initial = ODE.energy(*q, a, k)
    t = drift = jump = 0.
    times, markers, late = [], [], []

    def marker(state):
        return state[1]-1j*state[3]/omega

    def sample(tt, state):
        assert abs(state[2]) < 1e-9 and ODE.force(*state[:2], a, k)[0] < -.4
        assert not times or 5 < tt-times[-1] < 8
        times.append(tt)
        markers.append(marker(state))
        late.append(marker(ODE.step(state, a, k, 1e-5)))

    sample(0., q)
    while len(times) < 512:
        if change is not None and t == 1280:
            old = ODE.energy(*q, a, k)
            k = change
            initial = ODE.energy(*q, a, k)
            jump = a*a*(initial-old)
        end = ODE.step(q, a, k, .125)
        if q[2] > 0 >= end[2]:
            lo, hi = 0., .125
            for _ in range(41):
                mid = (lo+hi)*.5
                current = ODE.step(q, a, k, mid)
                if current[2] > 0:
                    lo = mid
                else:
                    hi = mid
            sample(t+mid, current)
        t += .125
        q = end
        drift = max(drift, abs(ODE.energy(*q, a, k)/initial-1))
        assert t < 4096
    assert drift < 1e-7
    return times, markers, late, drift, jump


def coefficients(m, free):
    # Normal equations with or without the intercept column.
    s = m*(m-1)//2
    q = s*(2*m-1)//3
    if not free:
        return [0.]*m, [i/q for i in range(m)]
    det = q*m-s*s
    return [(q-s*i)/det for i in range(m)], [(m*i-s)/det for i in range(m)]


def estimate(markers, ratio, free=False):
    b, c = coefficients(len(markers), free)
    residual = [phase(z*exp(-tau*1j*ratio*i)) for i, z in enumerate(markers)]
    return tuple(fsum(u*v for u, v in zip(w, residual)) for w in (b, c))


def classify(markers, ratio, fit, start):
    # Compare all directions via projections. Each reader sees only its own marker.
    b, c = fit
    directions = [exp(-1j*(b+tau*ratio*n+n*c)) for n in range(512)]
    result = []
    for z in markers[start:]:
        projections = [(z*u).real for u in directions]
        result.append(projections.index(max(projections)))
    return result


def tolerance(markers, ratio, m, free, fit):
    """Scan the two boundaries of each pair in a frame centered on truth."""
    b, c = fit
    rate = tau*ratio+c
    phases = [exp(1j*(b+rate*n)) for n in range(512)]
    b0, c0 = coefficients(m, free)
    rate_cost = fsum(abs(u) for u in c0)
    midpoint_cost = [1+fsum(abs(u+(s/2)*v) for u, v in zip(b0, c0))
                     for s in range(1024)]
    left = [phase(z/phases[i]) for i, z in enumerate(markers)]
    gap = radius = pi
    for n in range(m, 512):
        for j in range(512):
            if j == n:
                continue
            sep = phase(phases[j]/phases[n]) % tau
            rhs = sep/2-left[n]
            lhs = pi-rhs
            assert min(rhs, lhs) > 0
            gap = min(gap, rhs, lhs)
            mid = min(lhs, rhs)/midpoint_cost[n+j]
            merge = min(sep, tau-sep)/(abs(j-n)*rate_cost)
            if min(mid, merge) < radius:
                radius = min(mid, merge)
                witness = (n, j, lhs < rhs, sep, mid <= merge)
    # Build a concrete error at the limiting radius and refit.
    n, j, lower, sep, midpoint = witness
    if midpoint:
        shift = -radius if lower else radius
        offsets = [-shift if u+(n+j)*v/2 > 0 else shift for u, v in zip(b0, c0)]
    else:
        shift = 0.
        sign = 1 if (sep > pi) == (j > n) else -1
        offsets = [sign*radius*(1 if v >= 0 else -1) for v in c0]
    trial = [z*exp(1j*e) for z, e in zip(markers, offsets)]
    b1, c1 = estimate(trial, ratio, free)
    readings = [(markers[n]*exp(1j*(shift-b1-i*(tau*ratio+c1)))).real for i in (n, j)]
    assert abs(readings[0]-readings[1]) < 1e-9
    return gap, radius


def saved(name, header):
    with (ROOT/name).open(newline="") as stream:
        table = csv.reader(stream)
        assert next(table) == header.split()
        rows = [tuple(map(int, row)) for row in table]
    assert [row[:2] for row in rows] == [(n, m) for n in range(16) for m in (8, 32)]
    assert all(len(row) == 8 for row in rows)
    return rows


def verify(details):
    tests = saved("tests.csv", "run M nominal misses intercept slope margin radius")
    controls = saved("controls.csv", "run M rotated timed late dropped missed forced")
    worst = discrepancy = 0.
    for run in range(16):
        dk = [-10, -1, 0, 1, 10, -37, -6, 4, 23, 0, 0, 0, 4, 4, 0, 0][run]
        amp = {9: 300, 10: 1000, 11: 3000}.get(run, 100)/1e6
        theta = {12: -.8, 13: .8}.get(run, 0.)
        change = {14: .249999, 15: .250001}.get(run)
        _, states, late, drift, jump = trace(amp, .25+.0000001*dk, W, theta, change)
        worst = max(worst, drift)
        free = bool(theta)
        for index in range(2*run, 2*run+2):
            test, control = tests[index], controls[index]
            m = test[1]
            fit = estimate(states[:m], W, free)
            labels = classify(states, W, fit, m)

            def errors(output, start=m):
                return sum(j != v for j, v in enumerate(output, start))

            nominal = errors(classify(states, W, (0., 0.), m))
            wrong = errors(labels)
            assert (nominal, wrong) == test[2:4], (test, nominal, wrong)
            pair = (0., 0.) if wrong else tolerance(states, W, m, free, fit)
            gap = max(abs(x-y/10**12) for x, y in zip(fit+pair, test[4:]))
            discrepancy = max(discrepancy, gap)
            rotated = [states[0]]+[z*exp(.0001j) for z in states[1:m]]

            def count(measurements, start=m, intercept=free):
                fitted = estimate(measurements, W, intercept)
                return errors(classify(states, W, fitted, start), start)

            skip = [z for i, z in enumerate(states[:m+1]) if i != 3]
            found = (count(rotated), count([states[0]]+late[1:m]),
                     errors(classify(late, W, fit, m)),
                     sum(j != v and j % 7 != 0 for j, v in enumerate(labels, m)),
                     count(skip, m+1), count(states[:m], intercept=False))
            assert found == control[2:], (control, found)
            if details:
                print("Run", run, "length", m, "gap", gap, "jump", jump, "limits", pair,
                      flush=True)
    assert discrepancy < 1e-7
    print("622 verified 32 tests and 32 controls, drift", worst, "gap", discrepancy)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    verify(parser.parse_args().details)
