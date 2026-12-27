"""Measure angular anisotropy and test the new direction on full trajectories."""

import csv
import importlib.util
from fractions import Fraction as Q
from math import log, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
GAMMA = sqrt(6)/4
STAR = 292727/1105920


def coefficient():
    source = ROOT/"tuning615.py"
    if not source.exists():
        source = ROOT.parent/"615-tuning"/"tuning.py"
    spec = importlib.util.spec_from_file_location("tuning615", source)
    model = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(model)
    energy = model.input_energy()
    for r in range(1, 5):
        generator = {k: x/model.freq(k) for k, x in energy[r].items() if model.freq(k)}
        energy = model.flow(energy, generator, r)
        assert all(not model.freq(k) for k in energy[r])
    h = energy[4]
    first = h[0, 0, 3, 3, 0, 0]
    second = h[0, 0, 0, 0, 3, 3]/27
    b = (first-second)/2
    print("Axes", first, second, "B", b, "D0", float(-4*b)/(5*GAMMA), flush=True)
    # At (W,P)=(1/2,1/2), the angle is pi/3 and the radius is one.
    assert sum(x*Q(1, 64) for k, x in h.items() if not k[0] and not k[1]) == first
    return -4*float(b)/(5*GAMMA)


def modes(y):
    q, p = y
    out = q-1j*p
    out[0] = q[0]-.5j*p[0]
    return out


def source(y, a):
    m, r, p = y
    m2, r2, p2 = m*m, r*r, p*p
    mean = -6*m2-2*r2-6*p2-a*(2*m*(m2+r2+3*p2)+p*(r2-p2))
    odd = -3*r*(2*m+p)-1.5*a*r*(2*m2+2*m*p+r2+3*p2)
    even = -6*m*p-.5*r2+1.5*p2-.5*a*(p*(6*m2-3*m*p+9*p2)+(m+3*p)*r2)
    return np.array([mean, odd, even])


def energy(y, a):
    m, r, p = y[0]
    kinetic = np.array([6, 1, 3])@(abs(modes(y))**2)
    cubic = 6*m*(m*m+r*r+3*p*p)+3*p*(r*r-p*p)
    q2 = np.array([m+r+p, m-r+p, m-2*p])**2
    return kinetic+a*cubic+(a*a/8)*((q2*q2).sum(axis=0)+q2.sum(axis=0)**2)


def solve(size, cases):
    n, d, c = np.array(cases).T
    a = 1/(4*np.pi*n)
    mean = -5*a/32+STAR*a**3+d*a**4
    state = np.zeros((2, 3, len(cases)))
    state[0, 0], state[0, 1], state[1, 2] = mean, 1, c*a**4
    initial = energy(state, a)

    # Duhamel equation for the three real modes over a complete linear lap.
    nodes, weights = np.polynomial.legendre.leggauss(size)
    poly = np.polynomial.legendre.legvander(nodes, size)
    integrals = np.column_stack((1+nodes, poly[:, 2:]-poly[:, :-2]))*.5
    rule = np.pi*weights*(integrals@poly[:, :-1].T)
    frequency = np.array([2., 1., 1.])[:, None]
    theta = np.pi*frequency*(nodes+1)
    velocity = np.cos(theta)
    position = np.sin(theta)/frequency
    volterra = np.sin(theta[:, :, None]-theta[:, None, :])*rule/frequency[:, :, None]
    output = np.pi*weights*np.array([-position, velocity])
    worst = 0.
    history = [modes(state)]
    for lap in range(1, 120*int(max(n))+1):
        base = (velocity[:, :, None]*state[0, :, None, :]
                +position[:, :, None]*state[1, :, None, :])
        y = base
        for _ in range(50):
            f = source(y, a)
            updated = base+a*(volterra@f)
            if np.max(abs(updated-y)) < 3e-15:
                break
            y = updated
        else:
            raise AssertionError(("iteration", size, lap))
        # Integrate the force on the free orbit to first order exactly.
        # This removes the leading cancellation from the quadrature sum.
        z, w, p = modes(state)
        secular = 2j*np.pi*np.array([(w*w+3*p*p)/4, 1.5*z*w.conj(), 1.5*z*p.conj()])
        delta = np.array([secular.real, -frequency*secular.imag])
        delta += np.einsum("ijk,jkl->ijl", output, f-source(base, 0.))
        state += a*delta*(lap <= 120*n)
        history.append(modes(state))
        worst = max(worst, float(np.max(abs(energy(state, a)/initial-1))))
    print("Grid", size, "relative drift", worst, flush=True)
    assert worst < 1e-8 and np.isfinite(state).all()
    return np.array(history)


def results(cases, trace, seed):
    for j, (n, d, c) in enumerate(cases):
        data = trace[n:120*n+1, :, j]
        time = np.arange(n, 120*n+1)/(2*n)
        z, w, p = data.imag.T

        def when(signal):
            indices = np.flatnonzero(signal <= 0)
            if not len(indices):
                return -1.
            i = indices[0]
            if not i:
                return .5
            return time[i-1]+signal[i-1]/(2*n*(signal[i-1]-signal[i]))

        mean, receiver = when(z), when(z-p)
        odd = np.interp(mean, time, w) if mean > 0 else 0.
        even = np.interp(mean, time, p) if mean > 0 else 0.
        u, v = GAMMA*d, seed-c/2
        length = sqrt(u*u+3*v*v)
        target = error = -1.
        if length:
            target = log(2*(4*np.pi*n)**4/length)/GAMMA
            assert .5 < target < 60
            goal = [0., 1j*u/length, 1j*v/length]
            error = max(abs(np.interp(target, time, y)-value)
                        for y, value in zip(data.T, goal, strict=True))
        yield target, mean, receiver, odd, even, error


def save(name, keys, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow("N code prediction mean receiver W P error".split())
        for key, values in zip(keys, rows, strict=True):
            out.writerow((*key, *(round(x*1e7) for x in values)))
    print(name, rows[-3:])


if __name__ == "__main__":
    seed = coefficient()
    keys = [(n, j) for n in (2, 4, 8, 16, 32) for j in (0, 1, 2)]
    cases = [(n, sqrt(3)*seed/GAMMA if j == 2 else 0., 4*seed if j == 1 else 0.)
             for n, j in keys]
    for n, j in keys:
        d = 2**-47*(4*np.pi*n)**5
        cases.append((n, (0., -d, d)[j], 2*seed if not j else 0.))
    low, high = [np.array(list(results(cases, solve(size, cases), seed)))
                 for size in (44, 54)]
    for index, key in enumerate(keys*2):
        print("refinement", "test" if index < 15 else "control", key,
              max(abs(low[index]-high[index])))
    save("tests.csv", keys, high[:15])
    save("controls.csv", keys, high[15:])
