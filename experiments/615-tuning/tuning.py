"""Degree-six normal form by sequential generators and full-lap wave integrals."""

import csv
from fractions import Fraction as Q
from math import log, sqrt
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
GAMMA = sqrt(6)/4
ONE = {(0,)*6: Q(1)}


def total(*polys):
    out = {}
    for p in polys:
        for j, x in p.items():
            out[j] = out.get(j, 0)+x
    return {j: x for j, x in out.items() if x}


def scale(c, p):
    return {j: c*x for j, x in p.items()}


def mul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            k = tuple(map(int.__add__, i, j))
            out[k] = out.get(k, 0)+x*y
    return {j: x for j, x in out.items() if x}


def power(p, count):
    out = ONE
    for _ in range(count):
        out = mul(out, p)
    return out


def input_energy():
    # Variable order z,z*,W,W*,P,P*. Physical positions at T=0.
    m, r, p = [scale(Q(1, 2), total(*(
        {tuple(int(i == j) for i in range(6)): Q(1)} for j in (k, k+1))))
        for k in (0, 2, 4)]
    q = [total(m, r, p), total(m, scale(-1, r), p), total(m, scale(-2, p))]
    q1 = total(*q)
    q2 = total(*(power(x, 2) for x in q))
    q3 = total(*(power(x, 3) for x in q))
    q4 = total(*(power(x, 4) for x in q))
    action = {(1, 1, 0, 0, 0, 0): Q(6), (0, 0, 1, 1, 0, 0): Q(1),
              (0, 0, 0, 0, 1, 1): Q(3)}
    return [action, scale(Q(1, 2), total(q3, mul(q1, q2))),
            scale(Q(1, 8), total(q4, mul(q2, q2))), {}, {}]


def freq(k):
    return 2*(k[0]-k[1])+k[2]-k[3]+k[4]-k[5]


def deriv(p, j):
    return {k[:j]+(k[j]-1,)+k[j+1:]: k[j]*x for k, x in p.items() if k[j]}


def lie(p, g):
    return total(*(scale(Q(1, b), total(
        mul(deriv(p, j), deriv(g, j+1)),
        scale(-1, mul(deriv(p, j+1), deriv(g, j)))))
        for j, b in ((0, 3), (2, 1), (4, 3))))


def flow(series, generator, order):
    out = series.copy()
    for j, poly in enumerate(series):
        term = poly
        for count in range(1, (4-j)//order+1):
            term = scale(Q(1, count), lie(term, generator))
            n = j+count*order
            out[n] = total(out[n], term)
    return out


def evaluate(series):
    out = [Q(0)]*5
    for r, poly in enumerate(series):
        for k, x in poly.items():
            n = r+k[0]+k[1]
            if n <= 4 and k[4]+k[5] == 0:
                out[n] += x*Q(-5, 32)**(n-r)
    return out


def normal_form():
    original = input_energy()
    series = original
    changes = []
    for r in range(1, 5):
        generator = {k: x/freq(k) for k, x in series[r].items() if freq(k)}
        series = flow(series, generator, r)
        assert all(not freq(k) for k in series[r])
        changes.append((r, generator))
    # Pull the action back to the physical launch by the inverse maps.
    action = [original[0], {}, {}, {}, {}]
    for r, generator in reversed(changes):
        action = flow(action, scale(-1, generator), r)
    x = evaluate(action)
    e = evaluate(original)
    fourth = series[2][2, 2, 0, 0, 0, 0]/36
    sixth = series[4][3, 3, 0, 0, 0, 0]/216
    assert fourth == Q(-1, 16) and x[0] == 1 and x[1] == x[3] == 0
    mean = [x[0], 0, x[2]+fourth, 0, x[4]+2*fourth*x[2]+sixth]
    assert mean[:4] == e[:4]
    gap = e[4]-mean[4]
    print("Launch energy", e, "action", x, "pure coefficients", fourth, sixth)
    print("Lambda", gap, "C", GAMMA*2*float(gap)/3, flush=True)
    return gap


def trajectories(size, cases):
    n, b, c = np.array(cases).T
    a = 1/(4*np.pi*n)
    mean = a*(-5/32+b*a*a)
    q = np.array([[1.], [-1.], [0.]])+mean
    v = np.array([[1.], [1.], [-2.]])*(a**3*c)

    # Integrate the exact linear propagator against the normalized force.
    pol = np.polynomial.legendre
    nodes, weights = pol.leggauss(size)
    phi = pol.legvander(nodes, size)
    primitive = np.column_stack((1+nodes, phi[:, 2:]-phi[:, :-2]))*.5
    grid = np.pi*(primitive@phi[:, :-1].T)*weights
    theta = np.pi*(nodes+1)
    sin1, sin2 = np.sin(theta), np.sin(2*theta)/2
    cos1, cos2 = np.cos(theta), np.cos(2*theta)
    lag = theta[:, None]-theta
    edge = grid*np.sin(lag)
    avg = grid*np.sin(2*lag)/2-edge
    start = np.column_stack((cos1, sin1, cos2-cos1, sin2-sin1))
    pos, vel = -weights*np.pi*sin1, weights*np.pi*cos1
    dx, dv = -weights*np.pi*sin2-pos, weights*np.pi*cos2-vel

    def energy():
        u = q*(2+a*q)
        return .5*(v*v).sum(axis=0)+.125*((u*u).sum(axis=0)+u.sum(axis=0)**2)

    ref = energy()
    history = np.zeros((88*int(max(n))+1, 3, len(cases)), complex)
    worst = 0.
    for lap in range(1, len(history)):
        raw = start[:, :2]@np.array([q.ravel(), v.ravel()])
        common = start[:, 2:]@np.array([q.mean(axis=0), v.mean(axis=0)])
        base = raw.reshape(size, 3, -1)+common[:, None, :]
        y = base
        for _ in range(35):
            square = y*y
            rhs = -a*(y*(y+y.sum(axis=1, keepdims=True))
                      +.5*(1+a*y)*(square+square.sum(axis=1, keepdims=True)))
            flat, m = rhs.reshape(size, -1), rhs.mean(axis=1)
            update = base+(edge@flat).reshape(y.shape)+(avg@m)[:, None, :]
            if np.max(abs(y-update)) < 5e-15:
                break
            y = update
        else:
            raise AssertionError(("iteration", size, lap))
        mask = lap <= 88*n
        q += mask*((pos@flat).reshape(q.shape)+dx@m)
        v += mask*((vel@flat).reshape(v.shape)+dv@m)
        u = q-1j*v
        history[lap, 0] = q.mean(axis=0)-.5j*v.mean(axis=0)
        history[lap, 1] = (u[0]-u[1])/2
        history[lap, 2] = (u[0]+u[1]-2*u[2])/6
        worst = max(worst, float(np.max(abs(energy()/ref-1))))
    print("Grid", size, "energy drift", worst, flush=True)
    assert worst < 1e-8
    return history


def measurements(cases, traces, coefficient):
    for j, (n, b, c) in enumerate(cases):
        a = 1/(4*np.pi*n)
        trace = traces[n:88*n+1, :, j]
        time = np.arange(n, 88*n+1)/(2*n)
        z, w, p = trace.imag.T

        def crossing(signal):
            hits = np.flatnonzero(signal <= 0)
            if len(hits) == 0:
                return -1.
            i = hits[0]
            if not i:
                return .5
            return time[i-1]+signal[i-1]/(2*n*(signal[i-1]-signal[i]))

        center, receiver = crossing(z), crossing(z-p)
        odd = np.interp(center, time, w) if center > 0 else 0.
        even = np.interp(center, time, p) if center > 0 else 0.
        u = GAMMA*(2*float(coefficient)/3+b)
        v = -c/2
        amplitude = sqrt(u*u+3*v*v)
        target = log(2/(amplitude*a**3))/GAMMA
        assert .5 < target < 44
        goal = [0., 1j*u/amplitude, 1j*v/amplitude]
        gap = max(abs(np.interp(target, time, y)-value)
                  for y, value in zip(trace.T, goal, strict=True))
        yield b, target, center, receiver, odd, even, gap


def save(name, cases, values):
    with (ROOT/name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow("N code b prediction mean receiver W P error".split())
        for (n, code), row in zip(cases, values, strict=True):
            writer.writerow((n, code, *(round(x*1e7) for x in row)))
    print(name, values[-3:])


if __name__ == "__main__":
    coefficient = normal_form()
    keys = [(n, code) for n in (8, 16, 32, 64, 128) for code in (-1, 0, 1)]
    cases = [(n, code/2, 0) for n, code in keys]
    for n, code in keys:
        a = 1/(4*np.pi*n)
        exact = -5*a*a/32
        b = 0 if code else (round(exact*2**42)*2**-42-exact)/a**4
        cases.append((n, b, code/8))
    low, high = [np.array(list(measurements(cases, trajectories(size, cases), coefficient)))
                 for size in (38, 46)]
    gap = float(np.max(abs(low-high)))
    print("Maximum discrepancy", gap, flush=True)
    assert gap < .01
    save("tests.csv", keys, high[:15])
    save("controls.csv", keys, high[15:])
