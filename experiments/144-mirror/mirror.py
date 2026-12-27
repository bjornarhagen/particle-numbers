"""Track a mirror pair in a small time and position window. Use python run.py 144."""
import csv
from math import copysign, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
MARKS = {"A": (0, 7, 10, 12, 16, 18), "B": (10, 12, 16, 18), "C": (12, 16, 18)}


def jobs():
    for q in (52, 54, 55, 56, 57, 58, 60, 64, 72, 80):
        yield "B", q, .5, 5*q
    for q in (55, 56, 57, 58):
        yield "B", q, 0., 5*q
    for q in (56, 57, 64):
        yield "A", q, .5, 5*q
    for q in (57, 64):
        yield "C", q, .5, 5*q
        for shift in (.25, .75):
            yield "B", q, shift, 5*q
    for q in (54, 56, 58):
        yield "B", q, .5, 5*q//2


def layers(mask, q, s, r):
    length, start = (216, 0) if mask == "A" else (96, 68)
    indexes = np.arange(start*q, (start+length)*q)
    z = indexes % (8*q)+s
    y = np.minimum(z, 8*q-z)/(4*q)
    pulse = np.isin(indexes//(8*q), MARKS[mask])*y**3*(10-15*y+6*y*y)
    gamma = .061
    d = 1/r
    g = d*gamma/2
    v = 2.235j*(pulse-1/9)/sqrt(466/6237)
    u = np.ones_like(v)
    old = u-d*(1+g)*v
    axis = (116-start)*q
    padding = np.empty(len(u)+2, complex)
    for i in range(43*r+1):
        if i >= 42*r:
            yield i, u[axis-q-1:axis+q+2]
        if i == 43*r:
            break
        padding[1:-1], padding[0], padding[-1] = u, u[-1], u[0]
        lap = padding[:-2]+padding[2:]-2*u
        force = (1-u.real*u.real-u.imag*u.imag)*u
        nxt = (2*u-(1-g)*old+(d*q)**2*lap+d*d*force)/(1+g)
        old, u = u, nxt


def det(a, b):
    return a.real*b.imag-a.imag*b.real


def roots(cell, lower, upper):
    """Left and right values become collinear. Solve a quadratic in time."""
    p, w, z, s = cell
    f, g = w-p, z-s
    a, b, c = det(f, g), det(f, s)+det(p, g), det(p, s)
    if a == b == 0:
        if c != 0:
            return [], 0
        # On the central mirror bond both endpoints can coincide throughout.
        if p == s and w == z and abs(det(p, w)) > 1e-10*abs(w-p):
            return [], 0
        return [], 1
    if a:
        delta = b*b-4*a*c
        if delta < 0:
            return [], 0
        y = -.5*(b+copysign(sqrt(delta), b))
        if y == 0:
            return [], 1
        times = [y/a, c/y]
    else:
        times = [-c/b]
    found, missed = [], 0
    for t in times:
        if not 0 <= t <= 1:
            continue
        value = p+t*f
        shift = s+t*g-value
        if abs(shift) < 1e-13:
            if abs(value) <= max(abs(lower), abs(upper))*abs(shift)+1e-11:
                missed += 1
            continue
        x = -(value/shift).real
        if not lower <= x <= upper:
            continue
        rate = (1-x)*f+x*g
        jac = det(rate, shift)
        if abs(jac) < 1e-16 or abs(value+x*shift) > 1e-10:
            missed += 1
            continue
        found.append((t, x, 1 if jac > 0 else -1, abs(jac)/(abs(rate)*abs(shift))))
    return found, missed


def candidates(a, b):
    lo = np.minimum(a.real, b.real)
    hi = np.maximum(a.real, b.real)
    flag = ((lo[:-1] <= 0) | (lo[1:] <= 0)) & ((hi[:-1] >= 0) | (hi[1:] >= 0))
    for j in np.flatnonzero(flag):
        cell = tuple(map(complex, (a[j], b[j], b[j+1], a[j+1])))
        if min(x.imag for x in cell) <= 0 <= max(x.imag for x in cell):
            yield j, cell


def diagnostic(cell, s, q, tick, r):
    y0 = (s/q)**2
    span = (1+2*s)/q**2
    candidates, missed = roots(cell, (-.02-y0)/span, (.02-y0)/span)
    found = []
    for t, x, sign, sine in candidates:
        when = (tick-1+t)/r
        if 42.75 <= when <= 42.9:
            found.append((tick, when, y0+span*x, sign, sine, missed))
    return found, missed


def unpack(cell):
    return tuple(v for x in cell for v in (x.real, x.imag))


def run(index, mask, q, s, r):
    events, probes = [], []
    probe = mask == "B" and r == 5*q and 55 <= q <= 58 and s in (0, .5)
    unresolved = 0
    for tick, values in layers(mask, q, s, r):
        if tick != 42*r:
            for j, corners in candidates(last, values):
                res, errors = roots(corners, 0., 1.)
                unresolved += errors
                for t, x, sign, sine in res:
                    left = j-q-1
                    offset = (left+s+x)/q
                    if abs(offset) <= 1:
                        events.append((index, tick, left, (tick-1+t)/r, offset, sign, sine, *unpack(corners)))
            if probe and tick*4 >= 171*r and (tick-1)*10 <= 429*r:
                j = q+1
                axis = tuple(map(complex, (last[j], values[j], values[j+1], last[j+1])))
                solutions, missed = diagnostic(axis, s, q, tick, r)
                if not solutions:
                    probes.append((index, tick, "", "", "", "", missed, *unpack(axis)))
                for result in solutions:
                    probes.append((index, *result, *unpack(axis)))
        last = values
    summary = (index, mask, q, s, r, len(events), unresolved, sum(p[2] != "" for p in probes))
    return summary, sorted(events, key=lambda z: z[4]), probes


def save(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields.split())
        writer.writerows(rows)


if __name__ == "__main__":
    np.seterr(invalid="raise", divide="raise", over="raise")
    summary, events, probes = [], [], []
    for index, job in enumerate(jobs(), 1):
        row, current, scans = run(index, *job)
        summary.append(row)
        events.extend(current)
        probes.extend(scans)
        print("144", *row, flush=True)
    suffix = " p1 p2 w1 w2 z1 z2 s1 s2"
    save("trials", "id mask q shift rate events unresolved fitted", summary)
    save("events", "id tick bond time offset sign sine"+suffix, events)
    save("probes", "id tick time y sign sine unresolved"+suffix, probes)
