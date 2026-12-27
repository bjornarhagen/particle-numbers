"""Compare propagation errors on the fixed launch of study 133. Use python run.py 138."""
import csv
from math import copysign, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
MASKS = {"A": (0, 7, 10, 12, 16, 18), "P": (0, 7, 10), "J": (0, 7, 10, 11)}
GAMMA = .061


def settings():
    for name in ("A", "P"):
        for q in (8, 16, 32, 64):
            for a in (0, 1):
                yield name, "L", q, 5*q, a
            yield name, "R", q, 2*q, 0
        for a in (.25, .5, .75):
            yield name, "L", 8, 40, a
            yield name, "L", 16, 40, 4*a-3
    for q in (32, 64):
        yield "J", "R", q, 2*q, 0


def start(name, q):
    j = np.arange(216*q)
    mark = np.isin(j//(8*q), MASKS[name])
    t = 1-abs((j % (8*q)+.5)/(4*q)-1)
    f = mark*t**3*(10-15*t+6*t*t)
    return np.ones(len(j), complex), 1j*(447/200)*(f-1/9)/sqrt(466/6237)


def reaction(u):
    return (1-u.real*u.real-u.imag*u.imag)*u


def integrate(method, q, r, a, u, v):
    d = 1/r
    if method == "L":
        g = GAMMA*d/2
        prev = u-d*(1+g)*v
        buf = np.empty(len(u)+4, complex)
        for tick in range(120*r+1):
            buf[2:-2] = u
            buf[:2], buf[-2:] = u[-2:], u[:2]
            lap = buf[1:-3] + buf[3:-1] - 2*u
            if a:
                lap = (1+a/3)*lap - (a/12)*(buf[:-4]+buf[4:]-2*u)
            nxt = (2*u-(1-g)*prev+(q*d)**2*lap+d*d*reaction(u))/(1+g)
            # Only the terminal centered velocity is read.
            yield u, (nxt-prev)/(2*d) if tick == 120*r else None
            prev, u = u, nxt
    else:
        buf = np.empty(len(u)+6, complex)

        def acc(w, z):
            buf[3:-3] = w
            buf[:3], buf[-3:] = w[-3:], w[:3]
            stencil = (2*(buf[:-6]+buf[6:])-27*(buf[1:-5]+buf[5:-1])+
                       270*(buf[2:-4]+buf[4:-2])-490*w)
            return (q*q/180)*stencil+reaction(w)-GAMMA*z

        while True:
            yield u, v
            k1 = acc(u, v)
            z2 = v+(d/2)*k1
            k2 = acc(u+(d/2)*v, z2)
            z3 = v+(d/2)*k2
            k3 = acc(u+(d/2)*z2, z3)
            z4 = v+d*k3
            k4 = acc(u+d*z3, z4)
            u = u+(d/6)*(v+2*(z2+z3)+z4)
            v = v+(d/6)*(k1+2*(k2+k3)+k4)


def det(a, b):
    return a.real*b.imag-a.imag*b.real


def roots(p, w, z, s):
    """Solve for when the left and right moving vertices are collinear."""
    l, v = w-p, z-s
    a, b, c = det(l, v), det(p, v)+det(l, s), det(p, s)
    if a == 0:
        if b == 0:
            return [], int(c == 0)
        times = [-c/b]
    else:
        disc = b*b-4*a*c
        if disc < 0:
            return [], 0
        t0 = -.5*(b+copysign(sqrt(disc), b))
        if t0 == 0:
            return [], 1
        times = [t0/a, c/t0]
    zeros, unresolved = [], 0
    for t in times:
        if not -1e-10 <= t <= 1+1e-10:
            continue
        left, right = p+t*l, s+t*v
        edge = right-left
        if abs(edge) < 1e-14:
            unresolved += 1
            continue
        x = -(left/edge).real
        if not -1e-10 <= x <= 1+1e-10:
            continue
        jac = det(l+x*(v-l), edge)
        if (abs(jac) < 1e-14 or abs(left+x*edge) > 1e-11
                or min(x, t, 1-x, 1-t) < 1e-10):
            unresolved += 1
            continue
        zeros.append((t, x, 1 if jac > 0 else -1))
    return sorted(zeros), unresolved


def candidates(before, after):
    # A cell with all four corners strictly on one side of an axis is empty.
    for fn in (np.real, np.imag):
        a, b = fn(before), fn(after)
        high = (a > 0) & (b > 0)
        low = (a < 0) & (b < 0)
        valid = ~((high & np.roll(high, -1)) | (low & np.roll(low, -1)))
        if fn is np.real:
            keep = valid
        else:
            keep &= valid
    return np.flatnonzero(keep)


def winding(u):
    return round(np.angle(np.roll(u, -1)*u.conj()).sum()/(2*pi))


def experiment(key, name, method, q, r, a):
    i0 = np.arange(84, 93)*(q//2)
    trajectory = integrate(method, q, r, a, *start(name, q))
    events, probes = [], []
    missed = 0
    previous = None
    for tick in range(120*r+1):
        u, velocity = next(trajectory)
        if tick < 42*r:
            continue
        if tick == 42*r:
            early = winding(u)
        else:
            for j in candidates(previous, u):
                k = (j+1) % len(u)
                cell = previous[j], u[j], u[k], previous[k]
                solutions, errors = roots(*cell)
                missed += errors
                for t, x, sign in solutions:
                    events.append((key, tick, j, sign, (tick-1+t)/r, (j+.5+x)/q,
                                   *(v for w in cell for v in (w.real, w.imag))))
        if tick <= 47*r and tick % (r//4) == 0:
            z = (9*(u[i0-1]+u[i0])-u[i0-2]-u[i0+1])/16
            probes.extend((key, tick/r, i/q, w.real, w.imag) for i, w in zip(i0, z))
        previous = u
    grad = q*(np.roll(u, -1)-u)
    energy = (.5*(abs(velocity)**2+abs(grad)**2)+.25*(1-abs(u)**2)**2).sum()/q
    row = (key, name, method, q, r, a, early, winding(u), energy, min(abs(u)), len(events), missed)
    return row, sorted(events, key=lambda z: (z[4], z[5])), probes


def table(name, fields, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(fields.split())
        for row in rows:
            writer.writerow(format(x, ".15g") if isinstance(x, float) else x for x in row)


def main():
    np.seterr(invalid="raise", divide="raise", over="raise")
    trials, events, local = [], [], []
    for key, args in enumerate(settings(), 1):
        row, changes, probes = experiment(key, *args)
        trials.append(row)
        events.extend(changes)
        local.extend(probes)
        print("138", *row, flush=True)
    table("trials", "id mask method q r alpha w42 w120 energy min_vertex events unresolved", trials)
    table("events", "id tick bond sign time position p1 p2 w1 w2 z1 z2 s1 s2", events)
    table("local", "id time position real imag", local)


if __name__ == "__main__":
    main()
