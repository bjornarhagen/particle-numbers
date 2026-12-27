"""Unknown constant gain for four active ramps. Regenerate via python run.py 179."""
import csv
from math import acos, cos, gcd, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
T = 640/4003
A = 1-2*T
C = A*A+2*T*T
TOL = 1e-5


def save(name, header, data):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(data)


def parameters(n, k):
    angle = 2*pi*k/n
    z = cos(angle)
    d = -2*C*cos(angle/2)/(A*T*(2*z+1))
    e = C/(T*T*2*z*(2*z+1))
    return angle, d, e


def observe(v, k, count=4):
    # Use the 115 recurrence with the previous layer reset to this preparation.
    n = len(v)
    phase = 2*pi*k*np.arange(count)[:, None]*np.arange(n)/n
    u = np.exp(1j*phase)*v
    lap = 256*(np.roll(u, 1, axis=1)+np.roll(u, -1, axis=1)-2*u)
    updated = (2*u-.99925*u+(lap+(1-abs(u)**2)*u)/1600)/1.00075
    return abs(updated)**2


def matrix(angle):
    t = (np.arange(4)-1.5)*angle
    return 2*np.stack((np.cos(t), -np.sin(t), np.cos(2*t), -np.sin(2*t)), axis=1)


def assignments(sums, products, k, angle):
    n = len(sums)
    if abs(abs(products)-1).max() > TOL:
        return set()
    diff = np.sqrt(sums*sums-4*products)
    a, b = (sums+diff)/2, (sums-diff)/2
    if max(abs(abs(a)-1).max(), abs(abs(b)-1).max()) > TOL:
        return set()
    choices = set()
    for first, last in ((a[0], b[0]), (b[0], a[0])):
        edges = [first]
        for i in range(1, n):
            prev = edges[-1]
            if min(abs(a[i]-prev), abs(b[i]-prev)) > TOL:
                break
            edges.append(sums[i]-prev)
        if len(edges) < n or abs(edges[-1]-last) > TOL:
            continue
        if abs(np.prod(edges)-(-1)**k) > TOL:
            continue
        actual = np.array(edges)*np.exp(-1.5j*angle)
        if abs(actual+1).min() < TOL:
            continue
        choices.add(round(np.angle(actual).sum()/(2*pi)))
    return choices


def recover(intensities, k):
    n = intensities.shape[1]
    angle, d, e = parameters(n, k)
    a, b, c, h = np.linalg.solve(matrix(angle), intensities)
    f = (a+1j*b)/(A*T)
    u = (c+1j*h)/(T*T)
    # At the first site, |e gain + u[0]| = gain.
    x, y = u[0].real, u[0].imag
    denom = e*e-1
    discr = x*x-denom*y*y
    if discr < -TOL:
        return []
    answers = []
    for sign in (-1, 1):
        gain = (-e*x+sign*sqrt(max(0., discr)))/denom
        if gain > 0:
            for w in sorted(assignments(f/gain+d, u/gain+e, k, angle)):
                if all(abs(gain-prior) > TOL or w != old for prior, old in answers):
                    answers.append((gain, w))
    return answers


def record(n, mode, k, name, v, gain):
    answers = recover(gain*observe(v, k), k)
    return n, mode, k, name, gain, len(answers), " ".join(f"{g:.17g},{w}" for g, w in answers)


def alternating(n, k):
    angle, d, e = parameters(n, k)
    phi = acos(d/(1+e))
    shift = np.exp(-1.5j*angle)
    X = shift*np.exp(1j*np.array([phi, -phi]))
    Y = shift*np.array([1., -1.])
    x, y = (np.cumprod(np.tile(z, n//2)) for z in (X, Y))
    return x/abs(x), y/abs(y), (e-1)/(e+1)


def direct(v):
    return round(np.angle(np.roll(v, -1)*v.conj()).sum()/(2*pi))


def challenge(n, k, odd):
    x, y, gain = alternating(n, k)
    lhs, rhs = observe(x, k, 5), observe(y, k, 5)
    equal = abs(lhs[:4]-rhs[:4]).max()
    diff = abs(lhs-gain*rhs)
    moved = abs(observe(x, odd)-gain*observe(y, odd)).max()
    return ((n, k, gain, direct(x), direct(y), diff[:4].max(), diff[4].max(), equal, moved),
            (x, y, gain))


def audit(n, mode, k):
    t, d, e = parameters(n, k)
    u = np.cos((np.arange(4)-1.5)*t)
    err = np.max(abs((u-cos(t/2))*(u-cos(3*t/2))))
    zs = np.cos(2*pi*np.arange(n)/n)
    bound = abs(2*zs*(2*zs+1)).max()
    closed = False
    if n % 2 == 0:
        closed = (-1)**k == 1 and (-1)**(n//2) == (-1)**k
    return n, mode, k, n//gcd(n, k), np.linalg.cond(matrix(t)), err, e, d/(1+e), bound, int(closed)


def run():
    controls, pairs, tests = [], [], []
    for n in range(5, 258):
        k = n//5
        odd = k if k % 2 else k-1
        angle = np.arange(n)*2*pi/n
        extra = []
        if n % 4 == 0 and k % 2 == 0:
            row, (x, y, gain) = challenge(n, k, odd)
            extra = [("X", x, 1.), ("Y", y, gain)]
            pairs.append(row)
        for mode, step in (("original", k), ("odd", odd)):
            controls.append(audit(n, mode, step))
            for m in (-1, 0, 1):
                v = np.exp(1j*(m*angle+np.cos(2*angle)/5))
                tests.append(record(n, mode, step, str(m), v, 1.4))
            for name, u, g in extra:
                tests.append(record(n, mode, step, name, u, g))
    # The supplementary length is not admissible for the alternating construction.
    assert (576//5) % 2
    save("controls", "n spacing k order condition residual e r factor closed", controls)
    save("pairs", "n k ratio x y four fifth equal odd", pairs)
    save("tests", "n spacing k input gain count answers", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
