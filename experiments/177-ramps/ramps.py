"""Winding from scalar responses of phase-shifted copies. Run python run.py 177."""
import csv
from math import asin, ceil, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
D, H, G = 1/40, 1/16, .00075
TAU = (D/H)**2/(1+G)
A = 1-2*TAU


def save(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def source(name):
    path = HERE/name
    if not path.exists():
        path = HERE.parent/"160-binary"/name.replace("160.", ".")
    with path.open(newline="") as f:
        return [r for r in csv.DictReader(f) if (r["case"], r["N"]) == ("156", "72")]


def update(u, old, d, h, g):
    lap = (np.roll(u, 1)+np.roll(u, -1)-2*u)/h**2
    force = u*(1-abs(u)**2)
    return (2*u-(1-g)*old+d*d*(lap+force))/(1+g)


def winding(u):
    return round(np.angle(np.roll(u, -1)*u.conjugate()).sum()/(2*pi))


def radius(u):
    d = np.roll(u, -1)-u
    l = abs(d)
    direction = np.zeros_like(d)
    np.divide(d.real, l, out=direction.real, where=l > 0)
    np.divide(d.imag, l, out=direction.imag, where=l > 0)
    return min(abs(u+direction*(-(u.conj()*direction).real).clip(0, l)))


def checkpoints():
    b = [int(x) for x in source("masks.csv")[0]["forward"]]
    for row in source("trials160.csv"):
        if row["label"] != "forward":
            continue
        m = int(row["M"])
        x = 1-abs((np.arange(8)+.5)/4-1)
        z = x**3*(10-15*x+6*x*x)
        v = 27*(np.kron(np.repeat(b, m), z)-1/9)
        h = 8*pi/len(v)
        steps = ceil(48/h)
        d = 24/steps
        u = np.ones(len(v), complex)
        old = u-1j*d*(1+d/4)*v
        for _ in range(steps):
            u, old = update(u, old, d, h, d/4), u
        assert winding(u) == int(row["winding"]) and abs(radius(u)-float(row["radius"])) < 1e-7
        yield u


def continuum():
    q = .25
    y = np.arange(1024)*2*pi/1024
    r, dr, ddr = 1+np.cos(3*y)/5, -3*q*np.sin(3*y)/5, -9*q*q*np.cos(3*y)/5
    rt, omega = np.sin(y)/5, np.cos(3*y)/7

    def acceleration(phase, first, second):
        rot = np.exp(1j*phase)
        u = r*rot
        v = rot*(rt+1j*r*omega)
        lap = rot*(ddr+2j*first*dr+1j*second*r-r*first*first)
        acc = lap+(1-abs(u)**2)*u-.5*v
        return (u.conjugate()*acc).real/r+(u.conjugate()*v).imag**2/r**3

    def diff(f, df, ddf):
        a = [acceleration(theta+b*f, dx+b*df, dxx+b*ddf) for b in (-1, 1)]
        return a[0]-a[1]

    for m in (0, 1, -1, 3, -3, 137, -137):
        theta = m*y+np.sin(2*y)
        dx, dxx = q*(m+2*np.cos(2*y)), -4*q*q*np.sin(2*y)
        ramps = diff(y, q, 0)
        s, c = np.sin(y), np.cos(y)
        local = c*diff(s, q*c, -q*q*s)-s*diff(c, -q*s, -q*q*c)
        for sign in (0, -.99, .99, -2, 2):
            eps = sign*q*q*.8
            reading = np.mean((ramps+2*eps)/r)/(4*q*q)
            alt = np.mean(local/r)/(4*q*q) if not sign else ""
            yield m, sign, eps, reading, round(reading), alt


def profiles():
    for n in (32, 137, 576, 1152):
        y = np.arange(n)*2*pi/n
        for m in (-1, 0, 1):
            yield "twist", m, np.exp(1j*m*y)
        for m in (-3, 3):
            yield "variable", m, (1+np.cos(3*y)/5)*np.exp(1j*(m*y+np.sin(2*y)))
        if n % 8 == 0:
            # Products of each pair of consecutive edges equal -i.
            phase = np.array([0., .25, -.5, -.25, -1., -.75, -1.5, -1.25])
            for sign in (1, -1):
                yield "alternating", -sign*n//8, np.tile(np.exp(1j*sign*pi*phase), n//8)
    for u in checkpoints():
        yield "160", winding(u), u


def intensities(u, count, signed=1):
    v = u/abs(u)
    n = len(v)
    readings = []
    for a in range(count):
        phase = 2*pi*((a*(n//5)*np.arange(n)) % n)/n
        f = v*np.exp(1j*signed*phase)
        readings.append(abs(update(f, f, D, H, G))**2)
    return np.array(readings)


def decode(radii2, eps=0., unknown=False):
    count, n = radii2.shape
    assert count in (4, 5) and n >= 5 and (not unknown or count == 5)
    t = np.arange(count)*(2*pi*(n//5)/n)
    if count == 4:
        modes = (-2, -1, 1, 2)
        rhs = radii2-(A**2+2*TAU**2)
    else:
        modes = (-2, -1, 0, 1, 2)
        rhs = radii2
    inv = np.linalg.inv(np.exp(1j*np.outer(t, modes)))
    coeffs = inv@rhs
    gain = coeffs[2].real.mean()/(A**2+2*TAU**2) if unknown else 1.
    total, product = coeffs[-2]/(A*TAU*gain), coeffs[-1]/(TAU*TAU*gain)
    discr = np.sqrt(total**2-4*product)
    z = np.stack(((total+discr)/2, (total-discr)/2))
    readout = np.angle(z).sum()/(4*pi)
    b1, b2 = abs(inv[-2:]).sum(axis=1)
    s, p = eps*b1/(A*TAU), eps*b2/(TAU*TAU)
    radius = np.sqrt(p+s*np.maximum(1, abs(z).max(axis=0)))
    distance = np.where(z.real <= 0, abs(z.imag), abs(z))
    gap = np.min(distance-radius)
    assert p < 1
    bound = n*asin(p)/(4*pi)
    good = int(radius.max() < 1 and gap > 0 and bound < .5)
    return (readout, round(readout), radius.max(), gap, bound, good), gain, coeffs[-2:]


def controls(data):
    for name, m, u in data:
        if name == "160":
            break
        n = len(u)
        if name == "alternating":
            _, _, c = decode(intensities(u, 5))
            yield "harmonics", name, n, m, abs(c[0]).max(), c[1].imag.mean()
        if name in {"alternating", "variable"} and n == 32:
            out, gain, _ = decode(3*intensities(u, 5), unknown=True)
            yield "gain", name, n, m, gain, out[0]
            rev, _, _ = decode(intensities(u, 5, -1))
            yield "exchange", name, n, m, rev[0], rev[1]
    delta = 1e-9
    theta = pi*(1+(np.arange(32)-1)/31)
    theta[0] = 0
    p = np.exp(1j*theta)
    v = p.copy()
    p[1], v[1] = -np.exp(1j*delta), -np.exp(-1j*delta)
    for k in (4, 5):
        difference = abs(intensities(p, k)-intensities(v, k)).max()
        yield "cut"+str(k), "pair", 32, winding(p), winding(v), difference


def run():
    data = list(profiles())
    grid, noise = [], []
    for i, (name, m, u) in enumerate(data, 1):
        n = len(u)
        assert winding(u) == m and radius(u) > 0
        for count in (4, 5):
            obs = intensities(u, count)
            out, _, _ = decode(obs)
            grid.append((i, name, n, m, radius(u), count, *out))
            sign = (-1.)**(np.arange(count)[:, None]+np.arange(n))
            for eps in (1e-10, 1e-8, 1e-6, 1e-4, 1e-3):
                for flip in (-1, 1):
                    out, _, _ = decode(obs+flip*eps*sign, eps)
                    noise.append((i, count, eps, flip, *out))
    cols = " read rounded worst_radius margin bound passes"
    save("grid", "id case n winding radius ramps"+cols, grid)
    save("noise", "id ramps error flip"+cols, noise)
    save("controls", "test case n m first second", controls(data))
    save("continuum", "m scale signed_error read rounded four", continuum())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
