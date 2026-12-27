"""Spectra and single-site active readings. Regenerate with python run.py 175."""
import cmath
import csv
from itertools import product
from math import atan2, ceil, cos, hypot, pi, sin, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D, H = 1/40, 1/16
G = .03*D
TAU = (D/H)**2/(1+G)
ETA = pi/4
NOISE = (1e-10, 1e-8, 1e-5, 1e-3)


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


def branches():
    for L, gamma, sectors in ((8*pi, .5, (0, 1, -1, 3, -3)), (216, 160, range(-3, 4))):
        for m in sectors:
            k = m*2*pi/L
            a = 1-k*k
            for j in (0, 1, -1, 2, -2, 4, -4, 8, -8):
                q = 2*pi*j/L
                matrix = [[q*q+2*a, 2*k*q], [2*k*q, q*q]]
                lo, hi = np.linalg.eigvalsh(matrix)
                magnitude = round(L*sqrt(max(0., 1+q*q-(lo+hi)/2))/(2*pi))
                poles = []
                for value in (lo, hi):
                    z = cmath.sqrt(gamma**2/4-value)
                    for s in (z-gamma/2, -z-gamma/2):
                        poles.extend((s.real, s.imag))
                signed = ""
                if j > 0:
                    minus, base, plus = [sqrt(a)*(1-a-(k+b*ETA*q)**2) for b in (-1, 0, 1)]
                    signed = L*ETA*q*(minus-plus)/(4*pi*(2*base-plus-minus))
                yield L, gamma, m, j, lo, hi, *poles, magnitude, signed, 1-2*k*k/a


def update(u, old, d, h, g, *, spatial=True, reaction=True):
    lap = (np.roll(u, 1)+np.roll(u, -1)-2*u)/h**2 if spatial else 0
    force = u*(1-abs(u)**2) if reaction else 0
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


def sense(u, site, j, **kwargs):
    phase = ETA*np.sin(2*pi*j*(np.arange(len(u))-site)/len(u))
    readings = []
    for sign in (-1, 0, 1):
        v = u*np.exp(sign*1j*phase)
        readings.append(abs(update(v, v, D, H, G, **kwargs)[site]))
    return tuple(readings)


def read(measured, delta, n):
    minus, base, plus = measured
    c = (2*base-plus-minus)/(1-cos(delta))
    d = (minus-plus)/sin(delta)
    x = atan2(d, c)*n/(2*pi)
    return c, d, x, round(x)


def samples():
    for n in (32, 137, 576, 1152):
        for m in (0, 1, 3, n//4, (n-1)//2):
            for w in ([0] if m == 0 else [m, -m]):
                for rho in (1, .5):
                    u = rho*np.exp(1j*(1/3+2*pi*w*np.arange(n)/n))
                    for j in (1, n//4):
                        yield "twist", u, 0, j
    for u in checkpoints():
        n = len(u)
        for site in range(0, n, n//4):
            for j in (1, n//4):
                yield "160", u, site, j


def observations():
    rows, noise = [], []
    for index, (name, u, site, j) in enumerate(samples(), 1):
        n, m, rho = len(u), winding(u), abs(u[site])
        left = np.angle(u[site]*u[site-1].conjugate())*n/(2*pi)
        right = np.angle(u[site+1]*u[site].conjugate())*n/(2*pi)
        delta = ETA*sin(2*pi*j/n)
        r = sense(u, site, j)
        rows.append((index, name, n, m, site, j, rho, radius(u), left, right, *r, *read(r, delta, n)))
        if name == "twist":
            for err in NOISE:
                bound = err*hypot(4/(1-cos(delta)), 2/sin(delta))
                threshold = 4*rho*TAU*sin(pi/n)
                failed = 0
                for signs in product((-1, 1), repeat=3):
                    altered = [a+s*err for a, s in zip(r, signs, strict=True)]
                    result = read(altered, delta, n)
                    failed += int(result[-1] != m)
                noise.append((index, err, bound, threshold, int(bound < threshold), failed))
    save("observations", "id case n winding site j center radius left right minus base plus c d read rounded", rows)
    save("robustness", "id error bound threshold protected failed_corners", noise)


def controls():
    p, mu = .25, .5
    rho = sqrt(1+mu**2-p**2)
    factor = 1/(2*mu**2+rho**2)
    bias = factor*2*mu*p
    sound = factor*rho*sqrt(1+3*mu*mu-3*p*p)
    yield "Altman", 0, sound+bias, sound-bias
    n, j = 32, 8
    u = np.exp(2j*pi*3*np.arange(n)/n)
    first = update(u, u, D, H, G)
    second = update(u.conj(), u.conj(), D, H, G)
    yield "passive", 3, max(abs(abs(first)-abs(second))), max(abs(first.conjugate()-second))
    for m in (3, -3, 35):
        v = np.exp(2j*pi*m*np.arange(n)/n)
        if m == 35:
            yield "alias", m, winding(v), read(sense(v, 0, j), ETA, n)[2]
        else:
            normal = sense(v, 0, j)
            free = sense(v, 0, j, reaction=False)
            no_lap = sense(v, 0, j, spatial=False)
            yield "exchange", m, read(normal, ETA, n)[2], read(normal[::-1], ETA, n)[2]
            yield "drop", m, read(free, ETA, n)[2], max(no_lap)-min(no_lap)
    v = np.ones(n, complex)
    baseline = sense(v, 0, j)
    v[2:31] = np.exp(2j*pi*np.arange(1, 30)/30)
    alternative = sense(v, 0, j)
    yield "one_site", 0, winding(v), max(abs(a-b) for a, b in zip(baseline, alternative, strict=True))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("branches", "length gamma m j low high lo1r lo1i lo2r lo2i hi1r hi1i hi2r hi2i abs_m signed speed2",
         branches())
    observations()
    save("controls", "test m first second", controls())
