"""Diagnose the 72-block discrepancy. Regenerate with python run.py 171."""
import csv
from math import ceil, cos, exp, floor, pi
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
N, L, END = 72, 8*pi, 24
WIDTH, ALPHA = L/N, .25
TIMES = (.5, 1., 2., 4., 8., 12., 16., 20., 24.)
ENERGY = 4*pi*27**2*466/6237
SITES = 576


def source(name):
    path = HERE/name
    if not path.exists():
        path = HERE.parent/"160-binary"/name.replace("160.", ".")
    with path.open(newline="") as stream:
        return [r for r in csv.DictReader(stream) if r["case"] == "156" and r["N"] == "72"]


def write(name, header, rows):
    with (HERE/(name+".csv")).open("w", newline="") as stream:
        output = csv.writer(stream, lineterminator="\n")
        output.writerow(header.split())
        output.writerows(rows)


def blocks(shift):
    def total(j):
        x = 2*pi*j/N
        p = 2*j/9+N/(27*pi)*(2*(1-cos(x))+(1-cos(2*x))/2)
        return floor(p+shift/4)

    b = np.diff([0]+[total(j) for j in range(1, N)]+[16])
    assert b.min() == 0 and b.max() == 1 and not (b*np.roll(b, 1)).any()
    return b


def cases():
    # Split and cumulative offset are encoded by their numerators.
    for r in (0, 4):
        for q in (8, 16, 32, 64, 128, 256):
            for scheme in ("CD" if q == 256 else "CTVAFZD"):
                yield r, q, scheme, 0, 0
    for q in (64, 128):
        for scheme in "CD":
            for r in (1, 2, 3, 5, 6, 7):
                yield r, q, scheme, 0, 0
            for shift in (1, 2, 3):
                yield 0, q, scheme, shift, 0
        for r in (0, 4):
            for band in (2, 36, 72, 144):
                yield r, q, "C", 0, band


def profile(s, r, integrated):
    # s in [0,1] within a block. z is the local pulse coordinate.
    x = r/8
    left = np.where(s < x, 0., x)
    span = np.where(s < x, x, 1-x)
    z = (s-left)/span
    t = 1-abs(2*z-1)
    if integrated:
        p = t**4*(2.5-3*t+t*t)/2
        return left/2+span*np.where(z < .5, p, .5-p)
    return t**3*(10-15*t+6*t*t)


def speed(b, r, q, scheme, band):
    if scheme == "A":
        shape = q*np.diff(profile(np.arange(q+1)/q, r, True))
    else:
        shape = profile((np.arange(q)+(0 if scheme == "V" else .5))/q, r, False)
    v = 27*((b[:, None]*shape).ravel()-1/9)
    if band:
        other = speed(b, 4-r, q, scheme, 0)
        y = np.fft.rfft(v)
        y[:band+1] = np.fft.rfft(other)[:band+1]
        v = np.fft.irfft(y, len(v))
    return v


def primitive(b, r, q):
    # Evaluate P on a full midpoint grid translated by 'offset' mesh units.
    start = (np.cumsum(b)-b)/2-np.arange(N)/9
    j = np.arange(q, dtype=float)

    def translated(offset):
        first = floor(offset+.5)
        s = (j+(offset+.5-first))/q
        values = start[:, None]+b[:, None]*profile(s, r, True)-s/9
        return 27*WIDTH*np.roll(values.ravel(), -first)
    return translated


def reaction(u):
    return (1-abs(u)**2)*u


def centered(v, b, r, q, scheme):
    h = L/len(v)
    steps = ceil(2*END/h)*(2 if scheme == "T" else 1)
    d = END/steps
    g = ALPHA*d
    u = np.ones(len(v), complex)
    yield 0., u
    if scheme == "Z":
        P = primitive(b, r, q)
        old = w = np.zeros_like(u)
        z = 0.
    else:
        w = u
        old = u-1j*d*(1+g)*v
    for tick in range(1, steps+1):
        t = tick*d if tick < steps else END
        lap = np.roll(w, -1)+np.roll(w, 1)-2*w
        if scheme == "F":
            lap -= (np.roll(lap, -1)+np.roll(lap, 1)-2*lap)/12
        f = reaction(u)
        if scheme == "Z":
            f += ALPHA**2*z
        new = (2*w-(1-g)*old+(d/h)**2*lap+d*d*f)/(1+g)
        old, w = w, new
        if scheme == "Z":
            z = .5j*exp(-ALPHA*t)*(P(t/h)-P(-t/h))
            u = 1+z+w
        else:
            u = w
        yield t, u


def diamonds(b, r, q):
    h = L/(N*q)
    d = h/2
    rho = exp(-ALPHA*d)
    P = primitive(b, r, q)(0.)
    even = np.ones(N*q, complex)
    odd = even+.5j*rho*(np.roll(P, -1)-P)
    yield 0., even
    for pair in range(1, ceil(END/h)+1):
        m = (odd+np.roll(odd, 1))/2
        u = (1+rho**2)*m-rho**2*even+d*d*rho*reaction(m)
        if pair*h >= END:
            yield END, even+(END/h-pair+1)*(u-even)
            return
        yield pair*h, u
        even = u
        m = (u+np.roll(u, -1))/2
        odd = (1+rho**2)*m-rho**2*odd+d*d*rho*reaction(m)


def winding(u):
    # Signed intersections with the positive real axis, half-open at endpoints.
    side = u.imag > 0
    i = np.flatnonzero(side != np.roll(side, -1))
    j = (i+1) % len(u)
    area = u.real[i]*u.imag[j]-u.real[j]*u.imag[i]
    return int(np.sum(side[j] & (area > 0))-np.sum(side[i] & (area < 0)))


def radius(u):
    delta = np.roll(u, -1)-u
    length = abs(delta)
    direction = np.zeros_like(u)
    np.divide(delta.real, length, out=direction.real, where=length > 0)
    np.divide(delta.imag, length, out=direction.imag, where=length > 0)
    distance = (-(u.conj()*direction).real).clip(0, length)
    return abs(u+direction*distance).min()


def measure(index, case, b):
    r, q, scheme, shift, band = case
    v = speed(b, r, q, scheme, band)
    if scheme in "DZ":
        mean, energy = 0., ENERGY
    else:
        mean, energy = np.mean(v), L*np.mean(v*v)/2
    y = np.fft.rfft(v)/len(v)
    cubic = (y[1]**2*y[2].conjugate()).imag
    path = diamonds(b, r, q) if scheme == "D" else centered(v, b, r, q, scheme)
    last, before = next(path)
    prev, events, saved = 0, [], []
    j = np.arange(SITES)*(q//8)
    for step, (t, u) in enumerate(path, 1):
        angle = winding(u)
        if prev != angle:
            events.append((index, step, last, t, prev, angle, radius(before), radius(u)))
        if len(saved) < len(TIMES) and t >= TIMES[len(saved)]:
            w = (TIMES[len(saved)]-last)/(t-last)
            z = before+w*(u-before)
            saved.append(z[j] if scheme == "V" else (z[j]+z[j-1])/2)
        last, before, prev = t, u, angle
    assert last == END and len(saved) == len(TIMES) and np.isfinite(before).all()
    row = index, *case, step, mean, energy, cubic, prev, radius(before), len(events)
    return row, events, np.asarray(saved)


def run():
    masks = [blocks(i) for i in range(4)]
    assert "".join(map(str, masks[0])) == source("masks.csv")[0]["forward"]
    catalog = list(cases())
    assert len(set(catalog)) == len(catalog) == 126
    trials, events, fields = [], [], {}
    for index, case in enumerate(catalog, 1):
        print("171 trial", index, case, flush=True)
        row, changes, fields[case] = measure(index, case, masks[case[3]])
        trials.append(row)
        events.extend(changes)

    samples, interventions = [], []
    for row in trials:
        index, r, q, scheme, shift, band, _, mean, energy, cubic, *_ = row
        f = fields[r, q, scheme, shift, band]
        anchor = (r, 256 if r in (0, 4) else 128, "D", 0, 0)
        delta = abs(f-fields[anchor])
        for t, err, u in zip(TIMES, delta, f, strict=True):
            samples.append((index, t, catalog.index(anchor)+1, err.max(),
                            np.sqrt(np.mean(err*err)), abs(u).min()))
        if shift or band:
            distances = (abs(f[-1]-fields[s, q, scheme, 0, 0][-1]).max() for s in (0, 4))
            interventions.append((index, mean, energy, cubic, *distances))
    assert len(interventions) == 28
    write("trials", "id eighth q method quarter band layers mean initial cubic winding radius changes", trials)
    write("samples", "id time reference maximum rms radius", samples)
    write("events", "id layer start stop before after left_radius right_radius", events)
    write("interventions", "id mean initial cubic to_single to_double", interventions)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    run()
