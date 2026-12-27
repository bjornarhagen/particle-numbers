"""Predict the first outgoing harmonic and isolate it in nonlinear evolution."""
from concurrent.futures import ThreadPoolExecutor
import csv
from math import asin, ceil, cos, pi, sin, sqrt
import os

import numpy as np

import profiles as p
import radial
import spectrum


def solve(matrix, rhs):
    """Eliminate site by site with neighbor couplings −I."""
    a, b, c, d, k = matrix
    n = len(a)
    m = np.zeros((n, 3, 3), complex)
    m[:, 0, 0], m[:, 1, 1], m[:, 2, 2] = a, c, d
    m[:, 0, 1] = m[:, 1, 0] = b
    m[:, 1, 2] = m[:, 2, 1] = k
    work = np.zeros((n, 3), complex)
    for j in range(n):
        m[j] = np.linalg.inv(m[j]-(m[j-1] if j else 0))
        work[j] = m[j]@(rhs[:, j]+work[j-1])
    for j in range(n-2, -1, -1):
        work[j] += m[j]@work[j+1]
    return work.T


def harmonics(r, f, w, dt):
    """Store the coefficient of the highest positive harmonic of each order."""
    h = r[0]
    mat, gap = spectrum.operators(r, f, w, dt)
    gap, _, sigma, _ = spectrum.frequency(r, f, w, dt)
    n = ceil(gap/sigma)
    # Inverse iteration for the linear mode. Normalize the real envelope
    # at the center to cos(sigma t), including the negative harmonic.
    rhs = np.array([r*f[0]*f[1], r*f[1], np.zeros_like(r)])
    for _ in range(3):
        mode = solve(mat(sigma*(1+1e-6)), rhs).real/r
        mode /= 2*p.center(mode)[1]
        rhs = mode*r
    terms = [np.vstack([f, np.zeros_like(r)]), mode]
    frequency = 2*asin(w*dt/2)/dt+n*sigma
    k = 2*asin(.5*h*sqrt((2*sin(.5*frequency*dt)/dt)**2-1))/h
    for j in range(2, n+1):
        # Fields in the rotating frame are U, A and Z = i Im(v).
        # The positive coefficient of |v|² is that of A² − Z².
        source = np.zeros_like(mode, complex)
        for i, (u, a, z) in enumerate(terms):
            for l, (v, b, y) in enumerate(terms):
                m = j-i-l
                if not 0 <= m < j:
                    continue
                s = u*v
                t = a*b-z*y
                source[0] -= (s+p.G*t)*terms[m][0]
                source[1:] -= (p.G*s+16*t)*terms[m][1:]
        block = mat(j*sigma)
        if j == n:
            # spectrum.operators used ratio 1 for the open channel. Replace
            # with the outgoing exp(−ikh) for a positive time frequency.
            block = [x.astype(complex) for x in block]
            for i in (2, 3, 4):
                block[i][-1] -= .5*(np.exp(-1j*k*h)-1)
        terms.append(solve(block, h*h*r*source)/r)
    outgoing = r[-1]*sum(terms[-1][1:, -1])*np.exp(1j*k*r[-1])
    return n, gap, sigma, k, mode, outgoing


GRIDS = {"main": (.25, 896, .1), "wide": (.25, 1280, .1), "fine": (.125, 896, .05)}
FREQUENCIES = (.988, .9895, .98985)
SENSORS = np.arange(160, 321, 4)
STRIDE, END = 5, 80000
KEY = "h width dt w"
PREDICT = "n gap sigma k real imag"
RUN = KEY+" amplitude quadrant"
START = "q before corrected error center_min center_max"
SIGNAL = ("start stop carrier sigma size k real imag inward residual "
          "inner_size outer_size lower higher")


def launch(r, u, v, dt, w, mode, scale, angle):
    """Displace only the linear vibration. Restore charge on the previous layer."""
    turn = 2*asin(w*dt/2)
    sigma, fields = mode
    omega = sin(turn)/dt
    h = r[1]
    x, y, z = np.pad(2*scale*fields, ((0, 0), (1, 1)))

    def layers(j):
        a = angle+j*sigma*dt
        a1 = r*(u-1+x*cos(a))
        b1 = r*(v+y*cos(a)+1j*z*sin(a))*np.exp(1j*j*turn)
        return np.array([a1, b1.real, b1.imag])

    cur, old = layers(0), layers(-1)

    def charge():
        return 4*pi*h/dt*(old[1]@cur[2]-old[2]@cur[1])

    q = 4*pi*h*omega*np.sum((r*v)**2)
    before = charge()
    shift = (q-before)/(4*pi*h*np.sum(cur[1:]**2))
    old[1] += dt*shift*cur[2]
    old[2] -= dt*shift*cur[1]
    return cur, old, (q, before, charge())


def extract(t, center, field, h, dt, w, sigma, n):
    """Compare outgoing spatial phase and size with the measured driving oscillation."""
    tau = t-t.mean()
    weight = np.sin(pi*(t-t[0])/(t[-1]-t[0]))**8
    weight /= weight.sum()
    ref = 2*asin(w*dt/2)/dt
    phase = np.unwrap(np.angle(center*np.exp(-1j*ref*t)))
    carrier = ref+(weight*tau)@phase/((weight*tau)@tau)
    axis = (weight*np.exp(-1j*carrier*tau))@center
    amplitude = 2*weight*(abs(center)-weight@abs(center))

    def signal(rate):
        return np.exp(-1j*rate*tau)@amplitude

    lo, hi = .97*sigma, 1.03*sigma
    for _ in range(40):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if abs(signal(a)) < abs(signal(b)):
            lo = a
        else:
            hi = b
    rate = .5*(lo+hi)
    norm = axis/abs(axis)*signal(rate)**n
    frequency = carrier+n*rate
    k = 2*asin(.5*h*sqrt((2*sin(.5*frequency*dt)/dt)**2-1))/h
    pair = np.exp(1j*np.outer(SENSORS, [-k, k]))

    def rms(x):
        return sqrt(np.mean(abs(x)**2))

    def probe(detune):
        return (weight*np.exp(-1j*(frequency+detune*rate)*tau))@field/norm

    wave = probe(0.)
    fit = np.linalg.lstsq(pair, wave, rcond=None)[0]
    residual = rms(wave-pair@fit)/rms(wave)
    return (t[0], t[-1], carrier, rate, abs(signal(rate)), k,
            fit[0].real, fit[0].imag, abs(fit[1]), residual, rms(wave[:10]), rms(wave[-10:]),
            rms(probe(-.4)), rms(probe(.4)))


def settings(name, grid, w):
    for amplitude in ((.0002, .0004) if name == "main" else (.0002,)):
        for quadrant in ((0, 2, 1, 3) if name == "main" else (0, 2)):
            yield (*grid, w, amplitude, quadrant)


def trial(step, info, key, late=False):
    h, width, dt, w, scale, j = key
    r, u, v, sigma, n, mode = info
    cur, old, stats = launch(r, u, v, dt, w, (sigma, mode), scale, j*pi/2)
    gamma = .6*(np.maximum(r-352, 0)/(width-352))**6
    probes = np.rint(SENSORS/h).astype(int)
    removed = np.zeros(1)
    t = np.arange(0, (240000 if late else END)+1, STRIDE)
    centers = np.empty(len(t), complex)
    fields = np.empty((len(t), len(probes)), complex)
    error = 0.
    for i, time in enumerate(t):
        if time:
            cur, old = radial.evolve(step, cur, old, h, dt, round(STRIDE/dt), gamma, removed)
        if time % 500 == 0:
            q = 4*pi*h*((old[1]@cur[2]-old[2]@cur[1])/dt+removed[0])
            error = max(error, abs(q-stats[0]))
        x, y = (4*cur[1:, 1]-.5*cur[1:, 2])/(3*h)
        centers[i] = complex(x, y)
        fields[i] = cur[1, probes]+1j*cur[2, probes]
    assert np.isfinite(fields).all() and error < 1e-7
    rows = []
    windows = ((10000, 50000), (30000, 80000), (10000, 80000))
    if late:
        windows = ((80000, 160000), (160000, 240000), (80000, 240000))
    for start, stop in windows:
        use = (start <= t) & (t <= stop)
        result = extract(t[use], centers[use], fields[use], h, dt, w, sigma, n)
        rows.append((*key, *result))
    print(key, "coef", *(round(x, 4) for x in result[6:10]), flush=True)
    return (*key, *stats, error, abs(centers).min(), abs(centers).max()), rows


def extended(step):
    # Extend the fourth-harmonic launches as a separate, exploratory check.
    with (p.HERE/"extended.csv").open("w", newline="") as a, \
         (p.HERE/"late.csv").open("w", newline="") as b:
        launch_table, lines = [csv.writer(file, lineterminator="\n") for file in (a, b)]
        launch_table.writerow((RUN+" "+START).split())
        lines.writerow((RUN+" "+SIGNAL).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            w = .98985
            for grid in GRIDS.values():
                h, width, dt = grid
                r, u, v, _ = p.at_frequency(w, h, width)
                f = np.array([u, v])[:, 1:-1]
                n, gap, sigma, k, mode, coef = harmonics(r[1:-1], f, w, dt)
                info = (r, u, v, sigma, n, mode)
                cases = [(*grid, w, scale, j) for scale in (.0002, .0004, .0001) for j in (0, 2)]
                for row, samples in pool.map(lambda key: trial(step, info, key, True), cases):
                    launch_table.writerow(row)
                    lines.writerows(samples)
                    a.flush()
                    b.flush()


def higher(step):
    # Hold the analysis windows fixed. Predict four new harmonic orders.
    with (p.HERE/"higher.csv").open("w", newline="") as a, \
         (p.HERE/"starts.csv").open("w", newline="") as b, \
         (p.HERE/"measured.csv").open("w", newline="") as c:
        pred, summary, lines = [csv.writer(file, lineterminator="\n") for file in (a, b, c)]
        for writer, key, fields in ((pred, KEY, PREDICT), (summary, RUN, START), (lines, RUN, SIGNAL)):
            writer.writerow((key+" "+fields).split())
        prepared = {}
        cases = []
        for name in ("wide", "fine"):
            h, width, dt = grid = GRIDS[name]
            for w in (.98995, .99001, .99005, .990074):
                r, u, v, _ = p.at_frequency(w, h, width)
                f = np.array([u, v])[:, 1:-1]
                n, gap, sigma, k, mode, coef = harmonics(r[1:-1], f, w, dt)
                pred.writerow((*grid, w, n, gap, sigma, k, coef.real, coef.imag))
                a.flush()
                prepared[*grid, w] = r, u, v, sigma, n, mode
                for scale in ((.0003, .0002) if name == "wide" else (.0003,)):
                    for j in (0, 2):
                        cases.append((*grid, w, scale, j))
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            def run(key):
                return trial(step, prepared[key[:4]], key, True)
            for row, samples in pool.map(run, cases):
                summary.writerow(row)
                lines.writerows(samples)
                b.flush()
                c.flush()


def main():
    step = radial.compile_radial()
    radial.controls(step)
    which = os.environ.get("EMISSION_GRID", "all")
    if which == "late":
        return extended(step)
    if which == "higher":
        return higher(step)
    if which not in ("all", *GRIDS):
        raise ValueError("Choose all, main, wide, fine, late or higher")
    with (p.HERE/"predictions.csv").open("w", newline="") as a, \
         (p.HERE/"launches.csv").open("w", newline="") as b, \
         (p.HERE/"signals.csv").open("w", newline="") as c:
        pred, summary, lines = [csv.writer(file, lineterminator="\n") for file in (a, b, c)]
        for writer, key, fields in ((pred, KEY, PREDICT), (summary, RUN, START), (lines, RUN, SIGNAL)):
            writer.writerow((key+" "+fields).split())
        with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS", "2"))) as pool:
            for name, grid in GRIDS.items():
                if which not in ("all", name):
                    continue
                h, width, dt = grid
                for w in FREQUENCIES:
                    r, u, v, _ = p.at_frequency(w, h, width)
                    f = np.array([u, v])[:, 1:-1]
                    n, gap, sigma, k, mode, coef = harmonics(r[1:-1], f, w, dt)
                    pred.writerow((*grid, w, n, gap, sigma, k, coef.real, coef.imag))
                    a.flush()
                    info = (r, u, v, sigma, n, mode)
                    for row, samples in pool.map(lambda key: trial(step, info, key), settings(name, grid, w)):
                        summary.writerow(row)
                        lines.writerows(samples)
                        b.flush()
                        c.flush()
    if which == "all":
        extended(step)
        higher(step)


if __name__ == "__main__":
    main()
