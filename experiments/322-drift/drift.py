"""322. Measure the growing mean, then apply two clocks and two margins."""
import csv
import math
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent
GAMMA = math.sqrt(17)/4
LAM, MU = GAMMA-.25, GAMMA+.25


def speed():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        value, = [(int(lo)+int(hi))/(2*int(scale))
                  for name, scale, lo, hi in csv.reader(f) if name == "speed"]
    return value


def coefficients(s):
    c = 1+s*s
    h = 1/256
    x = np.array([.5, 0., 0., 0., 0., 0., 0., 0.])

    def rhs(t, state):
        u, v, a, b, d, w, y, p = state
        r = math.exp(-t/4)
        g = 1-u*u-c*r*r
        load = s*r*r*(u*a+c*r*b/8)
        return np.array([v, g*u-v/2, u*u, r*u, w, (g-2*u*u)*d-w/2-r*r*u,
                         p, g*y-p/2+load])

    for j in range(16*256):
        t = j*h
        k1 = rhs(t, x)
        k2 = rhs(t+h/2, x+(h/2)*k1)
        k3 = rhs(t+h/2, x+(h/2)*k2)
        k4 = rhs(t+h, x+h*k3)
        x += (h/6)*(k1+2*k2+2*k3+k4)
    scale = math.exp(-16*LAM)/((LAM+MU)*(1+c*math.exp(-8)/GAMMA))
    return scale*(x[5]+MU*x[4]), scale*(x[7]+MU*x[6])


def waves(cases):
    # Advance exp(t/4)u and its time derivative. Their leading spatial
    # mode travels at the same phase step in all rows.
    sites = 16
    n = np.array([row[0] for row in cases])
    s = np.array([row[2] for row in cases])[:, None]
    omega = n[:, None]/4
    carrier = np.exp(2j*math.pi*np.arange(sites)/sites)
    y = np.tile(.5+carrier, (len(n), 1))
    p = y/4+s*(1j*omega-.25)*carrier
    modes = np.fft.fftfreq(sites, 1/sites)
    a = 1/(2-2**(1/3))
    stops = np.floor(96*n/math.pi).astype(int)
    assert np.all(np.diff(stops) <= 0)
    readings = np.empty((stops[0]+1, len(n), 3))
    readings[0] = .5, 1., 0.
    start = 0
    for stop in sorted(set(stops)):
        active = np.count_nonzero(stops >= stop)
        y, p = y[:active], p[:active]
        h = math.pi/(32*omega[:active])
        freq = omega[:active]*modes
        stages = []
        for dt in (a*h, (1-2*a)*h, a*h):
            phase = dt*freq
            stages.append((dt, np.cos(phase), dt*np.sinc(phase/math.pi),
                           -freq*np.sin(phase)))
        for j in range(start, stop):
            t = j*h
            for dt, cosine, sine, minus in stages:
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
                f, g = np.fft.fft(y), np.fft.fft(p)
                y = np.fft.ifft(cosine*f+sine*g)
                p = np.fft.ifft(minus*f+cosine*g)
                t += dt
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
            amp = abs(np.fft.fft(y))/sites
            readings[j+1, :active, :2] = amp[:, :2]
            readings[j+1, :active, 2] = amp[:, 2:].sum(axis=1)
        start = stop
    return [readings[:last+1, i] for i, last in enumerate(stops)]


def crossing(times, mean, level, t):
    acceptable = ((times[:-1] >= t-.10) & (times[1:] <= t+.10)
                  & (mean[:-1] < level) & (level <= mean[1:]))
    indices = np.flatnonzero(acceptable)
    if not len(indices):
        return "", "", "", ""
    j = indices[0]
    x, y = mean[j:j+2]
    return times[j]+(times[j+1]-times[j])*(level-x)/(y-x), j, x, y


def decisions(indices, data, margin):
    m, w, b = data[indices].T
    bound = b+margin*(1+m)
    label = np.where(w-m > bound, 1, np.where(m-w > bound, -1, 0))
    accepted = label[label != 0]
    changes = np.count_nonzero(np.diff(accepted))

    def witness(sign, order):
        hits = indices[label == sign]
        if not len(hits):
            return "", "", "", ""
        j = hits[order]
        return j, *data[j]

    return *witness(-1, 0), *witness(1, -1), changes


def save(filename, header, rows):
    with (BASE / filename).open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    s0 = speed()
    d, y = coefficients(s0)
    print("Slow coefficients d, y, d/y", d, y, d/y)
    cases = [(n, k, math.sqrt(s0*s0+4*k/n))
             for n in (2564, 1282, 641) for k in (0, -3/8, 3/8)]
    linear = (1+s0*s0)/LAM

    def correction(q):
        return linear-q*q/(2*LAM*(3*LAM+MU))

    profiles, windows = [], []
    for (n, k, s), data in zip(cases, waves(cases), strict=True):
        assert np.isfinite(data).all()
        dt = math.pi/(8*n)
        times = np.arange(len(data))*dt
        base = abs(complex(k*d, y))*4/n

        def forecast(level):
            t = math.log(level/base)/GAMMA
            return t, t-correction(level)*math.exp(-t/2)/GAMMA

        for a in (s0, 1.):
            t, corrected = forecast(a)
            j = math.floor(t/dt+.5)
            q = base*math.exp(GAMMA*times[j])
            m = data[j, 0]
            observed = (m/q-1)*math.exp(times[j]/2)
            bracket = crossing(times, data[:, 0], a, t)
            profiles.append((n, k, a, s, d, y, t, corrected, *bracket, j, q, m,
                             observed, correction(q), linear))
        region = np.flatnonzero((times >= forecast(s0)[0]-.12)
                                & (times <= forecast(1)[0]+.12))
        for name, beta in (("dense", 0), ("jitter", math.pi/16)):
            ticks = region
            if name == "jitter":
                ticks = ticks[np.isin(ticks % 64, (2, 18, 30, 46))]
            cosine, sine = math.cos(beta), math.sin(beta)
            narrow = math.hypot(s0*cosine, sine)
            wide = math.hypot(cosine, s0*sine)
            for eta in (.0001, .001):
                low, high = (narrow+eta)/(1-eta), (wide-eta)/(1+eta)
                windows.append((n, k, name, eta, low, high, *forecast(low), *forecast(high),
                                *decisions(ticks, data, eta)))
    save("profiles.csv", "n k a s d y t corrected crossing left m_left m_right "
         "tick q m observed predicted linear", profiles)
    save("windows.csv", "n k clock eta low high start start_corrected end end_corrected "
         "first m_first w_first b_first last m_last w_last b_last changes", windows)
    print("322 saved", len(profiles), "mean profiles and", len(windows), "detector windows.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
