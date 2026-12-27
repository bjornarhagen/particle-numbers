"""319. Timed winding tests on the damped nonlinear ring."""
import csv
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent


def read_inputs():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        values = {q: (int(lo)+int(hi))/(2*int(scale))
                  for q, scale, lo, hi in list(csv.reader(f))[1:]}
    return values["speed"], values["direction"]


def growing_mode(speed):
    h = 1/256
    c = 1+speed**2
    state = np.array([0.5, 0., 0., 0., 0., 0.])

    def rhs(t, x):
        u, v, a, b, y, p = x
        r = exp(-t/4)
        beta = 1-u*u-c*r*r
        load = speed*r*r*(u*a+c*r*b/8)
        return np.array([v, beta*u-v/2, u*u, u*r, p, beta*y+load-p/2])

    for j in range(20*256):
        t = j*h
        a = rhs(t, state)
        b = rhs(t+h/2, state+a*h/2)
        d = rhs(t+h/2, state+b*h/2)
        e = rhs(t+h, state+d*h)
        state += (h/6)*(a+2*b+2*d+e)
    lam, mu = (sqrt(17)-1)/4, (sqrt(17)+1)/4
    return exp(-20*lam)*(state[-1]+mu*state[-2])/(lam+mu)


def cases():
    s, ratio = read_inputs()
    y = growing_mode(s)
    print("critical launch", s, "direction ratio", ratio, "growing coefficient", y)
    gamma = sqrt(17)/4
    for n in (2048, 2047, 2040, 2039, 1024, 1023, 1022, 1021, 512, 511, 510, 509):
        for k in ((0, -.25, .25) if n in (509, 1021, 2039) else (0,)):
            s1 = sqrt(s*s+4*k/n)
            l = y*complex(k*ratio, 1)
            target = l/abs(l)
            start = log(n*s/(4*abs(l)))/gamma
            end = log(n/(4*abs(l)))/gamma
            yield n, str(k), s1, target, start, end
        if n == 1024:
            yield n, "rest", 0, 1, None, None
            yield n, "full", 1, -1, None, None


def record(y, track, late, due, j):
    # y=exp(t/4)u, so the common scale cancels in both g and b.
    size = y.shape[1]
    modes = np.fft.fft(y)/size
    amplitudes = abs(modes)
    normal = 1+amplitudes[:, 0]
    track[j, :len(y), 0] = (amplitudes[:, 1]-amplitudes[:, 0])/normal
    track[j, :len(y), 1] = amplitudes[:, 2:].sum(axis=1)/normal
    for i, t in due.get(j, ()):
        late[i, t] = modes[i, 0]*exp(-t*pi/4), np.linalg.norm(modes[i, 1:])*exp(-t*pi/4)


def simulate(config):
    counts = np.array([row[0] for row in config])
    omega = counts[:, None]/4
    speed = np.array([row[2] for row in config])[:, None]
    due, late = {}, {}
    for i, n in enumerate(counts):
        for t in (4, 6, 8):
            due.setdefault(4*n*t, []).append((i, t))
    track = np.empty((32*max(counts)+1, len(counts), 2))
    size = 16
    basis = np.exp(2j*pi*np.arange(size)/size)
    y = np.tile(0.5+basis, (len(counts), 1))
    p = y/4+speed*(1j*omega-0.25)*basis
    modes = np.fft.fftfreq(size, 1/size)
    a = 1/(2-2**(1/3))
    record(y, track, late, due, 0)
    begin = 0
    # All launches use the same fast phase clock. Drop finished rows
    # from the end as each distinct count reaches physical time 8π.
    for stop in sorted(set(64*counts)):
        m = int(np.count_nonzero(64*counts >= stop))
        y, p = y[:m], p[:m]
        h = (pi/32)/omega[:m]
        w = omega[:m]*modes
        stages = []
        for dt in (a*h, (1-2*a)*h, a*h):
            stages.append((dt, np.cos(w*dt), dt*np.sinc(w*dt/pi), -w*np.sin(w*dt)))
        for step in range(begin, stop):
            t = step*h
            for dt, cosine, sine, minus in stages:
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
                f, g = np.fft.fft(y), np.fft.fft(p)
                y = np.fft.ifft(cosine*f+sine*g)
                p = np.fft.ifft(minus*f+cosine*g)
                t += dt
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
            if step % 2:
                record(y, track, late, due, (step+1)//2)
        begin = stop
    return track, late


def crossings(labels):
    good = np.flatnonzero(labels >= 0)
    shifts = np.flatnonzero(np.diff(labels[good]))
    return list(zip(good[shifts], good[shifts+1]))


def save(name, cols, data):
    with (BASE / name).open("w", newline="") as f:
        rows = csv.writer(f, lineterminator="\n")
        rows.writerow(cols.split())
        for row in data:
            rows.writerow(format(x, ".15g") if isinstance(x, (float, np.floating))
                          else x for x in row)


def run():
    config = list(cases())
    assert len(config) == 20
    track, late = simulate(config)
    windows, extrema, angles = [], [], []
    for i, (n, tag, speed, target, start, end) in enumerate(config):
        for u in (4, 6, 8):
            z, ripple = late[i, u]
            angle = abs(np.angle(z/target))
            angles.append((n, tag, u, z.real, z.imag, angle, ripple))
        if start is None:
            continue
        g, b = track[:32*n+1, i].T
        assert np.isfinite(g).all() and np.isfinite(b).all()
        turns = np.where(g > b+.001, n, np.where(g < -b-.001, 0, -1))
        if n in (512, 1024, 2048):
            assert all((n*j) % 128 == 0 for j in range(128)) and turns[0] == n
        times = np.arange(len(turns))*pi/(4*n)
        early = int(np.all(turns[times < start-.12] == n))
        final = int(np.all(turns[times > end+.12] == 0))
        zeros = np.flatnonzero(turns == 0)
        whole = np.flatnonzero(turns == n)
        first = times[zeros[0]] if len(zeros) else ""
        last = times[whole[-1]] if len(whole) else ""
        pairs = crossings(turns)
        aligned = len(crossings(turns[::16]))
        text = " ".join(f"{j}-{k}" for j, k in pairs)
        windows.append((n, tag, speed, start, end, first, last, len(pairs),
                        aligned, early, final, text))
        for j in range(0, len(turns), 8):
            if start-.12 <= times[j] <= end+.12:
                extrema.append((n, tag, j, g[j], b[j], int(turns[j])))
    save("windows.csv", "n k speed start end first_zero last_full changes aligned early late pairs",
         windows)
    save("extrema.csv", "n k j gap tail turns", extrema)
    save("late.csv", "n setting time_pi mean_re mean_im angle ripple", angles)
    print("319 saved", len(windows), "windows,", len(extrema), "extrema and",
          len(angles), "late observations")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
