"""325. Slow Fourier coefficients and six paired launches of the nonlinear ring."""
import csv
import math
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent
GAMMA = math.sqrt(17)/4
MODES = ((1, 1), (1, -1), (-1, 1), (-1, -1), (2, 2), (2, -2))


def speeds():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        row, = [r for r in csv.reader(f) if r[0] == "speed"]
    units, low, high = map(int, row[1:])
    return low/units, (low+high)/(2*units), high/units


def product(a, b):
    out = {}
    for (m, h), x in a.items():
        for (i, j), y in b.items():
            key = m+i, h+j
            out[key] = out.get(key, 0)+x*y
    return out


def reflect(a):
    return {(-m, -h): x for (m, h), x in a.items()}


def constant(a, b):
    return sum(x*b.get((-m, -h), 0) for (m, h), x in a.items())


def project(s):
    c = 1+s*s
    p, v = (1+s)/2, (1-s)/2
    plus = p*p+2*v*v
    minus = v*v+2*p*p

    def first(a, b, cp, cm, mismatch=0):
        # Coefficients of w₁ divided by i on the six nonzero resonances.
        return (-(p*cp+mismatch)/2, (v*cm+mismatch)/2,
                v*a/2, -p*a/2, p*p*b/4, -v*v*b/4)

    def off(r, u):
        # r denotes exp(−t/2), u the transformed H.
        return {(1, 3): r*p*p*v/8, (1, -3): r*p*v*v/8, (2, 0): -r*u*p*v/2,
                (0, 2): r*u*p*v/2, (0, -2): r*u*p*v/2}

    # Initial displacement and velocity determine the two constants per mode.
    start = off(1, .5)
    slopes = first(.25, .5, 17/16-.5-plus, 17/16-.5-minus)
    initial = []
    for j in (0, 2, 4):
        m, h = MODES[j]
        total = -sum(x for (i, _), x in start.items() if i == m)
        moment = -sum(x*k for (i, k), x in start.items() if i == m)-sum(slopes[j:j+2])
        initial += [(total+moment/h)/2, (total-moment/h)/2]
    state = np.array([.5, .125]+[0.]*14+[-(1-s*s)/8, -(1-s*s)/32-(1-s)/8]+initial)

    def rhs(t, state):
        (u, up, d, dp, y, yp, e, ep, j, jp, a, b, ac, bc, cp, cm, x, xp) = state[:18]
        r = math.exp(-t/2)
        w0 = {(0, 0): u, (1, 1): p, (1, -1): v}
        z = {(0, 0): y, **dict(zip(MODES, first(a, b, cp, cm, (1-s)/4)))}
        w2 = {(0, 0): x, **off(r, u), **dict(zip(MODES, state[18:]))}
        square = product(w0, w0)
        power = product(w0, reflect(w0))
        # w₁=i z. Conjugating i changes the sign in the second product.
        direct = product(power, z)
        adjoint = product(square, reflect(z))
        add = 2*r*(u*u/2-2*u*up)
        second = first(-add/2, r*(up-u/2), add+r*plus/2, add+r*minus/2)
        rates = []
        for key, derivative in zip(MODES, second):
            source = (17/16)*z[key]-r*(2*direct.get(key, 0)-adjoint.get(key, 0))
            rates.append((source-derivative)/(2*key[1]))
        nonlinear = (2*constant(power, w2)+constant(square, reflect(w2))
                     +2*constant(w0, product(z, reflect(z)))-constant(reflect(w0), product(z, z)))
        a0 = 17/16-r*(u*u+c)
        a1 = a0-2*r*u*u
        f = u*a+c*b/8
        df = d*a+u*ac+(b+c*bc)/8
        return np.array([up, a0*u, dp, a1*d-r*u, yp, a0*y+s*r*f,
                         ep, a1*e-r*(d+3*u*d*d),
                         jp, a0*j+r*(f/(2*s)+s*df-(1+2*u*d)*y),
                         r*u*u, r*u, 2*r*u*d, r*d, 17/16-r*(2*u*u+plus),
                         17/16-r*(2*u*u+minus), xp, 17*x/16-r*nonlinear, *rates])

    samples = {}
    step = 1/256
    for i in range(14*256):
        t = i*step
        k1 = rhs(t, state)
        k2 = rhs(t+step/2, state+step*k1/2)
        k3 = rhs(t+step/2, state+step*k2/2)
        k4 = rhs(t+step, state+step*k3)
        state += step*(k1+2*k2+2*k3+k4)/6
        if (i+1) % 256 == 0:
            samples[(i+1)//256] = state.copy()
    for t, earlier in ((12, 8), (14, 9)):
        u, up = samples[earlier][:2]
        b = math.exp(GAMMA*earlier)*(GAMMA*u-up)/(2*(GAMMA-c*math.exp(-earlier/2)))
        growing = []
        for offset in (2, 4, 16, 6, 8):
            position, velocity = samples[t][offset:offset+2]
            value = math.exp(-GAMMA*t)*(velocity+GAMMA*position)/(2*GAMMA)
            if offset in (2, 4):
                value /= 1+c*math.exp(-t/2)/GAMMA
            growing.append(value)
        yield s, t, earlier, b, *growing


def split(cases, s):
    # The split steps of 322, keeping just |mean| and |mode 1| of exp(t/4)u.
    n, k = np.array(cases).T
    assert np.all(np.diff(n) <= 0)
    omega = n[:, None]/4
    push = np.sqrt(s*s+4*k/n)[:, None]
    psi = 2*math.pi*np.arange(16)/16
    wave = np.exp(1j*psi)
    y = np.tile(.5+wave, (len(n), 1))
    p = y/4+push*(1j*omega-.25)*wave
    stops = np.floor(96*n/math.pi).astype(int)
    amps = np.empty((stops[0]+1, len(n), 2))
    amps[0] = .5, 1
    a = 1/(2-2**(1/3))
    start = 0
    for stop in sorted(set(stops)):
        count = np.count_nonzero(stops >= stop)
        y, p = y[:count], p[:count]
        h = math.pi/(32*omega[:count])
        freq = omega[:count]*np.fft.fftfreq(16, 1/16)
        stages = []
        for dt in (a*h, (1-2*a)*h, a*h):
            phase = dt*freq
            stages.append((dt, np.cos(phase), dt*np.sinc(phase/math.pi),
                           -freq*np.sin(phase)))
        for i in range(start, stop):
            t = i*h
            for dt, cosine, sine, minus in stages:
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
                f, g = np.fft.fft(y), np.fft.fft(p)
                y = np.fft.ifft(cosine*f+sine*g)
                p = np.fft.ifft(minus*f+cosine*g)
                t += dt
                p += (dt/2)*y*(17/16-np.exp(-t/2)*abs(y)**2)
            amps[i+1, :count] = abs(np.fft.fft(y)[:, :2])/16
        start = stop
    return {case: amps[:stops[i]+1, i] for i, case in enumerate(cases)}


def crossing(times, m, t, a):
    found = np.flatnonzero((times[:-1] >= t-.13) & (times[1:] <= t+.13)
                           & (m[:-1] < a) & (m[1:] >= a))
    if not len(found):
        return None
    j = found[0]
    return times[j]+(times[j+1]-times[j])*(a-m[j])/(m[j+1]-m[j])


def compare(n, k, data, coefficients):
    b, d, y, x, e, j = coefficients
    strength = math.hypot(k*d, y)
    z = d*(x+k*k*e)+y*j
    minus, plus = data[n, -k], data[n, k]
    assert np.isfinite(minus).all() and np.isfinite(plus).all()
    dt = math.pi/(8*n)
    times = np.arange(len(plus))*dt

    def shift(level, tail, growing):
        return -8*k*(d*tail/level**2+growing/strength**2)/GAMMA

    for a in (.6, 1., 1.4):
        t = math.log(n*a/(4*strength))/GAMMA
        t_plus = crossing(times, plus[:, 0], t, a)
        t_minus = crossing(times, minus[:, 0], t, a)
        diff = n*(t_plus-t_minus) if None not in (t_plus, t_minus) else None
        tick = 32*math.floor(.5+t/(32*dt))
        q = 4*strength*math.exp(GAMMA*times[tick])/n
        m1, w1 = plus[tick]
        m2, w2 = minus[tick]
        gap = n*((w1-m1)/(1+m1)-(w2-m2)/(1+m2))
        length = 8*k*(d*b/q+q*z/strength**2)
        yield (n, k, a, t, t_plus, t_minus, diff, shift(a, b, z), shift(a, 0, d*x),
               shift(a, b, d*x), shift(a, 0, z), tick, q, m1, w1, m2, w2,
               n*(m1-m2), length, gap, -2*length/(1+q)**2)


def save(name, columns, data):
    with (BASE / name).open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(columns.split())
        writer.writerows(data)


def run():
    settings = speeds()
    rows = [row for s in settings for row in project(s)]
    save("coefficients.csv", "s T S b d y x e j", rows)
    s0 = settings[1]
    growing, = [row[3:] for row in rows if row[:2] == (s0, 14)]
    print("Central estimates b,d,y,x,e,j", tuple(map(float, growing)))
    cases = [(n, k) for n in (2876, 1438, 719) for k in (-.125, .125, -.5, .5)]
    data = split(cases, s0)
    profiles = [row for n, k in cases if k > 0 for row in compare(n, k, data, growing)]
    save("profiles.csv", "n k a t plus minus delta prediction bias fixed no_tail tick q "
         "m_plus w_plus m_minus w_minus length length_prediction gap gap_prediction", profiles)
    print("325 saved", len(rows), "projections and", len(profiles), "paired readings.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
