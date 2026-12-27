"""Let the first field turn out of the real line during the collisions of 29."""
import csv
from math import atanh, cbrt, exp, log, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = (.125, .025)
FINE = (.0625, .0125)
WIDTH, GAP = 160., 8.
PRIMARY = .1988
KEY = "h dt speed parity launch epsilon"
SITES = (0, 4, 5, 6)
HISTORY = ("time re0 im0 re4 im4 re5 im5 re6 im6 peak tangent difference")
SUMMARY = ("width half_gap duration energy error hits reached "
           "hit1 hit2 hit3 t4 t5 t6 abs1 abs2 abs3 abs4 abs5 abs6 "
           "free tangent01 observed01 tangent10 observed10 real10 "
           "reference_time gain_until peak_until "
           "min6 where6 left6 re_left im_left re_right im_right")
MODES = ("h dt width shape_residual tilt_residual first last periods period "
         "gain2 gain8 growth small large delay")
A = 1/(2-cbrt(2.))
B = 1-2*A


class Line:
    """Even or odd fields on a half-line with fixed outer vacuum."""

    def __init__(self, h, dt, width, pairs, far, tangent=False):
        self.h, self.dt = h, dt
        self.n = n = round(width/h)
        self.x = h*np.arange(n)
        self.buffer = np.zeros((2, pairs, n+6))
        self.buffer[0] = far
        self.u = self.buffer[:, :, 3:-3]
        self.p = np.zeros_like(self.u)
        self.sign = np.ones((2, pairs, 1))
        # For collisions the first pair stores the real reference and its
        # transverse tangent. The other pairs evolve fully nonlinearly.
        self.start = int(tangent)
        self.scale = 1/(180*h*h)
        self.kicks = [A*dt, B*dt, A*dt]
        self.drifts = [A*dt/2, (A+B)*dt/2, (A+B)*dt/2]

    def lap(self):
        f = self.buffer
        f[:, :, :3] = self.sign*f[:, :, 6:3:-1]
        return self.scale*(2*(f[:, :, 6:]+f[:, :, :-6])-27*(f[:, :, 5:-1]+f[:, :, 1:-5])
                           +270*(f[:, :, 4:-2]+f[:, :, 2:-4])-490*self.u)

    def step(self):
        a, b = self.u
        rest = b[self.start:]
        for drift, kick in zip(self.drifts, self.kicks):
            self.u += drift*self.p
            coeff = 1-a*a
            coeff[self.start:] -= rest*rest
            self.p += kick*(self.lap()+2*self.u*coeff)
        self.u += self.drifts[0]*self.p

    def energy(self):
        """Energy for the collision data. Exclude the passive tangent."""
        lap_a, lap_b = self.lap()
        a, b = self.u
        pa, pb = self.p
        e = pa*pa-(a+1)*lap_a
        d = 1-a*a
        s = self.start
        e[s:] += pb[s:]**2-b[s:]*lap_b[s:]
        d[s:] -= b[s:]**2
        e += d*d
        e[:, 0] *= .5
        return self.h*e.sum(axis=1)


def threshold(t, values, level):
    """First upward crossing with linear interpolation."""
    ids = np.flatnonzero(values >= level)
    if not len(ids):
        return None
    i = ids[0]
    assert i > 0
    fraction = (level-values[i-1])/(values[i]-values[i-1])
    return t[i-1]+fraction*(t[i]-t[i-1])


def modes(h, dt):
    """Residuals of analytic eigenfunctions and a separate nonlinear release."""
    width = 64.
    line = Line(h, dt, width, 1, 0.)
    line.sign[0] = -1
    wall, tilt = np.tanh(line.x), 1/np.cosh(line.x)
    shape = wall*tilt
    line.u[:, 0] = [shape, tilt]
    lap = line.lap()
    rx = abs(lap[0, 0]+(2-6*wall**2+3)*shape).max()
    ry = abs(lap[1, 0]+(2-2*wall**2-1)*tilt).max()

    line = Line(h, dt, width, 4, 1.)
    line.sign[0] = -1
    line.u[0] = wall
    line.u[0, :2] += np.array([[1e-5], [-1e-5]])*shape
    seeds = np.array([[1e-12], [1e-8]])
    line.u[1, 2:] = seeds*tilt
    line.p[1, 2:] = seeds*tilt
    times = dt*np.arange(1+round(40/dt))
    readings = np.empty((3, len(times)))
    for j in range(len(times)):
        if j:
            line.step()
        readings[0, j] = shape@(line.u[0, 0]-line.u[0, 1])
        readings[1:, j] = line.u[1, 2:, 0]
    q, small, large = readings
    i = 1+np.flatnonzero((q[1:] <= 0) & (q[:-1] > 0))
    zeros = times[i]-dt*q[i]/(q[i]-q[i-1])
    periods = len(zeros)-1
    period = (zeros[-1]-zeros[0])/periods
    gain2, gain8 = [small[round(t/dt)]/small[0] for t in (2, 8)]
    first, second = [threshold(times, x, .1) for x in (small, large)]
    return (h, dt, width, rx, ry, zeros[0], zeros[-1], periods, period,
            gain2, gain8, log(gain8/gain2)/6, first, second, first-second)


def start(line, speed, parity, launch, seeds):
    gamma = 1/sqrt(1-speed*speed)
    left = gamma*(line.x+GAP)
    right = gamma*(line.x-GAP)
    a, b = np.tanh(left), np.tanh(right)
    line.u[0] = a-b-1
    line.p[0] = -speed*gamma*(2-a*a-b*b)
    # Each wall gets the growing rest-frame mode exp(T') sech(X').
    # At T=0 the boost tilts its profile and changes its time derivative.
    amplitudes = np.array([1., *seeds])[:, None]
    if launch == "growing":
        s = parity*np.exp(-speed*left)/np.cosh(left)
        t = np.exp(speed*right)/np.cosh(right)
        line.u[1] = amplitudes*(s+t)
        line.p[1] = amplitudes*gamma*((1+speed*a)*s+(1-speed*b)*t)
    else:
        assert launch == "rest"
        line.u[1] = amplitudes*(parity/np.cosh(left)+1/np.cosh(right))
    line.sign[1] = parity
    if parity == -1:
        assert np.all(line.u[1, :, 0] == 0) and np.all(line.p[1, :, 0] == 0)


def crossings(times, re, im):
    """Apply the real detector of 29 and read the missing component at each event."""
    hit, probe = [], []
    ready = True
    for j in range(1, len(times)):
        prev, now = re[j-1], re[j]

        def event(k):
            f = prev[k]/(prev[k]-now[k])
            t = times[j-1]+f*(times[j]-times[j-1])
            return t, abs((1-f)*im[j-1, k]+f*im[j, k])

        if ready and prev[0] > 0 >= now[0]:
            hit.append(event(0))
            ready = False
            probe.clear()
        if now[0] > .5:
            ready = True
        k = len(probe)+1
        if hit and ready and prev[k] < 0 <= now[k]:
            probe.append(event(k))
            if len(probe) == 3:
                break
    events = hit[:3]+[(None, None)]*max(0, 3-len(hit))+probe+[(None, None)]*(3-len(probe))
    return len(hit), len(probe), *[v[i] for i in (0, 1) for v in events]


def minimum(h, prev, now, reference):
    """On the interpolated X=6 crossing, find the closest segment to zero."""
    probe = round(6/h)
    a, b = prev[0, probe], now[0, probe]
    f = a/(a-b)
    curve = (1-f)*prev+f*now
    if reference:
        curve[1] = 0.
    curve = np.column_stack((curve, [-1., 0.]))
    base = curve[:, :-1]
    delta = np.diff(curve, axis=1)
    denom = (delta*delta).sum(axis=0)
    proj = -(base*delta).sum(axis=0)
    scale = np.divide(proj, denom, out=np.zeros_like(proj), where=denom > 0.)
    np.clip(scale, 0., 1., out=scale)
    nearest = base+scale*delta
    distance = np.hypot(*nearest)
    i = int(np.argmin(distance))
    return distance[i], (i+scale[i])*h, i*h, *curve[:, i], *curve[:, i+1]


def summarize(key, data, energy, error, minima, reference):
    h, dt, speed, parity, launch, eps = key
    times = data[:, 0]
    re, im = data[:, 1:9:2], data[:, 2:9:2]
    peak, tangent, difference = data[:, 9:].T
    # Peak of exp(vX') sech(X') occurs at tanh(X')=v.
    gamma = 1/sqrt(1-speed*speed)
    free = None
    if eps and launch == "growing":
        free = gamma*log(.1*gamma/(eps*exp(speed*atanh(speed))))
    onset = [threshold(times, v, level) for level in (.01, .1) for v in (eps*tangent, peak)]
    decisions = crossings(times, re, im)
    t6 = decisions[7]
    nearest = (None,)*7 if t6 is None else minima[np.searchsorted(times, t6)]
    end = np.searchsorted(times, reference)
    levels = [max(v[:end].max(), np.interp(reference, times, v)) for v in (tangent, peak)]
    summary = (*key, WIDTH, GAP, times[-1], energy, error, *decisions,
               free, *onset, threshold(times, difference, .1), reference, *levels, *nearest)

    # Preserve both bracketing time steps for every decision, plus regular samples.
    keep = np.zeros(len(data), dtype=bool)
    interval = .5 if speed == PRIMARY and (h, dt) == BASE else 5.
    keep[::round(interval/dt)] = True
    keep[-1] = True
    keep[end-1:end+1] = True
    for signal in (peak, tangent):
        keep[signal[:end].argmax()] = True
    tests = [(v, 0.) for v in re.T]+[(re[:, 0], .5), (difference, .1)]
    tests += [(v, t) for t in (.01, .1) for v in (eps*tangent, peak)]
    for signal, level in tests:
        i = 1+np.flatnonzero(np.sign(signal[1:]-level) != np.sign(signal[:-1]-level))
        keep[i] = keep[i-1] = True
    return summary, data[keep]


def collisions(h, dt, speed, parity, launch, duration, seeds):
    count = len(seeds)+1
    line = Line(h, dt, WIDTH, count, -1., tangent=True)
    start(line, speed, parity, launch, seeds)
    initial = line.energy()
    error = np.zeros(count)
    times = dt*np.arange(1+round(duration/dt))
    records = np.empty((count, len(times), 12))
    records[:, :, 0] = times
    minima = [{} for _ in range(count)]
    probe = round(6/h)
    for j in range(len(times)):
        if j:
            previous = line.u.copy()
            line.step()
            new = (previous[0, :, probe] < 0) & (line.u[0, :, probe] >= 0)
            for i in np.flatnonzero(new):
                minima[i][j] = minimum(h, previous[:, i], line.u[:, i], i == 0)
        if j % round(1/dt) == 0:
            error = np.maximum(error, abs(line.energy()/initial-1))
        a, b = line.u
        for k, x in enumerate(SITES):
            records[:, j, 1+2*k] = a[:, round(x/h)]
            records[:, j, 2+2*k] = b[:, round(x/h)]
        peaks = abs(b).max(axis=1)
        records[:, j, 9] = peaks
        records[:, j, 10] = peaks[0]
        records[:, j, 11] = abs(a-a[0]).max(axis=1)
    # The reference has zero actual tilt. Report tangent gain separately.
    records[0, :, 2:10:2] = 0
    records[0, :, 9] = 0
    first = records[0]
    reference = crossings(times, first[:, 1:9:2], first[:, 2:9:2])[7] or duration
    for j, eps in enumerate([0., *seeds]):
        key = (h, dt, speed, parity, launch, eps)
        yield summarize(key, records[j], initial[j], error[j], minima[j], reference)


def batches():
    # Bracket the 0.1 and 0.01 thresholds from the first tangent calculation.
    anchors = [1e-15, 1e-20, 1e-33, 1e-34, 9.75e-35, 1e-35, 9.75e-36]
    others = [10.**-i for i in (10, 12, 14, 16, 18, 19, 21, 22, 25, 30, 32, 40)]
    yield *BASE, PRIMARY, 1, "growing", 100, sorted(anchors+others, reverse=True)
    yield *BASE, PRIMARY, -1, "growing", 100, [1e-15, 1e-20, 1e-30, 2.4e-32, 2e-32, 1e-33]
    yield .125, .0125, PRIMARY, 1, "growing", 100, [1e-15, 1e-20, 1e-33, 1e-34]
    yield *FINE, PRIMARY, 1, "growing", 100, anchors
    yield *FINE, PRIMARY, -1, "growing", 100, [1e-20, 2.4e-32, 2e-32, 1e-33]
    for grid in (BASE, FINE):
        yield *grid, PRIMARY, 1, "rest", 100, [1e-20, 1e-33, 2.1e-34, 1.9e-34]
    for speed in (.1884, .213, .2264, .24, .265):
        yield *BASE, speed, 1, "growing", 120, [1e-12, 1e-20, 1e-30]


def write(writer, row):
    writer.writerow(x if x is None or isinstance(x, str) else f"{x:.13g}" for x in row)


def main():
    with (HERE/"modes.csv").open("w", newline="") as f:
        table = csv.writer(f, lineterminator="\n")
        table.writerow(MODES.split())
        for grid in ((.25, .05), BASE, (.125, .0125), FINE):
            write(table, modes(*grid))
    with (HERE/"collisions.csv").open("w", newline="") as f, \
         (HERE/"history.csv").open("w", newline="") as g:
        results, trace = [csv.writer(t, lineterminator="\n") for t in (f, g)]
        results.writerow((KEY+" "+SUMMARY).split())
        trace.writerow((KEY+" "+HISTORY).split())
        for batch in batches():
            for summary, data in collisions(*batch):
                write(results, summary)
                for row in data:
                    write(trace, (*summary[:6], *row))
            f.flush()
            g.flush()
            print("Completed", batch[:5], flush=True)


if __name__ == "__main__":
    main()
