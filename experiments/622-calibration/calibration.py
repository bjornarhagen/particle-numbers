"""Fit a rotation rate before reading individual peaks of the full system."""

import csv
import importlib.util
from bisect import bisect_left
from math import atan2, cos, pi, remainder, sin, sqrt, tau
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PATH = ROOT/"beats600.py"
if not PATH.exists():
    PATH = ROOT.parent/"600-beats"/"beats.py"
SPEC = importlib.util.spec_from_file_location("beats600", PATH)
ODE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(ODE)
N = 512
RATIO = sqrt(2.5)


def energy(state, a, k):
    x, u, z, v = state
    left = x*(2+a*x)
    right = z*(2+a*z)
    return u*u+v*v/2+((2-2*k)*left*left+right*right-4*k*left*right)/4


def peaks(a, k, omega, angle=0., change=None):
    """Return true peak times and marker samples, including late readings."""
    y, w = cos(angle), -omega*sin(angle)
    state = 1+y, w, 1-2*y, -2*w
    base = energy(state, a, k)
    drift = jump = time = 0.
    times, on_time, late = [], [], []

    def record(t, coeffs, dt):
        def marker(step):
            x, u, z, v = ODE.evaluate(*coeffs, step)
            return complex((x-z)/3, (v-u)/(3*omega))
        if times:
            assert 5 < t-times[-1] < 8
        times.append(t)
        on_time.append(marker(dt))
        late.append(marker(dt+1e-5))

    while len(times) < N:
        if change is not None and time == 1280:
            old = energy(state, a, k)
            k = change
            base = energy(state, a, k)
            jump = (base-old)*a*a
        coeffs = ODE.coefficients(state, a, k)
        if not times:
            record(0., coeffs, 0.)
        end = ODE.evaluate(*coeffs, .25)
        if 2*state[1]+state[3] > 0 >= 2*end[1]+end[3]:
            lo, hi = 0., .25
            for _ in range(42):
                mid = (lo+hi)/2
                _, u, _, v = ODE.evaluate(*coeffs, mid)
                if 2*u+v > 0:
                    lo = mid
                else:
                    hi = mid
            record(time+mid, coeffs, mid)
        time += .25
        state = end
        drift = max(drift, abs(energy(state, a, k)/base-1))
        assert time < 4096
    assert drift < 1e-7
    return times, on_time, late, drift, jump


def phases(markers):
    return [atan2(z.imag, z.real) for z in markers]


def fit(samples, ratio, free=False):
    """Fit radian residuals around the design. Return intercept and slope."""
    m = len(samples)
    shifts = [remainder(u-tau*i*ratio, tau) for i, u in enumerate(samples)]
    mean = sum(shifts)/m if free else 0.
    center = (m-1)/2 if free else 0.
    c = sum((i-center)*r for i, r in enumerate(shifts))/sum((i-center)**2 for i in range(m))
    return mean-c*center, c


def reader(ratio, b, c):
    table = sorted(((b+j*(tau*ratio+c)) % tau, j) for j in range(N))

    def read(angle):
        p = angle % tau
        j = bisect_left(table, (p, -1))
        return min(table[j-1], table[j % N],
                   key=lambda item: (abs(remainder(item[0]-p, tau)), item[1]))[1]
    return read


def radii(angles, ratio, m, free, b, c):
    """Assumes clean success. Include movement of every competing label."""
    f = tau*ratio+c
    center = (m-1)/2 if free else 0.
    sxx = sum((i-center)**2 for i in range(m))
    weights = [(i-center)/sxx for i in range(m)]
    rate = sum(map(abs, weights))
    intercept = 1/m if free else 0.
    scale = [1+sum(abs(intercept+(s/2-center)*w) for w in weights)
             for s in range(2*N-1)]
    collision = min(abs(remainder(d*f, tau))/(d*rate) for d in range(1, N))
    margin, radius = pi, collision
    for n in range(m, N):
        for j in range(N):
            if n != j:
                s = n+j
                value = abs(remainder(angles[n]-b-s*f/2, pi))
                margin = min(margin, value)
                radius = min(radius, value/scale[s])
    wrap = min(pi-abs(remainder(angles[i]-i*tau*ratio, tau)) for i in range(m))
    assert 0 < radius < wrap
    return margin, radius


def misses(read, angles, start):
    return sum(read(angle) != n for n, angle in enumerate(angles) if n >= start)


def explore():
    path = ROOT/"tests600.csv"
    if not path.exists():
        path = ROOT.parent/"600-beats"/"tests.csv"
    old = {}
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if int(row["a6"]) == 100:
                seq = old.setdefault(int(row["dk7"]), [])
                assert len(seq) == int(row["n"])
                seq.append(atan2(-int(row["velocity"])/RATIO, int(row["Y"])))
    for dk, angles in sorted(old.items()):
        assert len(angles) == N
        counts = [misses(reader(RATIO, 0., 0.), angles, 8)]
        for bias in (0., .0001):
            sample = [x+(bias if i else 0.) for i, x in enumerate(angles[:8])]
            counts.append(misses(reader(RATIO, *fit(sample, RATIO)), angles, 8))
        print("600 stored", dk, "nominal, calibrated, biased", counts, flush=True)


def settings():
    for dk in (-10, -1, 0, 1, 10, -37, -6, 4, 23):
        yield 100, dk, 0., None
    for amp in (300, 1000, 3000):
        yield amp, 0, 0., None
    for angle in (-.8, .8):
        yield 100, 4, angle, None
    for step in (-10, 10):
        yield 100, 0, 0., .25+step*1e-7


def run():
    tests, controls = [], []
    nominal = reader(RATIO, 0., 0.)
    for run, (amp, dk, phase, change) in enumerate(settings()):
        _, markers, shifted, drift, jump = peaks(amp/1e6, .25+dk/1e7, RATIO, phase, change)
        print("Run", run, "drift, energy jump", drift, jump, flush=True)
        free = phase != 0.
        angles, late = phases(markers), phases(shifted)
        for m in (8, 32):
            b, c = fit(angles[:m], RATIO, free)
            read = reader(RATIO, b, c)
            labels = [read(u) for u in angles]
            assert [read(u) for u in reversed(angles[m:])] == labels[:m-1:-1]
            wrong = sum(n != labels[n] for n in range(m, N))
            margin, radius = (0., 0.) if wrong else radii(angles, RATIO, m, free, b, c)
            tests.append((run, m, misses(nominal, angles, m), wrong,
                          *(round(x*1e12) for x in (b, c, margin, radius))))

            def challenge(sample, start=m, use_origin=free):
                return misses(reader(RATIO, *fit(sample, RATIO, use_origin)), angles, start)

            rotated = challenge([angles[0]]+[u+.0001 for u in angles[1:m]])
            timed = challenge([angles[0]]+late[1:m])
            dropped = 0
            for n in range(m, N):
                if n % 7:
                    label = read(angles[n])
                    assert label == labels[n]
                    dropped += label != n
            skipped = challenge(angles[:3]+angles[4:m+1], m+1)
            forced = challenge(angles[:m], use_origin=False)
            controls.append((run, m, rotated, timed, misses(read, late, m),
                             dropped, skipped, forced))
            print(tests[-1], controls[-1], flush=True)
    return tests, controls


def save(name, header, rows):
    with (ROOT/name).open("w", newline="") as stream:
        out = csv.writer(stream, lineterminator="\n")
        out.writerow(header.split())
        out.writerows(rows)


if __name__ == "__main__":
    explore()
    main, faults = run()
    save("tests.csv", "run M nominal misses intercept slope margin radius", main)
    save("controls.csv", "run M rotated timed late dropped missed forced", faults)
