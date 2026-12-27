"""319. Replay the switches with independent wave, clock and slow solvers."""
import argparse
import csv
from fractions import Fraction as Q
from math import cos, exp, factorial, log, pi, prod, sqrt
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent


def stability():
    # Evaluate the modified midpoint recurrence as a polynomial.
    sizes = (2, 4, 6, 8)
    coeffs = [Q(0)]*10
    weights = []

    def shift(p, q, a):
        return [p[0]]+[x+a*y for x, y in zip(p[1:], q[:-1])]

    for m in sizes:
        weight = prod(Q(m*m, m*m-n*n) for n in sizes if n != m)
        weights.append((m, float(weight)))
        x = [Q(1)]+[Q(0)]*9
        y = shift(x, x, Q(1, m))
        for _ in range(1, m):
            x, y = y, shift(x, y, Q(2, m))
        z = shift(x, y, Q(1, m))
        for j in range(10):
            coeffs[j] += weight*(z[j]+y[j])/2
    assert coeffs == [Q(1, factorial(i)) for i in range(9)]+[Q(1, 645120)]
    squared = [Q(0)]*10
    for j, a in enumerate(coeffs):
        for k, b in enumerate(coeffs):
            q = (j+k)//2
            if (j+k) % 2 == 0:
                squared[q] += a*b*(-1)**(k+q)
    assert squared[0] == 1 and squared[1:5] == [0]*4
    assert [x*645120**2 for x in squared[5:]] == [-774144, 71680, -1536, 0, 1]
    assert (12*Q(22, 7)/16)**2 < 6 and 71680*6+6**4 < 774144
    return weights


def estimate():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        inputs = {r["quantity"]: Q(int(r["lo"])+int(r["hi"]), 2*int(r["units"]))
                  for r in csv.DictReader(f)}
    s = float(inputs["speed"])
    c = 1+s*s
    h = 1/512
    state = np.array([.5, 0., 1., 0., 0., 0., 0.])

    def rhs(x):
        u, v, r, a, b, y, w = x
        g = 1-u*u-c*r*r
        return h*np.array([v, g*u-v/2, -r/4, u*u, r*u, w,
                           g*y-w/2+s*(u*r*r*a+c*r**3*b/8)])

    # Runge–Kutta 3/8 rule, with decay propagated as a coordinate.
    for _ in range(20*512):
        a = rhs(state)
        b = rhs(state+a/3)
        d = rhs(state-a/3+b)
        e = rhs(state+a-b+d)
        state += (a+3*b+3*d+e)/8
    gamma = sqrt(17/16)
    y = exp(-20*(gamma-.25))*(state[-1]+(gamma+.25)*state[-2])/(2*gamma)
    return s, float(inputs["direction"]), y


def saved_coefficient(windows, angles, s, ratio):
    # Window endpoints retain |y| only. The stored angular error is
    # relative to sign(y) times the unit vector along k*ratio + i.
    values = []
    gamma = sqrt(17)/4
    for (n, k), row in windows.items():
        start, stop = map(float, row[1:3])
        direction = complex(float(k)*ratio, 1)
        re, im, error, _ = map(float, angles[((n, k), 8)])
        z = complex(re, im)
        if not abs(z):
            return None
        projection = (z*direction.conjugate()).real/(abs(z)*abs(direction))
        possible = [sign for sign in (-1, 1)
                    if abs(sign*projection-cos(error)) < 1e-10]
        if len(possible) != 1:
            return None
        scale = possible[0]*n/(4*abs(direction))
        values.extend((scale*s*exp(-gamma*start), scale*exp(-gamma*stop)))
    if (len(values) != 36 or not np.isfinite(values).all()
            or max(values)-min(values) > 1e-10*abs(values[0])):
        return None
    return sum(values)/len(values)


def launches():
    counts = list(range(509, 513))+list(range(1021, 1025))+[2039, 2040, 2047, 2048]
    result = [(n, "0") for n in counts]
    for n in (509, 1021, 2039):
        assert all(n % d for d in range(2, int(sqrt(n))+1))
        result += [(n, "-0.25"), (n, "0.25")]
    result += [(1024, "rest"), (1024, "full")]
    return sorted(result)


def launch_speed(n, label, s):
    if label in ("rest", "full"):
        return float(label == "full")
    return sqrt(s**2+4*float(label)/n)


def replay(cases, s):
    # Time coordinate τ=nt/4. Propagate u and ∂u/∂τ in the original
    # damped equation, with the same phase step on every row.
    weights = stability()
    size = 24
    count = len(cases)
    n = np.array([x for x, _ in cases])
    inv = (4/n)[:, None]
    speed = np.array([launch_speed(x, k, s) for x, k in cases])[:, None]
    phase = 2*pi*np.arange(size)/size
    unit = np.cos(phase)+1j*np.sin(phase)
    z = np.empty((2, count, size), complex)
    z[0] = 0.5+unit
    z[1] = (1j-inv/4)*speed*unit
    freq = np.arange(size)
    lap = -np.minimum(freq, size-freq)**2
    table = np.empty((count, 32*max(n)+1, 2))
    table[:, 0] = 1/3, 0
    late = {}
    offset = step = 0
    for nn in sorted(set(n)):
        decay = inv[offset:]/2
        source = inv[offset:]**2

        def rhs(x):
            u, v = x
            res = np.empty_like(x)
            res[0] = v
            res[1] = np.fft.ifft(np.fft.fft(u)*lap)-decay*v
            res[1] += source*(1-u.real**2-u.imag**2)*u
            return res

        while step < 32*nn:
            value = np.zeros_like(z)
            first = rhs(z)
            for m, weight in weights:
                h = pi/(16*m)
                x, y = z, z+h*first
                for _ in range(m-1):
                    x, y = y, x+(2*h)*rhs(y)
                value += (weight/2)*(x+y+h*rhs(y))
            z = value
            step += 1
            coeff = np.fft.fft(z[0])/size
            radii = abs(coeff)
            scale = radii[:, 0]+np.exp(-step*(pi/16)/n[offset:])
            table[offset:, step, 0] = (radii[:, 1]-radii[:, 0])/scale
            table[offset:, step, 1] = radii[:, 2:].sum(axis=1)/scale
            if step % 8 == 0:
                for i in range(offset, count):
                    if step % (4*n[i]) == 0 and step//(4*n[i]) in (4, 6, 8):
                        row = z[0, i-offset]
                        mean = np.mean(row)
                        late[cases[i], step//(4*n[i])] = mean, np.std(row)
        cut = int(np.count_nonzero(n == nn))
        z = z[:, cut:]
        offset += cut
    assert len(late) == 60
    assert np.isfinite([m for m, _ in late.values()]).all()
    return table, late


def rows(filename, names, width):
    data = {}
    with (BASE / filename).open(newline="") as f:
        table = csv.reader(f)
        assert next(table) == names.split()
        for row in table:
            assert len(row) == len(names.split())
            key = (int(row[0]), row[1])
            if width == 3:
                key = key, int(row[2])
            assert key not in data
            data[key] = row[width:]
    return data


class Scores:
    def __init__(self):
        self.hits = []
        self.misses = []
        self.unresolved = []
        self.worst = {}

    def record(self, name, a, b, reliable=True):
        if not reliable or a != b:
            self.unresolved.append(name)
        elif a:
            self.hits.append(name)
        else:
            self.misses.append(name)

    def grid(self, key, family, distance, tolerance):
        self.worst[family] = max(distance, self.worst.get(family, 0))
        ok = distance <= tolerance
        if not ok:
            self.unresolved.append((key, family))
        return ok


def check_late(scores, case, stored, measured, target, details):
    for t in (4, 6, 8):
        re, im, error, amp = map(float, stored.pop((case, t)))
        z, ripple = measured[case, t]
        angle = abs(np.angle(z*target.conjugate()))
        discrepancy = max(abs(re-z.real), abs(im-z.imag), abs(amp-ripple))
        ok = scores.grid((case, t), "late field", discrepancy, .0005)
        ok &= scores.grid((case, t), "angle", abs(angle-error), .002)
        if t == 8:
            m = abs(complex(re, im))
            scores.record((case, "modulus"), abs(m-1) < .1, abs(abs(z)-1) < .1, ok)
            scores.record((case, "ripple"), amp < .005, ripple < .005, ok)
            scores.record((case, "direction"), error < .2, angle < .2, ok)
            if case[0] >= 2039:
                scores.record((case, "direction .08"), error < .08, angle < .08, ok)
            if details:
                print(case, "8π mean", z, "angle error", angle, "ripple", ripple)


def decide(g, b, eps=.001):
    return np.where(g-b > eps, 1, np.where(g+b < -eps, -1, 0))


def flips(labels):
    known = labels[labels != 0]
    return int(np.count_nonzero(known[1:] != known[:-1]))


def check_window(scores, case, row, data, extrema, s, ratio, y, details):
    n, k = case
    speed, a, b = map(float, row[:3])
    first, last = (float(x) if x else float("inf") for x in row[3:5])
    num, aligned, before, after = map(int, row[5:9])
    assert abs(speed-launch_speed(n, k, s)) < 1e-12
    gamma = sqrt(17)/4
    stop = log(n/(4*abs(y)*abs(complex(float(k)*ratio, 1))))/gamma
    start = stop+log(s)/gamma
    reliable = scores.grid(case, "forecast", max(abs(stop-b), abs(start-a)), 1e-5)
    gap, tail = data.T
    assert np.all(np.isfinite(data))
    labels = decide(gap, tail)
    strict = decide(gap, tail, .0001)
    dt = pi/(4*n)
    times = dt*np.arange(len(data))
    if n in (512, 1024, 2048):
        assert not n % 128 and labels[0] == 1
    for j in range(0, len(data), 8):
        if a-.12 <= times[j] <= b+.12:
            g, h, label = extrema.pop((case, j))
            prev = int(label)
            assert prev in (-1, 0, n)
            delta = max(abs(float(g)-gap[j]), abs(float(h)-tail[j]))
            reliable &= scores.grid((case, j), "extremum", delta, .0005)
            if prev != -1 and strict[j] != (1 if prev == n else -1):
                scores.unresolved.append((case, "extremum sign", j))
                reliable = False
    pairs = [tuple(map(int, item.split("-"))) for item in row[-1].split()]
    assert len(pairs) == num
    common = 0
    previous = 0
    for i, (left, right) in enumerate(pairs):
        assert previous <= left < right < len(data)
        previous = right
        if (strict[left], strict[right]) == ((-1)**i, -(-1)**i):
            common += 1
        else:
            scores.unresolved.append((case, "witness", left, right))
    full_count = flips(labels)
    sparse_count = flips(labels[::16])
    minimum = 3 if n < 1000 else (5 if n < 2000 else 9)
    scores.record((case, "changes"), num >= minimum, full_count >= minimum,
                  reliable and num == full_count == common)
    scores.record((case, "aligned"), aligned == 1, sparse_count == 1,
                  reliable and aligned == sparse_count)
    scores.record((case, "early"), bool(before), np.all(labels[times < start-.12] == 1), reliable)
    scores.record((case, "late"), bool(after), np.all(labels[times > stop+.12] == -1), reliable)
    for name, indices, idx, stored, ref0, ref in (
            ("first", np.flatnonzero(labels == -1), 0, first, a, start),
            ("last", np.flatnonzero(labels == 1), -1, last, b, stop)):
        actual = times[indices[idx]] if len(indices) else float("inf")
        match = scores.grid((case, name), "time in samples", abs(actual-stored)/dt, 2+1e-8)
        scores.record((case, name), abs(stored-ref0) < .045, abs(actual-ref) < .045,
                      reliable and match)
    if details:
        print(case, "changes", num, full_count, "common witnesses", common,
              "aligned", aligned, sparse_count, "first and last offsets", first-a, last-b)


def check(details):
    scores = Scores()
    s, ratio, y = estimate()
    cases = launches()
    table, late = replay(cases, s)
    windows = rows("windows.csv", "n k speed start end first_zero last_full changes aligned early late pairs", 2)
    extrema = rows("extrema.csv", "n k j gap tail turns", 3)
    angles = rows("late.csv", "n setting time_pi mean_re mean_im angle ripple", 3)
    driver_y = saved_coefficient(windows, angles, s, ratio)
    scores.record("positive coefficient", driver_y is not None and driver_y > 0,
                  y > 0, driver_y is not None)
    if details:
        print("Growing coefficient from saved forecasts and angles", driver_y, "replay", y)
    n_extrema = len(extrema)
    for i, case in enumerate(cases):
        n, tag = case
        if tag in ("rest", "full"):
            target = 1 if tag == "rest" else -1
        else:
            target = y*complex(float(tag)*ratio, 1)
            check_window(scores, case, windows.pop(case), table[i, :32*n+1],
                         extrema, s, ratio, y, details)
        check_late(scores, case, angles, late, target, details)
    assert not (windows or extrema or angles)
    print("319 checked 18 windows,", n_extrema, "extrema, 60 late observations")
    print("Maximum grid differences", scores.worst)
    print("Hits", len(scores.hits), scores.hits if details else "")
    print("Misses", len(scores.misses), scores.misses)
    print("Unresolved", len(scores.unresolved), scores.unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
