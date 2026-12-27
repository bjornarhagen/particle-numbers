"""322. Replay with damped waves and reconstruct the coefficient and timing tests."""
import argparse
import csv
from fractions import Fraction as Q
import math
from pathlib import Path

import numpy as np


BASE = Path(__file__).resolve().parent
COUNTS = (641, 1282, 2564)
GAMMA = math.sqrt(17/16)
LAM = GAMMA-.25


def inputs():
    path = BASE / "bracket.csv"
    if not path.exists():
        path = BASE.parent / "315-tipping" / "bracket.csv"
    with path.open(newline="") as f:
        bounds = {row["quantity"]: tuple(Q(int(row[key]), int(row["units"]))
                                         for key in ("lo", "hi"))
                  for row in csv.DictReader(f)}
    return float(sum(bounds["speed"])/2), bounds["direction"]


def slow(s):
    # Use time 18 and the 3/8 rule. Propagate the decay as part of the state.
    c = 1+s*s
    state = np.array([1., .5, 0., 0., 0., 0., 0., 0., 0.])

    def step(x):
        r, u, v, d, dp, y, yp, a, b = x
        w = 1-c*r**2-u**2
        return np.array([-r/4, v, w*u-v/2,
                         dp, w*d-2*u**2*d-r**2*u-dp/2,
                         yp, w*y-yp/2+s*(u*r**2*a+c*r**3*b/8),
                         u*u, r*u])/512

    for _ in range(18*512):
        a = step(state)
        b = step(state+a/3)
        f = step(state-a/3+b)
        g = step(state+a-b+f)
        state += (a+3*b+3*f+g)/8
    r, _, _, d, dp, y, yp, _, _ = state
    return tuple((v+(GAMMA+.25)*x)/(2*(GAMMA+c*r*r)*math.exp(18*LAM))
                 for x, v in ((d, dp), (y, yp)))


def replay(cases, s):
    # State variables are u and du/dτ, τ=nt/4. Each row advances π/32.
    size = 24
    count = len(cases)
    n, k = np.array(cases).T
    assert np.all(np.diff(n) >= 0)
    z = np.empty((2, count, size), complex)
    psi = np.arange(size)*(2*math.pi/size)
    unit = np.cos(psi)+1j*np.sin(psi)
    z[0] = unit+.5
    z[1] = ((1j-1/n)*np.sqrt(s*s+4*k/n))[:, None]*unit
    modes = np.arange(size)
    laplacian = -np.minimum(modes, size-modes)**2
    sizes = (2, 4, 6, 8)
    weights = [float(math.prod(Q(m*m, m*m-i*i) for i in sizes if i != m))
               for m in sizes]
    steps = np.floor(12/(math.pi/8/n)).astype(int)
    values = np.empty((count, steps[-1]+1, 3))
    values[:, 0] = .5, 1., 0.
    j = offset = 0
    for end in sorted(set(steps)):
        inv = (4/n[offset:])[:, None]
        drag = inv/2
        force = inv**2

        def rhs(x):
            u, v = x
            out = np.empty_like(x)
            out[0] = v
            out[1] = np.fft.ifft(laplacian*np.fft.fft(u))-drag*v
            out[1] += force*(1-u.real**2-u.imag**2)*u
            return out

        while j < end:
            next_state = np.zeros_like(z)
            initial = rhs(z)
            for m, weight in zip(sizes, weights):
                h = math.pi/(32*m)
                x, y = z, z+h*initial
                for _ in range(1, m):
                    x, y = y, x+2*h*rhs(y)
                next_state += weight*(y+x+h*rhs(y))/2
            z = next_state
            j += 1
            scale = np.exp(j*(math.pi/32)/n[offset:])
            amplitudes = abs(np.fft.fft(z[0], norm="forward"))
            values[offset:, j, 0] = scale*amplitudes[:, 0]
            values[offset:, j, 1] = scale*amplitudes[:, 1]
            values[offset:, j, 2] = scale*amplitudes[:, 2:].sum(axis=1)
        cut = int(np.count_nonzero(steps == end))
        z = z[:, cut:]
        offset += cut
    return {case: values[i, :steps[i]+1] for i, case in enumerate(cases)}


def rows(name, header, keys):
    def parse(key, x):
        if key == "clock":
            return x
        if not x:
            return None
        if key in ("n", "tick", "left", "first", "last", "changes"):
            return int(x)
        value = float(x)
        assert math.isfinite(value)
        return value

    result = {}
    with (BASE / name).open(newline="") as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == header.split()
        for record in reader:
            assert None not in record and None not in record.values()
            row = {key: parse(key, x) for key, x in record.items()}
            index = tuple(row[key] for key in keys.split())
            assert index not in result
            result[index] = row
    return result


class Scores:
    def __init__(self):
        self.hits = 0
        self.misses = []
        self.unresolved = []
        self.differences = []
        self.worst = {}

    def compare(self, key, kind, saved, replayed, tol=0):
        if saved is None or replayed is None:
            error = 0 if saved is replayed else math.inf
        else:
            error = abs(saved-replayed)
        self.worst[kind] = max(float(error), self.worst.get(kind, 0))
        if error <= tol:
            return True
        self.differences.append((key, kind, saved, replayed))
        return False

    def predict(self, key, name, reliable, decisions):
        a, b = decisions
        if not reliable or a != b:
            self.unresolved.append((key, name))
        elif not a:
            self.misses.append((key, name))
        else:
            self.hits += 1


def forecast(case, a, growing, s):
    n, k = case
    d, y = growing
    strength = math.hypot(d*k, y)
    t = (math.log(n/4)+math.log(a)-math.log(strength))/GAMMA
    return t, t-math.exp(-t/2)*coefficient(s, a)/GAMMA


def coefficient(s, q):
    return (1+s*s)/LAM-q*q/(9*LAM**2+3*LAM/2-1)


def check_saved(x, expected):
    assert math.isclose(x, expected, rel_tol=1e-11, abs_tol=1e-11), (x, expected)


def cross(times, mean, level, t):
    first = int(np.searchsorted(times, t-.10))
    end = int(np.searchsorted(times, t+.10, side="right"))
    for j in range(first+1, end):
        if mean[j-1] < level <= mean[j]:
            x, y = mean[j-1:j+1]
            return (times[j-1]*(y-level)+times[j]*(level-x))/(y-x)
    return None


def profile(case, a, row, values, s, old, new, scores, stable, details):
    n, k = case
    key = n, k, a
    dt = math.pi/(8*n)
    times = np.arange(len(values))*dt
    m = values[:, 0]
    assert (row["d"], row["y"]) == old
    check_saved(row["s"]**2, s*s+4*k/n)
    t, corrected = forecast(case, a, old, s)
    check_saved(row["t"], t)
    check_saved(row["corrected"], corrected)
    tick = row["tick"]
    assert tick == int(t/dt+.5)
    check_saved(row["q"], a*math.exp(GAMMA*(times[tick]-t)))
    check_saved(row["observed"], (row["m"]/row["q"]-1)*math.exp(times[tick]/2))
    check_saved(row["predicted"], coefficient(s, row["q"]))
    check_saved(row["linear"], coefficient(s, 0))

    # Check the stored interpolation on its own endpoints before comparing
    # the independently located crossing of the second wave.
    j, x, y = (row[col] for col in ("left", "m_left", "m_right"))
    saved = row["crossing"]
    if saved is None:
        assert j is x is y is None
    else:
        assert x < a <= y and t-.10 <= times[j] < times[j+1] <= t+.10
        check_saved(saved, dt*(j+(a-x)/(y-x)))

    t2, corrected2 = forecast(case, a, new, s)
    tick2 = int(t2/dt+.5)
    q2 = a*math.exp(GAMMA*(times[tick2]-t2))
    measured = (m[tick2]-q2)/(q2*math.exp(-times[tick2]/2))
    found = cross(times, m, a, t2)
    stable &= scores.compare(key, "forecast", t, t2, .000003)
    stable &= scores.compare(key, "forecast", corrected, corrected2, .000003)
    ok_coeff = stable & scores.compare(key, "nearest tick", tick, tick2)
    ok_coeff &= scores.compare(key, "amplitude", row["m"], m[tick], .00001)
    ok_coeff &= scores.compare(key, "coefficient", row["observed"], measured, .003)
    ok_coeff &= scores.compare(key, "coefficient", row["predicted"], coefficient(s, q2), .003)
    ok_time = stable & scores.compare(key, "crossing", saved, found, .00001)
    if saved is not None:
        ok_time &= scores.compare(key, "amplitude", x, m[j], .00001)
        ok_time &= scores.compare(key, "amplitude", y, m[j+1], .00001)
    obs = np.array([row["observed"], measured])
    expected = np.array([row["predicted"], coefficient(s, q2)])
    advance = np.array([t-saved if saved is not None else math.nan,
                        t2-found if found is not None else math.nan])
    delta = np.array([t-corrected, t2-corrected2])
    scores.predict(key, "coefficient .60", ok_coeff, abs(obs-expected) <= .60)
    scores.predict(key, "crossing .30", ok_time, abs(advance-delta) <= .30*delta)
    if details:
        print(n, k, "level %.6f, coefficient %.6f / %.6f, advance %.7f / %.7f"
              % (a, obs[0], expected[0], advance[0], delta[0]))
    return obs, expected, advance, ok_coeff, ok_time


def paired(records, s, scores, details):
    for a in (s, 1.):
        for name, signs in (("center", (0,)), ("pair", (-.375, .375))):
            for n in COUNTS:
                key = n, name, a
                group = [records[n, k, a] for k in signs]
                obs, expected, advance = (np.mean(values, axis=0) for values in
                                          zip(*(row[:3] for row in group)))
                ok_coeff = all(row[3] for row in group)
                ok_time = all(row[4] for row in group)
                error = abs(obs-expected)
                scores.predict(key, "coefficient .075", ok_coeff, error <= .075)
                scores.predict(key, "cubic", ok_coeff, error < abs(obs-coefficient(s, 0)))
                if n != COUNTS[0]:
                    ratio = np.divide(advance, previous, out=np.full(2, math.nan),
                                      where=previous != 0)
                    scores.predict(key, "doubling", ok_time and prior_ok,
                                   abs(ratio-2**(-.5/GAMMA)) <= .075)
                    if details:
                        print(n, name, "level %.6f, doubling factor %.7f" % (a, ratio[0]))
                previous, prior_ok = advance, ok_time


def schedule(times, first, last, clock):
    start = int(np.searchsorted(times, first-.12))
    stop = int(np.searchsorted(times, last+.12, side="right"))
    if clock == "dense":
        return range(start, stop)
    ticks = []
    for i in range(start//16-1, stop//16+2):
        j = 16*i+(2 if i % 4 < 2 else -2)
        if start <= j < stop:
            ticks.append(j)
    return ticks


def decision(amps, margin):
    m, w, b = amps
    gap = (w-m)/(1+m)
    threshold = b/(1+m)+margin
    if gap > threshold:
        return 1
    if gap < -threshold:
        return -1
    return 0


def detect(ticks, values, margin):
    changes = prior = 0
    first = last = None
    for j in ticks:
        sign = decision(values[j], margin)
        if sign == 0:
            continue
        if sign == 1:
            last = j
        elif first is None:
            first = j
        if prior and sign != prior:
            changes += 1
        prior = sign
    return first, last, changes


def window(key, row, values, s, old, new, scores, stable):
    n, k, clock, margin = key
    case = n, k
    eps = 4/n
    dt = math.pi*eps/32
    times = np.arange(len(values))*dt
    beta = math.pi/16 if clock == "jitter" else 0.
    loss = (1-s*s)*math.sin(beta)**2
    low = (math.sqrt(s*s+loss)+margin)/(1-margin)
    high = (math.sqrt(1-loss)-margin)/(1+margin)
    check_saved(row["low"], low)
    check_saved(row["high"], high)
    assert low < high
    forecasts = []
    schedules = []
    for params in (old, new):
        forecasts.append((*forecast(case, low, params, s), *forecast(case, high, params, s)))
        t0, t1 = (forecast(case, a, params, s)[0] for a in (s, 1))
        schedules.append(schedule(times, t0, t1, clock))
    labels = ("start", "start_corrected", "end", "end_corrected")
    for label, x, y in zip(labels, *forecasts):
        check_saved(row[label], x)
        stable &= scores.compare(key, "forecast", x, y, .000003)
    first, last, changes = detect(schedules[1], values, margin)
    ok_count = scores.compare(key, "changes", row["changes"], changes)
    scores.predict(key, "at least three", stable and ok_count,
                   (row["changes"] >= 3, changes >= 3))
    ok_mid = stable
    spacing = math.pi*eps*(9/8 if clock == "jitter" else 1)
    for name, found, sign, index in (("first", first, -1, 1), ("last", last, 1, 3)):
        tick = row[name]
        amps = [row[col+"_"+name] for col in ("m", "w", "b")]
        reliable = stable & scores.compare(key, name+" tick", tick, found)
        if tick is None:
            assert amps == [None]*3
        else:
            assert tick in schedules[0] and decision(amps, margin) == sign
            for a, b in zip(amps, values[tick]):
                reliable &= scores.compare(key, "amplitude", a, b, .00001)
        ok_mid &= reliable
        scores.predict(key, name+" timing", reliable,
                       (j is not None and -1.2*eps <= sign*(f[index]-dt*j) <= spacing+1.2*eps
                        for j, f in zip((tick, found), forecasts)))

    def closer(left, right, forecast_row):
        if left is None or right is None:
            return False
        t0, a0, t1, a1 = forecast_row
        pair = dt*(left+right)
        return abs(pair-a0-a1) < abs(pair-t0-t1)

    scores.predict(key, "midpoint", ok_mid, (closer(row["first"], row["last"], forecasts[0]),
                                              closer(first, last, forecasts[1])))


def check(details):
    s, ratio = inputs()
    profiles = rows("profiles.csv", "n k a s d y t corrected crossing left m_left m_right "
                    "tick q m observed predicted linear", "n k a")
    windows = rows("windows.csv", "n k clock eta low high start start_corrected end end_corrected "
                   "first m_first w_first b_first last m_last w_last b_last changes",
                   "n k clock eta")
    scores = Scores()
    ref = profiles[641, 0, 1.]
    old = ref["d"], ref["y"]
    new = slow(s)
    stable = True
    for label, x, y in zip(("d", "y"), old, new):
        stable &= scores.compare(label, "relative projection", x/y if y else math.inf, 1., .000002)
    scores.predict("slow", "positive y", stable, (y > 0 for d, y in (old, new)))
    scores.predict("slow", "d/y in 315 interval", stable,
                   (y != 0 and ratio[0] < d/y < ratio[1] for d, y in (old, new)))
    print("Projections d,y from driver", old, "and replay", new)
    cases = [(n, k) for n in COUNTS for k in (-.375, 0., .375)]
    values = replay(cases, s)
    records = {}
    for case in cases:
        assert np.isfinite(values[case]).all()
        for a in (s, 1.):
            key = (*case, a)
            records[key] = profile(case, a, profiles.pop(key), values[case], s, old, new,
                                   scores, stable, details)
    paired(records, s, scores, details)
    for case in cases:
        for clock in ("dense", "jitter"):
            for eta in (.0001, .001):
                key = (*case, clock, eta)
                window(key, windows.pop(key), values[case], s, old, new, scores, stable)
    assert not (profiles or windows)
    print("322 checked 18 profiles and 36 windows on nine independent wave replays.")
    print("Largest grid differences", scores.worst)
    print("Failed grid comparisons", len(scores.differences), scores.differences)
    print("Hits", scores.hits)
    print("Misses", len(scores.misses), scores.misses)
    print("Unresolved", len(scores.unresolved), scores.unresolved)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    check(parser.parse_args().details)
