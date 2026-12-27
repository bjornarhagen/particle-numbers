"""Check both wall modes and reconstruct the collision decisions from samples."""
from collections import defaultdict
import csv
from math import atanh, ceil, isclose, isfinite, log, pi, sqrt
from pathlib import Path
from types import SimpleNamespace

import numpy as np

import tilt


HERE = Path(__file__).resolve().parent
BASE, SHORT, FINE = (.125, .025), (.125, .0125), (.0625, .0125)


def rows(name):
    with (HERE/name).open() as f:
        for row in csv.DictReader(f):
            data = {k: v if k == "launch" else float(v) if v else None for k, v in row.items()}
            assert all(isfinite(v) for k, v in data.items() if k != "launch" and v is not None)
            yield SimpleNamespace(**data)


def modes():
    samples = list(rows("modes.csv"))
    assert [(r.h, r.dt) for r in samples] == [(.25, .05), BASE, SHORT, FINE]
    for r in samples:
        assert r.width == 64 and r.periods == 10
        assert isclose(r.period, (r.last-r.first)/r.periods)
        assert isclose(r.growth, (log(r.gain8)-log(r.gain2))/6)
        assert isclose(r.delay, r.small-r.large)
        assert abs(r.period-2*pi/sqrt(3)) < 6e-5
        assert abs(r.growth-1) < 5e-6
        assert abs(r.delay-log(1e4)) < 5e-5
    fine = samples[-1]
    for col in ("shape_residual", "tilt_residual"):
        a, b, c, d = [getattr(r, col) for r in samples]
        assert a > 40*b and b == c and b > 50*d > 0
    assert abs(fine.period-2*pi/sqrt(3)) < 7e-8
    assert abs(fine.growth-1) < 3e-9 and abs(fine.delay-log(1e4)) < 1e-6


def events(r, samples):
    """Read the center and the three probes in time order."""
    hits, outgoing = [], []
    armed = True
    for before, after in zip(samples, samples[1:]):
        def crossing(site):
            z, w = [complex(getattr(row, f"re{site}"), getattr(row, f"im{site}"))
                    for row in (before, after)]
            assert isclose(after.time-before.time, r.dt)
            alpha = -z.real/(w-z).real
            return before.time+alpha*r.dt, abs((z+alpha*(w-z)).imag)

        if armed and before.re0 > 0 >= after.re0:
            hits.append(crossing(0))
            outgoing.clear()
            armed = False
        if after.re0 > .5:
            armed = True
        probe = 4+len(outgoing)
        if hits and armed and getattr(before, f"re{probe}") < 0 <= getattr(after, f"re{probe}"):
            outgoing.append(crossing(probe))
            if probe == 6:
                break
    assert len(hits) == r.hits and len(outgoing) == r.reached
    for k in range(6):
        group, i = (hits, k) if k < 3 else (outgoing, k-3)
        t = getattr(r, ("hit" if k < 3 else "t")+str(k+1))
        m = getattr(r, f"abs{k+1}")
        if i >= len(group):
            assert t is None and m is None
        else:
            assert isclose(t, group[i][0]) and isclose(m, group[i][1], rel_tol=1e-8)
    if r.t6 is None:
        assert r.min6 is None and r.where6 is None and r.left6 is None
    else:
        z = complex(r.re_left, r.im_left)
        d = complex(r.re_right, r.im_right)-z
        f = min(1, max(0, -(z/d).real)) if d else 0.
        assert isclose(r.left6+f*r.h, r.where6, abs_tol=1e-9)
        assert isclose(abs(z+f*d), r.min6, abs_tol=1e-10)
        assert 0 <= r.min6 <= r.abs6+1e-12


def thresholds(r, samples, reference):
    t = np.array([x.time for x in samples])
    assert t[0] == 0 and t[-1] == r.duration and np.all(np.diff(t) > 0)
    assert set(np.arange(0, r.duration+1, 5)) <= set(t)
    assert r.reference_time == (reference.t6 or r.duration)
    peak, gain, diff = np.array([(x.peak, x.tangent, x.difference) for x in samples]).T
    for y, expected in ((peak, r.peak_until), (gain, r.gain_until)):
        maximum = max(y[t < r.reference_time].max(), np.interp(r.reference_time, t, y))
        assert isclose(maximum, expected)
    assert isclose(peak[0], r.epsilon*gain[0]) and diff[0] == 0
    if r.parity < 0:
        assert all(x.im0 == 0 for x in samples)
    if r.epsilon == 0:
        assert all(x.im0 == x.im4 == x.im5 == x.im6 == x.peak == x.difference == 0
                   for x in samples)
        assert r.free is r.observed01 is r.observed10 is r.tangent01 is r.tangent10 is r.real10 is None
        return
    if r.launch == "growing":
        g = 1/sqrt(1-r.speed**2)
        assert isclose(r.free/g, log(.1*g/r.epsilon)-r.speed*atanh(r.speed))
    else:
        assert r.free is None
    for y, target, when in ((peak, .01, r.observed01), (peak, .1, r.observed10),
                            (gain*r.epsilon, .01, r.tangent01), (gain*r.epsilon, .1, r.tangent10),
                            (diff, .1, r.real10)):
        j = np.flatnonzero(y >= target)[0]
        assert isclose(t[j]-t[j-1], r.dt)
        assert isclose(when, np.interp(target, y[j-1:j+1], t[j-1:j+1]))
    assert abs(r.observed01-r.tangent01) < .000028
    assert abs(r.observed10-r.tangent10) < .0052
    assert r.observed01 < r.observed10 < r.real10


def replay(r):
    """Evolve both sides of the tilted pair in a wider box, in complex arithmetic."""
    h, dt, v = r.h, r.dt, r.speed
    x = np.arange(-224+h, 224, h)
    g = 1/sqrt(1-v*v)
    left, right = g*(x+r.half_gap), g*(x-r.half_gap)
    a, b = np.tanh(left), np.tanh(right)
    s, t = np.exp(-v*left)/np.cosh(left), np.exp(v*right)/np.cosh(right)
    u = a-b-1 + 1j*r.epsilon*(s+t)
    p = -v*g*(1/np.cosh(left)**2+1/np.cosh(right)**2)
    p = p + 1j*r.epsilon*g*((1+v*a)*s+(1-v*b)*t)
    weights = np.array([2, -27, 270, -490, 270, -27, 2])/(180*h*h)
    A = 1/(2-2**(1/3))
    end = ceil(r.t6/dt)
    for j in range(end):
        if j == end-1:
            old = u.copy()
        for d in (A*dt, (1-2*A)*dt, A*dt):
            u += .5*d*p
            p += d*(np.convolve(u+1, weights, "same")+2*(1-abs(u)**2)*u)
            u += .5*d*p
    k = np.searchsorted(x, 6)
    assert old[k].real < 0 <= u[k].real
    f = old[k].real/(old[k]-u[k]).real
    path = old+f*(u-old)
    assert abs((end-1+f)*dt-r.t6) < 1e-7 and abs(abs(path[k])-r.abs6) < 1e-7
    # Compare distances at vertices and interior perpendiculars to each segment.
    path = np.r_[-1., path, -1.]
    d = np.diff(path)
    product = path[:-1].conj()*d
    interior = (-product.real > 0) & (-product.real < abs(d)**2)
    distance = min(abs(path).min(), (abs(product.imag[interior])/abs(d[interior])).min())
    assert abs(distance-r.min6) < 1e-7


def collisions():
    def key(r):
        return r.h, r.dt, r.speed, r.parity, r.launch, r.epsilon

    trials, trace = {}, defaultdict(list)
    for r in rows("collisions.csv"):
        assert key(r) not in trials
        trials[key(r)] = r
    for r in rows("history.csv"):
        trace[key(r)].append(r)
    expected = {(*config, eps): duration for *config, duration, seeds in tilt.batches()
                for eps in [0., *seeds]}
    assert len(expected) == 75 and trials.keys() == trace.keys() == expected.keys()
    for k, r in trials.items():
        assert r.width == 160 and r.half_gap == 8 and r.duration == expected[k]
        assert abs(r.energy-(8/3)/sqrt(1-r.speed**2)) < 2e-5
        assert 0 <= r.error < 7e-6
        events(r, trace[k])
        thresholds(r, trace[k], trials[*k[:-1], 0])
        if r.speed != .1988:
            continue
        if r.epsilon == 0:
            assert r.hits == 2 and r.reached == 3
            assert abs(r.hit1-34.710) < .001 and abs(r.hit2-47.369) < .001
            assert abs(r.t6-79.924) < .001
        base = trials[*BASE, *k[2:]]
        assert (r.reached, r.hits) == (base.reached, base.hits)
        for name in ("observed01", "observed10", "t6", "abs6", "min6", "peak_until"):
            a, b = getattr(base, name), getattr(r, name)
            assert (a is b is None) or abs(a-b) < .002

    for grid in (BASE, FINE):
        for parity, mode, level, lo, hi in ((1, "growing", .1, 9.75e-35, 1e-34),
                                             (1, "growing", .01, 9.75e-36, 1e-35),
                                             (-1, "growing", .1, 2e-32, 2.4e-32),
                                             (1, "rest", .1, 1.9e-34, 2.1e-34)):
            low, high = [trials[*grid, .1988, parity, mode, e] for e in (lo, hi)]
            assert low.peak_until < level < high.peak_until
            assert lo < level/low.gain_until < hi
        example = trials[*grid, .1988, 1, "growing", 1e-33]
        assert example.hits == 2 and .010 < example.t6-example.reference_time < .011
        assert .836 < example.abs6 < .838 and .817 < example.min6 < .818
        assert .004 < trials[*grid, .1988, -1, "growing", 1e-33].abs6 < .005
        assert .47 < trials[*grid, .1988, 1, "rest", 1e-33].abs6 < .48
        replay(example)


if __name__ == "__main__":
    modes()
    collisions()
    print("30   Verified both wall modes, 75 collision records and two wider-box replays")
