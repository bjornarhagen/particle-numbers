"""Test packet speeds, the unstable band and finite-box selection."""
from collections import defaultdict
import csv
from math import ceil, cosh, isclose, isfinite, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

import speeds


HERE = Path(__file__).resolve().parent
GRIDS = ((.25, .1), (.25, .05), (.125, .05))
SMALL = {128: 6, 144: 7, 256: 12}
EDGE = (14.25, 14.5, 15)
LONG = {2885.5: 136, 2906.75: 137, 2928: 138}
SPINS = {.89: 139, .895: 138, .905: 136, .91: 135}


def table(name, fields):
    rows = {}
    with (HERE/name).open() as file:
        for raw in csv.DictReader(file):
            r = {k: v if k == "kind" else float(v) if v else None for k, v in raw.items()}
            assert all(isfinite(v) for k, v in r.items() if k not in ("kind", "rate"))
            assert r["k"] > 0 and 0 <= r["q_error"] < 1e-9
            assert isclose(r["k"]*r["length"], 2*pi*r["mode"])
            key = tuple(r[k] for k in fields.split())
            assert key not in rows
            rows[key] = r
    return rows


def linear_maps(kind, w, k, h, dt):
    """First-order continuum system and actual two-layer update in rotating axes."""
    g = 4.5
    if kind == "mixed":
        b = sqrt((1-w*w)/(g*g-16))
        u = sqrt(1-g*b*b)
    else:
        b = sqrt((w*w+g-1)/16)
        u = 0.
    p = (2*sin(k*h/2)/h)**2
    c = 1-(w*dt)**2/2
    s = sqrt(1-c*c)
    back = np.array([[1., 0, 0], [0, c, s], [0, -s, c]])
    # Hessian in fixed axes at the instant v is positive real.
    H = np.array([[3*u*u+g*b*b-1, 2*g*u*b, 0],
                  [2*g*u*b, 1-g*(1-u*u)+48*b*b, 0],
                  [0, 0, 1-g*(1-u*u)+16*b*b]])
    eye, zero = np.eye(3), np.zeros((3, 3))
    step = np.block([[back@(2*eye-dt*dt*(p*eye+H)), -back@back], [eye, zero]])
    # Angular disturbance with unit amplitude at t=0. Express the Taylor
    # start at t=−dt in the frame rotating with the background at that time.
    prev = back.T@np.array([0, s, c-p*dt*dt/2])
    start = np.array([0., 0., 1., *prev])
    H[1:, 1:] -= w*w*np.eye(2)
    C = np.array([[0., 0, 0], [0, 0, 2*w], [0, -2*w, 0]])
    flow = np.block([[zero, eye], [-k*k*eye-H, C]])
    return flow, step, start


def stress_test():
    """Compare the low-k prediction to the slope of pressure against energy."""
    def uniform(kind, w):
        u, b = speeds.background(kind, w)
        kinetic = .5*(w*b)**2
        potential = ((1-u*u-4.5*b*b)**2+(16-4.5**2)*b**4)/4+.5*b*b
        return np.array([kinetic-potential, kinetic+potential])

    k = 1e-5
    for kind in ("mixed", "sound"):
        for w in ((.9,) if kind == "mixed" else (.5, .9, 1.1)):
            dp, de = uniform(kind, w+1e-6)-uniform(kind, w-1e-6)
            if kind == "mixed":
                expected = (w*w-1)/(3*w*w-1)
                limit = -(speeds.growth(kind, w, k)/k)**2
            else:
                expected = (3.5+w*w)/(3.5+3*w*w)
                limit = speeds.velocities(kind, w, k)[0]**2
            assert abs(expected-dp/de) < 1e-8 and abs(expected-limit) < 1e-8


def check_packets():
    data = table("packets.csv", "kind w mode h dt epsilon")
    carriers = [("angle", 0, 16), ("angle", 0, 64), ("mass", 0, 64), ("mass", 0, 128),
                ("sound", .5, 16), ("sound", .9, 16), ("sound", .9, 64), ("sound", 1.1, 16)]
    expected = {(*key, *grid, 1e-5) for key in carriers for grid in GRIDS}
    for key in (("mass", 0., 64), ("sound", .9, 16)):
        expected.update(((*key, .125, .05, 1e-6), (*key, .0625, .025, 1e-5)))
    assert data.keys() == expected
    for (kind, w, mode, h, dt, eps), r in data.items():
        assert r["length"] == 512 and r["width"] == 30 and r["time"] == 160
        assert 0 < r["first_zero"] < r["last_zero"] <= 160
        k = r["k"]
        period = (r["last_zero"]-r["first_zero"])/r["periods"]
        assert isclose(r["measured_phase"], 2*pi/(period*k))
        assert isclose(r["measured_group"], r["center"]/160)
        assert abs(r["measured_phase"]-r["grid_phase"]) < .00013
        assert abs(r["measured_group"]-r["grid_group"]) < .00065
        if kind == "sound":
            flow, step, _ = linear_maps(kind, w, k, h, dt)
            slow = min(abs(np.linalg.eigvals(flow).imag))
            angle = min(abs(np.angle(np.linalg.eigvals(step))))
            assert isclose(slow/k, r["phase"]) and isclose(angle/(dt*k), r["grid_phase"])
        else:
            assert isclose((k*r["phase"])**2, k*k+int(kind == "mass"))
            assert isclose(r["phase"]*r["group"], 1.)
            assert isclose((2*sin(dt*k*r["grid_phase"]/2)/dt)**2,
                           (2*sin(k*h/2)/h)**2+int(kind == "mass"))
        for field, grid in (("grid_group", (h, dt)), ("group", (0., 0.))):
            a, b = k-1e-5, k+1e-5
            low, high = [q*speeds.velocities(kind, w, q, *grid)[0] for q in (a, b)]
            assert abs((high-low)/(b-a)-r[field]) < 1e-8
        if eps == 1e-6:
            other = data[kind, w, mode, h, dt, 1e-5]
            for col in ("measured_phase", "measured_group"):
                assert abs(other[col]-r[col]) < 1e-7


def check_modes():
    data = table("modes.csv", "kind w length h dt epsilon seed mode")
    groups = defaultdict(dict)
    for key, r in data.items():
        kind, w, length, h, dt, eps, seed, m = key
        groups[key[:-1]][m] = r
        flow, step, start = linear_maps(kind, w, r["k"], h, dt)
        assert abs(max(np.linalg.eigvals(flow).real)-r["growth"]) < 1e-9
        assert abs(log(max(abs(np.linalg.eigvals(step))))/dt-r["grid_growth"]) < 1e-9
        # Propagate every phase impulse with the independent linearization.
        advance = np.linalg.matrix_power(step, round(30/dt))
        state = advance@start
        for t in (60, 90, 120):
            state = advance@state
            gain = r[f"gain{t}"]
            assert isclose(abs(state[2]), gain, abs_tol=.0002, rel_tol=5e-6)
            if not r["grid_growth"]:
                assert gain < 1.001
        a, b, c = (r[f"smooth{t}"] for t in (40, 70, 100))
        if 1 < a < b < c and c > 10 and a+c > 2*b:
            assert isclose(2*b*cosh(30*r["rate"]), a+c)
            assert abs(r["rate"]-r["grid_growth"]) < 1e-7
        else:
            assert r["rate"] is None
    expected = {(kind, .9, length, *g, 1e-8, 25) for kind in ("mixed", "sound")
                for length in SMALL for g in GRIDS}
    expected.update(("mixed", .9, length, .125, .05, 1e-9, 42) for length in SMALL | LONG)
    expected.update(("mixed", .9, length, .25, .1, 1e-8, 25) for length in LONG)
    expected.update(("mixed", w, 2906.75, .25, .1, 1e-8, 25) for w in SPINS)
    expected.update(("mixed", .9, length, *g, 1e-8, 25)
                    for length in EDGE for g in (GRIDS[0], GRIDS[2]))
    assert groups.keys() == expected
    for (kind, w, length, h, dt, eps, seed), rows in groups.items():
        assert rows.keys() == set(range(1, ceil(.6*length/(2*pi))+1))
        if kind == "sound":
            assert all(r["grid_growth"] == 0 and r["rate"] is None for r in rows.values())
            continue
        if length in EDGE:
            assert (rows[1]["grid_growth"] > 0) == (length > 14.46)
            assert all(r["grid_growth"] == 0 for m, r in rows.items() if m > 1)
            a = rows[1]["gain120"]
            assert {14.25: a < 1, 14.5: 1.6 < a < 1.8, 15: 31 < a < 33}[length]
            continue
        winner = (SMALL | LONG)[length] if w == .9 else SPINS[w]
        for col in ("growth", "grid_growth", "rate"):
            assert max(rows, key=lambda m: rows[m][col] or 0) == winner
        brightest = max(rows, key=lambda m: rows[m]["gain120"])
        assert brightest == winner-int(w in (.89, .91))
        if w == .9 and length in LONG:
            assert round(4*winner*speeds.peak_wavelength(w))/4 == length
            assert max(rows, key=lambda m: rows[m]["gain60"]) == winner-1
            assert 1 < rows[winner]["gain120"]/rows[winner-1]["gain120"] < 1.0002


if __name__ == "__main__":
    stress_test()
    check_packets()
    check_modes()
    print("25   Verified 28 wave packets, 37 paired spectra and the 136–138 length controls")
