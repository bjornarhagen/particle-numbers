"""Reconstruct the clock, pulse times, shifted responses and residual tests."""
from collections import defaultdict
import csv
from itertools import product
from math import isfinite, pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = .00001
GRIDS = ((.988, .25, 320), (.988, .125, 320), (.988, .25, 512), (.986, .25, 320), (.986, .125, 320))
STYLES = ("fixed", "delay", "clock")


def fit(series, end=4600):
    """Locate the strongest untapered peak, then solve the stationarity condition."""
    values = series[1000:end]
    y = values-values.mean()
    center = (1000+end)*5
    t = np.arange(10000, end*10, 10)-center
    freq = np.fft.rfftfreq(65536, 10)*2*pi
    power = abs(np.fft.rfft(y, n=65536))
    peak = freq[np.argmax(power*((freq >= .005) & (freq <= .025)))]

    def slope(rate):
        cosine, sine = np.cos(t*rate), np.sin(t*rate)
        matrix = np.column_stack((cosine, sine, np.ones(len(t))))
        a, b, c = np.linalg.solve(matrix.T@matrix, matrix.T@y)
        residual = y-a*cosine-b*sine-c
        return residual@(t*(b*cosine-a*sine)), (a-1j*b)*np.exp(-1j*center*rate)

    lo, hi = peak-3e-5, peak+3e-5
    assert slope(lo)[0] > 0 > slope(hi)[0]
    for _ in range(40):
        mid = (lo+hi)/2
        if slope(mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    return mid, slope(mid)[1]


def delayed(y, seconds):
    # Newton forward differences on the four points from i-1 to i+2.
    j = int(seconds//10)
    x = seconds/10-j+1
    a = y[399+j:1602+j]
    assert len(a) == 1203
    return (a[:1200] + x*np.diff(a)[:1200] + .5*x*(x-1)*np.diff(a, n=2)[:1200]
            + x*(x-1)*(x-2)*np.diff(a, n=3)/6)


def controls():
    t = np.arange(0, 48001, 10)
    coef = -.0001+.0002j
    w = .011
    signal = 61+(coef*np.exp(1j*w*t)).real
    rate, actual = fit(signal)
    assert abs(rate-w) < 1e-14 and abs(coef-actual) < 1e-12
    for delay in (0, 811.05, 1621.95, 12745., 25141.7):
        exact = (coef*np.exp(1j*w*(t[400:1600]+delay))).real
        assert abs(exact-delayed(signal-61, delay)).max() < abs(coef)*4e-6


def read(name, fields):
    with (HERE/name).open() as file:
        rows = csv.DictReader(file)
        assert rows.fieldnames == fields.split()
        for row in rows:
            assert None not in row and None not in row.values()
            for k, v in row.items():
                if k != "schedule":
                    row[k] = float(v) if v else None
                    assert not v or isfinite(row[k])
            yield row


def times(grid, style, rates):
    w, h, _ = grid
    if style == "single":
        return np.zeros(1)
    n = 32 if w == .988 else 24
    ticks = np.arange(n)
    divisor = round(1/(.4*h))
    target = 2*pi*(n+1)/(n*rates[grid])
    if style == "fixed":
        period = 2*pi/rates[w, .25, 320]
        step = 811. if w == .988 else round((n+1)*period/n, 1)
        return ticks*round(step*divisor)
    if style == "clock":
        return np.rint(ticks*target*divisor)
    return ticks*round(target*divisor)


def reversal(single, rates, late):
    # Exploratory tests after seeing the fine-grid reversal.
    grid = (.988, .125, 320)
    delay = times(grid, "delay", rates)
    clock = times(grid, "clock", rates)
    assert np.array_equal(clock-delay, np.r_[np.zeros(14), np.ones(18)])
    early_rate = fit(single[grid][1], 2800)[0]
    assert np.array_equal(times(grid, "clock", {grid: early_rate}), delay)
    y, p = late[grid, BASE, "delay"]
    z, q = late[grid, BASE, "clock"]
    assert np.corrcoef(p, y-p)[0, 1] < -.52
    assert np.corrcoef(q, z-q)[0, 1] > .39
    assert .0006 < np.std((y-p)-(z-q))/np.std(y-p) < .0007
    for mesh, push in product(GRIDS, (BASE, .0001)):
        y, p = late[mesh, push, "delay"]
        z, q = late[mesh, push, "clock"]
        assert abs(np.std(y-p+q)/np.std(z)-1) < .0012


def check():
    controls()
    trials = list(read("trials.csv", "id w h dt radius count push schedule q0 final absorbed balance "
                       "sigma rate period re im full early early_sine early_trace late late_sine late_trace"))
    schedules = defaultdict(list)
    for pulse in read("pulses.csv", "id j tick time before after jump"):
        schedules[pulse["id"]].append(pulse)
    with (HERE/"series.csv").open() as f:
        assert next(f).strip() == "id,time,q12"
        series = np.loadtxt(f, delimiter=",")
    assert np.isfinite(series).all() and len(trials) == 35
    assert set(schedules) == set(series[:, 0]) == set(range(len(trials)))
    data, rates, single, results, seen, late = {}, {}, {}, {}, {}, {}
    for i, row in enumerate(trials):
        assert row["id"] == i
        grid = row["w"], row["h"], row["radius"]
        count, dt, style, push = (row[k] for k in ("count", "dt", "schedule", "push"))
        assert grid in GRIDS and dt == grid[1]*.4
        assert style in (*STYLES, "single") and 0 <= row["balance"] < 1e-7*row["q0"]
        assert abs(row["q0"]-row["final"]-row["absorbed"]) < row["balance"]+1e-12
        trace = series[series[:, 0] == i]
        assert np.array_equal(trace[:, 1], np.arange(0, 48001 if style == "single" else 16001, 10))
        y = trace[:, 2]
        if style == "single":
            assert i < 5 and push == BASE and grid not in single
            assert all(row[k] is None for k in list(row)[-7:])
            rate, coef = fit(y)
            single[grid] = row, y
            rates[grid] = rate
            assert abs(rate-row["rate"]) < 1e-12
            assert abs(coef-complex(row["re"], row["im"])) < 1e-11
            assert abs(row["period"]*row["rate"]-2*pi) < 1e-12
            assert abs(row["sigma"]-rate) < 1e-6
        ref, original = single[grid]
        assert all(ref[k] == row[k] for k in ("sigma", "rate", "period", "re", "im", "q0"))
        ticks = times(grid, style, rates)
        assert len(ticks) == count == len(schedules[i])
        for j, (tick, p) in enumerate(zip(ticks, schedules[i], strict=True)):
            assert p["j"] == j and p["tick"] == tick and abs(p["time"]-tick*dt) < 1e-10
            assert abs(p["after"]-p["before"]) <= p["jump"]+1e-12 and 0 <= p["jump"] < 1e-10
            if j == 0:
                assert abs(p["before"]-row["q0"]) < 1e-12
        if style == "single":
            continue
        key = grid, push, style
        assert key not in results
        results[key] = row
        history = grid, push, tuple(ticks)
        if history in seen:
            assert np.array_equal(y, seen[history])
        seen[history] = y
        t = np.arange(4000, 16000, 10)
        signal = y[400:1600]
        timespan = dt*(ticks[-1]-ticks)
        ratio = push/BASE
        summed = sum(delayed(original-original[0], age) for age in timespan)*ratio
        late[key] = signal[600:], summed[600:]
        phasor = np.exp(1j*rates[grid]*timespan).sum()
        coefficient = complex(row["re"], row["im"])*ratio
        harmonic = (phasor*coefficient*np.exp(1j*t*rates[grid])).real
        full = abs(coefficient)*count/np.sqrt(2)
        assert abs(full-row["full"]) < 1e-12
        for tag, window in (("early", slice(600)), ("late", slice(600, None))):
            assert abs(signal[window].std()-row[tag]) < 1e-14
            for what, forecast in (("trace", summed), ("sine", harmonic)):
                error = np.std((signal-forecast)[window])/full
                assert abs(error-row[tag+"_"+what]) < 1e-7
    assert set(results) == set(product(GRIDS, (BASE, .0001), STYLES))
    reversal(single, rates, late)
    for grid in GRIDS:
        fixed, delay, clock = (results[grid, BASE, label] for label in STYLES)
        data[grid] = (fixed["late"]/clock["late"], delay["late"]/clock["late"],
                      results[grid, .0001, "clock"]["late_trace"]/clock["late_trace"])
    improvement, retimed, effect = np.array(list(data.values())).T
    assert sum(improvement >= 5) == 2 and sum(retimed > 1) == 4 and all(effect > 2)
    weak = [r for r in results.values() if r["push"] == BASE]
    for tag in ("early", "late"):
        assert max(r[tag+"_trace"] for r in weak) < .001
        good = [r for r in weak if r[tag+"_trace"]*r["full"] < .5*r[tag]]
        assert len(good) == 11 and sum(r["schedule"] == "clock" for r in good) == 2
    print(f"70   Checked {len(results)} schedules ({len(seen)} distinct trains). "
          "Fivefold improvement in two of five weak comparisons.")


if __name__ == "__main__":
    check()
