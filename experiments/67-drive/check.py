"""Independent checks of pulse timings, complex gains and held-out waveforms."""
import csv
from itertools import product
from math import pi
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PULSE = .0001


def expected():
    # (w,h,radius,count,ratio,alternate,push), independent of run order.
    keys = set()
    for w, h in product((.988, .984), (.25, .125)):
        keys.add((w, h, 320, 1, 0, 0, PULSE))
        ratios = {.5, 137/144, 1, 33/32, 17/16, 2}
        if h == .25:
            ratios.update((15/16, 31/32, 1.5))
        keys.update((w, h, 320, 16, x, 0, PULSE) for x in ratios)
    for h in (.25, .125):
        keys.add((.988, h, 320, 32, 33/32, 0, PULSE))
        keys.update((.988, h, 320, 16, x, 0, .01) for x in (1, 17/16))
    keys.update((.988, .25, 320, 16, x, 1, PULSE) for x in (.5, 1))
    keys.update((.988, .25, 320, 32, x, 0, PULSE) for x in (1, 65/64))
    keys.add((.988, .25, 512, 1, 0, 0, PULSE))
    keys.update((.988, .25, 512, 16, x, 0, PULSE) for x in (1, 17/16))
    return keys


def phasor(sigma, interval, count, alternate):
    # Each additional sign reversal adds half a turn to a geometric series.
    # Reverse summation order, starting at the final kick.
    phase = (sigma*interval + pi*alternate + pi) % (2*pi)-pi
    x = phase/(2*pi)
    final_sign = (-1)**((count-1)*alternate)
    return final_sign*np.exp(.5j*(count-1)*phase)*np.sinc(count*x)/np.sinc(x)


def project(angles, signal):
    # Remove the intercept first. Project on cos and sin, correcting for
    # the nonzero cross term over a nonintegral number of cycles.
    x, y = np.cos(angles), np.sin(angles)
    x, y = x-x.mean(), y-y.mean()
    values = signal-signal.mean()
    xx, yy, xy = x@x, y@y, x@y
    u, v = x@values, y@values
    return ((u*yy-v*xy)-1j*(v*xx-u*xy))/(xx*yy-xy*xy)


def controls():
    for n in (16, 32):
        for d, a, want in ((1, 0, 1), (2, 0, 1), (.5, 0, 0), (.5, 1, -1),
                           (1, 1, 0), (1+1/n, 0, 0), (1-1/n, 0, 0)):
            assert abs(phasor(2*pi, d, n, a)-want) < 1e-13
        t = np.arange(0, 12, .09)
        delay = .73
        for a in (0, 1):
            response = sum((-1)**(j*a)*np.cos(t+(n-j-1)*delay) for j in range(n))/n
            assert abs(project(t, 5+response)-phasor(1, delay, n, a)) < 1e-13


def read():
    labels = ("id w h dt radius count ratio alternate push interval gap sigma q0 qfinal "
              "absorbed balance jump sum_re sum_im q_re q_im q_rms q_error center_re "
              "center_im center_rms center_error")
    with (HERE/"trials.csv").open() as f:
        parsed = csv.DictReader(f)
        assert parsed.fieldnames == labels.split()
        trials = [{k: float(v) for k, v in r.items()} for r in parsed]
    assert all(np.isfinite(list(r.values())).all() for r in trials)
    keys = [tuple(r[k] for k in "w h radius count ratio alternate push".split()) for r in trials]
    assert len(trials) == len(set(keys)) == 47 and set(keys) == expected()
    with (HERE/"series.csv").open() as f:
        assert next(f).strip() == "id,time,q12,center"
        traces = np.loadtxt(f, delimiter=",").reshape(len(trials), 1601, 4)
    assert np.isfinite(traces).all()
    assert np.all(traces[:, :, 0] == np.arange(47)[:, None])
    assert np.all(traces[:, :, 1] == np.arange(0, 16001, 10))
    assert np.all(traces[:, :, 3] >= 0)
    return trials, traces


def verify(trials, traces):
    # 37 predicted the same modes in a smaller box before the new launches.
    with (HERE.parents[1]/"experiments/37-spectrum/modes.csv").open() as f:
        modes = {(float(r["w"]), float(r["h"])): r for r in csv.DictReader(f)
                 if float(r["width"]) == 128 and float(r["dt"]) == .4*float(r["h"])}
    singles = {(r["w"], r["h"], r["radius"]): i for i, r in enumerate(trials) if r["count"] == 1}
    for i, r in enumerate(trials):
        w, h, width, n = r["w"], r["h"], r["radius"], int(r["count"])
        assert r["id"] == i and r["dt"] == .4*h
        ref = modes[w, h]
        assert abs(float(ref["q"])-r["q0"]) < 1e-7
        assert abs(float(ref["frequency"])-r["sigma"]) < 1e-9
        assert abs(float(ref["gap"])-r["gap"]) < 1e-13
        assert 0 < r["sigma"] < r["gap"]
        assert abs(r["q0"]-r["qfinal"]-r["absorbed"]) <= r["balance"]+1e-12
        assert 0 <= r["balance"] < r["q0"]*1e-7 and 0 <= r["jump"] < 1e-10
        rate = trials[singles[w, .25, 320]]["sigma"]
        assert r["interval"] == round(2*pi*r["ratio"]/rate, 1)
        factor = phasor(r["sigma"], r["interval"], n, int(r["alternate"]))
        assert abs(complex(r["sum_re"], r["sum_im"])-factor) < 1e-12
        calibration = traces[singles[w, h, width], 400:1000]
        target = traces[i, 1000:1600]
        for col, name in ((2, "q"), (3, "center")):
            coef = project(r["sigma"]*calibration[:, 1], calibration[:, col])
            full = coef*n*r["push"]/PULSE
            phase = r["sigma"]*target[:, 1]
            observed = target[:, col]
            ratio = project(phase, observed)/full
            pred = abs(full*factor)*np.cos(phase+np.angle(full*factor))
            scale = abs(full)/np.sqrt(2)
            calculated = [ratio.real, ratio.imag, observed.std()/scale, (observed-pred).std()/scale]
            saved = [r[name+"_"+k] for k in ("re", "im", "rms", "error")]
            np.testing.assert_allclose(calculated, saved, rtol=0, atol=1e-8)


def check():
    controls()
    trials, traces = read()
    verify(trials, traces)
    weak = [r for r in trials if r["push"] == PULSE]
    strong = [r for r in trials if r["push"] != PULSE]
    for r in weak:
        spacing, amp = r["ratio"], r["q_rms"]
        if r["alternate"]:
            assert (amp > .90 if spacing == .5 else amp < .10)
        elif spacing in (1., 2.) and r["count"] == 16:
            assert amp > .90
        elif spacing in (.5, 1.5, 15/16, 17/16):
            assert amp < .10
        elif spacing == 33/32:
            assert (.55 < amp < .72 if r["count"] == 16 else amp < .10)
    high = max(r["q_error"] for r in weak)
    assert high < .05 and all(r["q_error"] > .05 for r in strong)
    misses = [(r["w"], r["count"]) for r in weak if r["center_error"] >= .05]
    assert misses == [(.984, 1), (.984, 1)]
    assert all(r["center_error"] > .05 for r in strong)
    print(f"67   Verified {len(trials)} responses. Largest weak charge error {high:.2%}. "
          f"{len(misses)} center checks and {len(strong)} strong trains exceed the tolerance.")


if __name__ == "__main__":
    check()
