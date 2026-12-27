"""Check translated copies, time sensitivity, exact dispersion and roughness."""
from collections import defaultdict
import csv
from math import exp, gcd, isclose, isfinite, pi, sqrt

import numpy as np

import revivals as rv


def rows(name):
    with (rv.HERE/name).open() as file:
        for raw in csv.DictReader(file):
            row = {k: v if k in ("case", "time") else float(v) for k, v in raw.items()}
            assert all(isfinite(v) for v in row.values() if not isinstance(v, str))
            yield row


def check_shifts(wave, p, q, m, count):
    """Predict the complex field in position space using translated Gaussians."""
    divisor = gcd(p, q)
    p, q = p//divisor, q//divisor
    j = np.arange(q)
    weights = np.fft.ifft(np.exp(-2j*pi*p*j*j/q))
    active = abs(weights) > 1e-9
    assert active.sum() == count
    if q % 2 == 0:
        assert np.array_equal(active, (j % 2 == q//2 % 2))
    assert np.max(abs(abs(weights[active])**2-1/count)) < 1e-11
    n = len(wave)
    centers = np.rint(n*j/q).astype(int)
    probe = np.concatenate([centers, centers+n//(6*m), np.arange(0, n, 257)]) % n
    delta = probe[:, None]/n-j/q
    # For these widths, other periodic images are negligible.
    gaussian = np.exp(-2*(pi*m*(delta-np.rint(delta)))**2)
    predicted = sqrt(2*sqrt(pi)*m)*(gaussian@weights)
    assert np.max(abs(wave[probe]-predicted)) < 1e-9


def check_copies():
    data = {}
    for r in rows("copies.csv"):
        p, q, m, radius, samples = (int(r[k]) for k in ("p", "q", "m", "radius", "samples"))
        case = r["case"]
        key = p, q, m, samples, case, radius
        assert key not in data
        data[key] = r
        delta = {"ideal": 0, "massive": 0, "earlier": -rv.OFFSET, "later": rv.OFFSET}[case]
        assert r["clock"] == p/q+delta
        assert abs(r["mean_power"]-1) < 1e-12
        dq = q//gcd(p, q)
        count = dq if dq % 2 else dq//2
        assert r["harmonic"] == count
        assert abs(r["contrast"]-r["fraction"]*exp(-(count/(2*m))**2)) < 1e-11
        time = p/q+delta if delta else (p, q)
        wave = rv.pulse(m, time, radius, samples)
        power = abs(wave)**2
        assert isclose(r["peak_power"], power.max())
        assert abs(r["contrast"]-abs(np.fft.fft(power)[count])/samples) < 1e-11
        for level in (25, 50, 75):
            bright = power > power.max()*(level/100)
            regions = np.count_nonzero(bright ^ np.roll(bright, 1))//2
            assert r[f"count{level}"] == regions
            if case == "ideal" and m >= 128:
                assert regions == count
        if case == "ideal":
            check_shifts(wave, p, q, m, count)
        if radius:
            # Exact phase lag of the massive branch relative to n².
            n = np.arange(1-8*m, 8*m)
            weights = np.exp(-(n/m)**2)
            lag = n**4/(radius**2*(1+np.sqrt(1+(n/radius)**2))**2)
            predicted = abs(weights@np.exp(2j*pi*lag*p/q)/weights.sum())**2
        else:
            predicted = 1/sqrt(1+(2*pi*delta*m*m)**2)
            assert abs(r["fraction"]-exp(-(2*pi*count*m*delta)**2)) < 1e-10
        assert abs(r["overlap"]-predicted) < 1e-10
    expected = set()
    for p, q, m, n in rv.packets():
        expected.add((p, q, m, n, "ideal", 0))
        if p == 1 and q in (135, 137, 139):
            expected.update((p, q, m, n, tag, 0) for tag in ("earlier", "later"))
    overlaps = []
    for k in range(4, 10):
        key = (1, 137, 256, 65536, "massive", 4**k)
        expected.add(key)
        overlaps.append(data[key]["overlap"])
    assert expected == data.keys() and len(data) == 95
    assert overlaps == sorted(overlaps) and overlaps[0] < .04 and overlaps[-1] > .99999
    assert data[1, 137, 32, 131072, "ideal", 0]["count50"] == 46
    assert data[1, 137, 256, 65536, "earlier", 0]["clock"] == rv.ALPHA
    for m in (128, 256, 512, 1024, 2048):
        for case in ("ideal", "earlier", "later"):
            a, b = [data[1, 137, m, n, case, 0] for n in (65536, 131072)]
            assert abs(a["contrast"]-b["contrast"]) < 1e-12
            assert abs(a["overlap"]-b["overlap"]) < 1e-12


def slope(series, first=256, field="boxes"):
    y = np.log2([series[first*2**j][field] for j in range(5)])
    return (y@np.arange(-2, 3))/10


def check_gate(time, points):
    """Rebuild the smallest spectrum and recount boxes using overlapping windows."""
    k = np.arange(1, 4096)
    coeff = np.sin(pi*k/4)/(pi*k)*(1-k/4096)
    spectrum = np.zeros(32768, complex)
    spectrum[0] = .25
    spectrum[k] = spectrum[-k] = coeff*np.exp(-2j*pi*rv.clock(time)*k*k)
    wave = np.fft.ifft(spectrum, norm="forward")
    power = np.tile(abs(wave)**2, 2)
    for b, row in points.items():
        size = len(wave)//int(b)
        windows = np.lib.stride_tricks.sliding_window_view(power, size+1)
        all_origins = windows[:len(wave):size//4]
        expected = b*(1+np.ptp(all_origins, axis=1).sum()/4)
        assert isclose(row["boxes"], expected, rel_tol=1e-8)
        assert abs(row["mean_step"]-abs(wave-np.roll(wave, size)).mean()) < 1e-9


def check_scales():
    groups = defaultdict(dict)
    for r in rows("scales.csv"):
        k = (r["cutoff"], r["smooth"], r["samples"])
        series = groups[k].setdefault(r["time"], {})
        b = r["bins"]
        assert b not in series
        series[b] = r
        assert b <= r["boxes"] and 0 < r["mean_step"] <= r["rms_step"]
    grids = [(2**j, 0, 8*2**j) for j in (12, 14, 16, 18)]
    blurred = (65536, 1, 8*65536)
    dense = (65536, 0, 16*65536)
    assert groups.keys() == set(grids+[blurred, dense])
    for (cutoff, smooth, samples), series in groups.items():
        times = {name: rv.clock(t) for name, t in rv.readings(cutoff)}
        assert series.keys() == times.keys()
        bins = [2**j for j in range(5, 15) if 2**j <= cutoff]
        # Parseval's identity predicts the same RMS changes for every clock.
        n = np.arange(1, cutoff)
        a = (.25*np.sinc(n/4))*(1-n/cutoff)
        if smooth:
            a *= np.exp(-.5*(n/24)**2)
        power = .25**2+2*(a@a)
        rms = {b: sqrt(8*np.sum((a*np.sin(pi*n/b))**2)) for b in bins}
        for name, points in series.items():
            assert points.keys() == set(bins)
            for b, row in points.items():
                assert row["clock"] == times[name]
                assert abs(row["mean_power"]-power) < 1e-11
                assert abs(row["rms_step"]-rms[b]) < 1e-11
    largest = groups[grids[-1]]
    for name in rv.TIMES:
        check_gate(rv.TIMES[name], groups[grids[0]][name])
        assert abs(slope(groups[blurred][name])-1) < .002
        assert abs(slope(groups[dense][name])-slope(groups[grids[2]][name])) < .0002
    for name in ("pi", "e", "sqrt", "golden", "alpha"):
        values = [slope(groups[g][name]) for g in grids]
        assert values == sorted(values) and 1.44 < values[-1] < 1.51
        assert .47 < -slope(largest[name], field="mean_step") < .53
    for name in ("start", "seventh", "one_137", "pi_near", "draw12_near"):
        assert abs(slope(largest[name], 1024)-1) < .001
    for name in ("alpha_low", "alpha_high"):
        assert abs(slope(largest[name])-slope(largest["alpha"])) < .0001
    draws = [slope(largest[f"draw{j:02}"]) for j in range(1, 33)]
    assert 1.41 < min(draws) < 1.43 and 1.44 < np.median(draws) < 1.46
    assert 1.63 < max(draws) == draws[11] < 1.65
    assert 1.25 < slope(largest["one_137"], 32) < 1.26
    print("27   Verified fractional copies, detuning, massive waves and finite-scale slopes")


if __name__ == "__main__":
    check_copies()
    check_scales()
