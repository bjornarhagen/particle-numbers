"""Fractional revivals and finite-scale roughness on a prescribed ring."""
import csv
from math import e, gcd, pi, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
ALPHA = .0072973525643  # CODATA 2022, used only as an input clock reading.
OFFSET = 1/137-ALPHA
DENOMINATORS = (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 15, 16, 25, 125, 131, 133,
                135, 136, 137, 138, 139, 141, 143)
TIMES = {"start": (0, 1), "seventh": (1, 7), "one_137": (1, 137),
         "pi_near": (16, 113), "sqrt_near": (408, 985), "pi": pi-3,
         "e": e-2, "sqrt": sqrt(2)-1, "golden": (sqrt(5)-1)/2, "alpha": ALPHA}
COPY_FIELDS = ("case p q m radius samples clock mean_power peak_power count25 count50 "
               "count75 harmonic contrast fraction overlap")
SCALE_FIELDS = ("time clock cutoff smooth samples bins mean_power boxes mean_step rms_step")


def clock(time):
    return time[0]/time[1] if isinstance(time, tuple) else time


def phase(n, time, radius=0):
    """Complex phase after removing the common carrier, for integer modes n."""
    if radius:
        # Rationalize sqrt(1+(n/R)^2)-1 to avoid cancellation at large R.
        cycles = clock(time)*2*n*n/(1+np.sqrt(1+(n/radius)**2))
    elif isinstance(time, tuple):
        p, q = time
        cycles = (p*n*n % q)/q
    else:
        # Split n² into two 18-bit pieces before multiplying by a clock fraction.
        hi, lo = np.divmod(n*n, 2**18)
        cycles = hi*((time*2**18) % 1)+lo*time
    return np.exp(-2j*pi*(cycles % 1))


def synthesize(n, coeff, samples):
    assert samples > 2*n[-1]
    spectrum = np.zeros(samples, complex)
    spectrum[n] = coeff
    return np.fft.ifft(spectrum, norm="forward")


def pulse(m, time, radius=0, samples=65536):
    """Complex Gaussian packet at x=j/samples, normalized to unit mean power."""
    n = np.arange(1-8*m, 8*m, dtype=np.int64)
    a = np.exp(-.5*(n/m)**2)
    return synthesize(n, a*phase(n, time, radius)/np.linalg.norm(a), samples)


def gate(cutoff, time, smooth=False, oversample=8):
    """Quarter-turn gate. The taper approaches a step as cutoff increases."""
    n = np.arange(1-cutoff, cutoff, dtype=np.int64)
    a = .25*np.sinc(n/4)*(1-abs(n)/cutoff)
    if smooth:
        a *= np.exp(-.5*(n/24)**2)
    return synthesize(n, a*phase(n, time), oversample*cutoff)


def regions(power, threshold):
    """Connected bright intervals, counting the wrap-around edge once."""
    above = power > threshold*power.max()
    return int(np.count_nonzero(above & ~np.roll(above, 1))) or int(above.all())


def packets():
    for q in DENOMINATORS:
        yield 1, q, 256, 65536
    for p, q in ((2, 137), (3, 137), (2, 274), (7, 49), (2, 136), (2, 138)):
        yield p, q, 256, 65536
    for q in (135, 137, 139):
        for m in (128, 512, 1024, 2048):
            yield 1, q, m, 65536
    for m in (32, 128, 256, 512, 1024, 2048):
        yield 1, 137, m, 131072


def copies():
    for p, q, m, samples in packets():
        denominator = q//gcd(p, q)
        harmonic = denominator//gcd(denominator, 2)
        cases = [("ideal", (p, q), 0)]
        if p == 1 and q in (135, 137, 139):
            cases += [("earlier", p/q-OFFSET, 0), ("later", p/q+OFFSET, 0)]
        if (p, q, m, samples) == (1, 137, 256, 65536):
            cases += [("massive", (p, q), 4**j) for j in range(4, 10)]
        for tag, time, radius in cases:
            wave = pulse(m, time, radius, samples)
            power = abs(wave)**2
            contrast = abs(np.fft.rfft(power)[harmonic])/power.sum()
            if tag == "ideal":
                target, reference = wave, contrast
            counts = [regions(power, level) for level in (.25, .5, .75)]
            overlap = abs(np.mean(wave*target.conj()))**2
            yield (tag, p, q, m, radius, samples, clock(time), power.mean(), power.max(),
                   *counts, harmonic, contrast, contrast/reference, overlap)


def boxes(power, bins):
    """Count graph squares over four horizontal offsets and uniform vertical offset."""
    step = len(power)//bins
    assert len(power) == step*bins and step % 4 == 0
    spans = []
    for offset in range(0, step, step//4):
        cells = np.roll(power, offset).reshape(bins, step)
        # Each piece of the polygon includes its right endpoint.
        right = np.roll(cells[:, 0], -1)
        lo = np.minimum(cells.min(axis=1), right)
        hi = np.maximum(cells.max(axis=1), right)
        spans.append((hi-lo).sum())
    return bins*(1+np.mean(spans))


def readings(cutoff):
    yield from TIMES.items()
    if cutoff == 262144:
        yield "alpha_low", ALPHA-1.1e-12
        yield "alpha_high", ALPHA+1.1e-12
        for i, value in enumerate(np.random.default_rng(27).random(32), 1):
            yield f"draw{i:02}", value
        # Post hoc comparison for the steepest slope in the 32 draws.
        yield "draw12_near", (2, 11)


def scales():
    settings = [(2**j, False, 8) for j in (12, 14, 16, 18)]
    settings += [(65536, True, 8), (65536, False, 16)]
    for cutoff, smooth, oversample in settings:
        for label, time in readings(cutoff):
            wave = gate(cutoff, time, smooth, oversample)
            power = abs(wave)**2
            mean = power.mean()
            for j in range(5, 15):
                bins = 2**j
                if bins > cutoff:
                    break
                step = abs(wave-np.roll(wave, len(wave)//bins))
                yield (label, clock(time), cutoff, int(smooth), len(wave), bins,
                       mean, boxes(power, bins), step.mean(), np.sqrt((step**2).mean()))


def save(name, fields, rows):
    with (HERE/name).open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(fields.split())
        for row in rows:
            out.writerow([v if isinstance(v, str) else f"{v:.17g}" for v in row])


if __name__ == "__main__":
    save("copies.csv", COPY_FIELDS, copies())
    save("scales.csv", SCALE_FIELDS, scales())
