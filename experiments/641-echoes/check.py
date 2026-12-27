"""Replay in endpoint displacement coordinates by extrapolated midpoint."""

import argparse
import csv
from functools import lru_cache
from itertools import product
from math import ceil, cos, hypot, pi, sin, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
FIELDS = ("mode j y8 s t8 limit score answer launch rejected "
          "outgoing1 outgoing2 returned E link").split()


def preset(m, y8, target):
    fresh = y8/800
    old = fresh-.01*target
    if m == 4:
        old = 0.
    if m == 5:
        old = fresh+(0., -.01, .01)[target+1]
    # Launch powers, normalized by the common derivative integral of a pulse.
    far = fresh if m == 1 else fresh*32/31
    z = (sqrt(32)-1)/(sqrt(32)+1)
    if m == 3:
        z = 1/z
    if m == 1 or m == 2:
        z = 1.
    gap = pi*sqrt(.5)+{6: -1/50, 7: 1/50, 8: 2/5}.get(m, 0.)
    length = pi/sqrt(8)+{9: -1/5, 10: 1/5}.get(m, 0.)
    return old, far, z, gap, length


def endpoint(z, a, b):
    # a,b are time derivatives of the incident displacements.
    c, p, left, right, _, _ = z
    dl = 2*(a-c**2*left)
    dr = 2*(b-c**2*right)
    acc = c-c**3-2*c*(left**2+right**2)
    return p, acc, dl, dr, (dl-a)**2, (dr-b)**2


def advance(initial, duration, count, launch=0., guide=2, reflection=None):
    peak = pi*sqrt(launch*2/3)/duration

    def slope(state, phase):
        wave = peak*sin(2*pi*phase) if peak else 0.
        if reflection is None:
            if guide == 1:
                return endpoint(state, wave, 0.)
            return endpoint(state, 0., wave)
        # On the echo segment the past state leads the array.
        prior = endpoint(state[:6], 0., wave)
        incident = reflection*(prior[3]-wave)
        return prior+endpoint(state[6:], 0., incident)

    def add(base, speed, dt):
        return tuple(a+dt*b for a, b in zip(base, speed))

    state = initial
    for k in range(count):
        start = slope(state, k/count)
        previous = []
        for n in (2, 4, 6, 8):
            dt = duration/(count*n)
            a, b = state, add(state, start, dt)
            for i in range(1, n):
                a, b = b, add(a, slope(b, (k+i/n)/count), 2*dt)
            end = add(a, slope(b, (k+1)/count), dt)
            out = [tuple(.5*(x+y) for x, y in zip(b, end))]
            for j, prior in enumerate(previous):
                ratio = (n/(n-2-2*j))**2
                out.append(tuple(x+(x-y)/(ratio-1) for x, y in zip(out[-1], prior)))
            previous = out
        state = out[-1]
    return state


def choose(energy, h):
    unit = 2*(h/100)**2
    if energy in (unit/4, unit):
        return 2
    if energy > unit:
        return -1
    return int(energy > unit/4)


@lru_cache(None)
def prehistory(rate, h, old, d):
    a = advance((1., 0., 0., 0., 0., 0.), h, rate, old, 1)
    return advance(a, d-h, ceil(rate*(d-h)))


@lru_cache(None)
def run(rate, h, old, far, impedance, d, length):
    assert d > length and 2*length > h+.5
    reflect = (1-impedance)/(1+impedance)
    passed = far*4*impedance/(1+impedance)**2
    lost = far*reflect**2
    assert abs(passed+lost-far) < 1e-14
    start = prehistory(rate, h, old, d)
    fresh = advance(start, h, rate, passed)
    gap = 2*length-h
    before = advance(fresh, gap, ceil(rate*gap))
    pair = advance(start+before, h, rate, passed, reflection=reflect)
    # Resolve quadratures of all three impulses against a clock starting at 0.
    a, b = sqrt(2)*d, sqrt(2)*(d+2*length)
    final = passed*reflect**2
    expected = 100*hypot(old+passed*cos(a)+final*cos(b), passed*sin(a)+final*sin(b))
    base = pi**2/(3*h)
    launch = (old+far)*base
    results = []
    for pause in (0., .125, .375):
        if pause:
            pair = advance(pair, pause, ceil(rate*pause), reflection=reflect)
        c, p, b1, b2, g1, g2 = pair[6:]
        back = pair[5]*reflect**2
        coupling = c**2*(b1**2+b2**2)
        energy = p**2/2+(1-c**2)**2/4
        score = 50*hypot(p, (1-c*c)/sqrt(2))/h
        residual = abs((old+passed)*base+back-g1-g2-energy-coupling)/launch
        results.append((dict(limit=expected, score=score, launch=launch, rejected=lost*base,
                             outgoing1=g1, outgoing2=g2, returned=back, E=energy, link=coupling),
                        choose(energy, h), residual))
    return results


def report(groups):
    print("mode j | correct, safe at ±.01 per delay | min margin, max gap to limit, "
          "max score motion from start, min/max launch, max link")
    for (mode, j), shots in groups.items():
        counts = []
        for tick in range(3):
            subset = shots[tick::3]
            correct = sum(s == a for s, a, *_ in subset)
            safe = sum(s == a and m > .01 for s, a, m, _ in subset)
            counts.append((correct, safe))
        values = [nums for _, _, _, nums in shots]
        summary = (min(m for _, _, m, _ in shots),
                   max(abs(v["score"]-v["limit"]) for v in values),
                   max(abs(v["score"]-values[i-i%3]["score"]) for i, v in enumerate(values)),
                   min(v["launch"] for v in values), max(v["launch"] for v in values),
                   max(v["link"] for v in values))
        print(mode, j, counts, " ".join(f"{e:.7g}" for e in summary))
    for j in (1, 16):
        original = groups[0, j]
        flipped = groups[3, j]
        print("j", j, "max difference under reflection sign change",
              max(abs(a[-1]["score"]-b[-1]["score"]) for a, b in zip(original, flipped)))


def main(details):
    groups = {}
    maxima = (0., 0., 0.)
    for name, modes, widths in (("tests", (0,), (1, 4, 16, 64)),
                                ("controls", range(1, 11), (1, 16))):
        cases = product(modes, widths, (34, 44, 54, 65, 76, 86, 95), (-1, 0, 1))
        with (ROOT/(name+".csv")).open(newline="") as f:
            csv_rows = csv.reader(f)
            assert next(csv_rows) == FIELDS
            for m, j, y8, target in cases:
                args = (j/512, *preset(m, y8, target))
                low, high = (run(n, *args) for n in (10, 20))
                for tick, coarse, fine in zip((0, 1, 4), low, high, strict=True):
                    key = m, j, y8, target, tick
                    raw = list(map(int, next(csv_rows)))
                    assert tuple(raw[:5]) == key
                    saved = dict(zip(FIELDS, raw, strict=True))
                    v, predicted, drift = fine
                    assert predicted == coarse[1] == saved["answer"], (key, coarse, fine, raw)
                    gap = max(abs(x-saved[k]*1e-12) for k, x in v.items())
                    change = max(abs(x-coarse[0][k]) for k, x in v.items())
                    ledger = sum(saved[k] for k in ("rejected", "outgoing1", "outgoing2", "E", "link"))
                    error = abs(ledger-saved["launch"]-saved["returned"])/saved["launch"]
                    maxima = tuple(map(max, maxima, (gap, change, max(drift, coarse[2], error))))
                    assert max(maxima) < 1e-6, (key, maxima, raw, coarse, fine)
                    margin = min(abs(v["score"]-cut) for cut in (.5, 1))
                    groups.setdefault((m, j), []).append((target, predicted, margin, v))
            assert next(csv_rows, None) is None
    assert len(groups) == 24 and all(len(g) == 63 for g in groups.values())
    if details:
        report(groups)
        print("Max deviations from driver, on refinement, relative balance", maxima)
    print("641 verified", sum(map(len, groups.values())), "readings")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
