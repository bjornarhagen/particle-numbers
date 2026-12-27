"""Independent split-wave integration and comparison for 492."""
import argparse
from collections import Counter
import csv
from math import exp, hypot, isfinite, pi
from pathlib import Path

import numpy as np


FOLDER = Path(__file__).resolve().parent
COUNTS = (5, 6, 7, 8, 10, 12)
LEVEL = exp(-5*pi/2)
KEYS = "n l ppm j".split()
COUNTS_OUT = "high call joined".split()
HEIGHTS = "first last tstop stop gap swing".split()
MODES = "low0 low12 low16".split()
DIFFS = "space time peaks times".split()
COLUMNS = KEYS + COUNTS_OUT + HEIGHTS + MODES + DIFFS


def inputs(n):
    yield n, 0, 0
    for size in (600000, 100000, 100, 30, 10, 3, 1, 0.1):
        order = {600000: 1, 100000: 3}.get(size, n)
        v = 2*order/5
        d = size*v/1000000
        # Bounds on real and imaginary parts after removing the phase.
        real = [0, d**2, 3*v*d**2, (d*d+4*v*v)*d**2]
        imag = [d, d*v, (v*v+d*d)*d, (v*v+6*d*d)*v*d]
        limit = .241 if order == 1 else .236 if order == 3 else .054
        if any(hypot(r, i) >= limit for r, i in zip(real, imag)):
            raise ArithmeticError("derivative check failed")
        yield n, order, size
        yield n, order, -size


def splitting(group, width, rate):
    # Unnormalized spectra of Y=exp(t/4)u and its time derivative.
    phi = np.linspace(0., 2*pi, width, endpoint=False)
    base = np.array([n if n == l else 1 for n, l, p in group])
    field = []
    for (n, ell, ppm), multiple in zip(group, base):
        arg = (n//multiple)*phi + ppm*1e-6*np.sin((ell//multiple)*phi)
        field.append(np.cos(arg)+1j*np.sin(arg))
    y = np.array(field)
    yhat = np.fft.fft(y)
    index = np.arange(width)
    modes = np.outer(base, np.minimum(index, width-index))
    k = (2/5)*modes
    a = 1/(2-2**(1/3))
    outer, middle = a/rate, (1-2*a)/rate
    # Combine the two half kicks at each shared endpoint.
    stages = []
    for h, offset, kick in ((outer, outer, (outer+middle)/2),
                            (middle, outer+middle, (outer+middle)/2),
                            (outer, 1/rate, outer)):
        drift = h*np.sinc(k*h/pi)
        stages.append((np.cos(k*h), drift, -k*k*drift, offset, kick))
    momentum = -yhat + outer/2*np.fft.fft((17/16 - (y.real**2+y.imag**2))*y)
    b = np.empty((len(group), 12, rate*19+2))
    low = []
    for i in range(b.shape[-1]):
        t = i/rate
        obs = y[:, ::width//12]
        b[:, :, i] = exp(-t/2)*(obs.real**2 + obs.imag**2)
        if i == 0 or i == rate*12 or i == rate*16:
            squares = (yhat.real**2+yhat.imag**2)*(modes < 3)
            low.append(exp(-t/4)/width*np.sqrt(squares.sum(axis=1)))
        if i == b.shape[-1]-1:
            break
        for c, s, ds, offset, kick in stages:
            yhat, momentum = c*yhat + s*momentum, ds*yhat + c*momentum
            y = np.fft.ifft(yhat)
            intensity = exp(-.5*(t+offset))*(y.real**2 + y.imag**2)
            momentum += kick*np.fft.fft((17/16 - intensity)*y)
    if not np.isfinite(b).all():
        raise ArithmeticError("non-finite trajectory")
    sign_defect = 0.
    for q, (n, ell, ppm) in enumerate(group):
        if ppm < 0:
            pos = group.index((n, ell, -ppm))
            for j in range(12):
                mate = (j + (2 if ell == 3 else 6)) % 12
                sign_defect = max(sign_defect, abs(b[q, j]-b[pos, mate]).max())
    return b, list(zip(*low)), sign_defect


def profile(data, freq):
    """Find the independent vertex estimates for each crest and trough."""
    left, mid, right = data[:-2], data[1:-1], data[2:]

    def vertices(mask):
        ix = np.flatnonzero(mask)
        linear = (right[ix] - left[ix])/2
        quadratic = .5*(right[ix] + left[ix]) - mid[ix]
        delta = -linear/(2*quadratic)
        t = (ix + 1 + delta)/freq
        b = mid[ix] + .5*delta*linear
        return t[t <= 19], b[t <= 19]

    tx, peaks = vertices((mid >= left) & (mid > right))
    tn, minima = vertices((mid <= left) & (mid < right))
    if not len(peaks):
        raise ArithmeticError("did not see a return")
    first_low = next((i for i, x in enumerate(peaks) if x <= LEVEL), len(peaks))
    finished = first_low < len(peaks)
    used = first_low + int(finished)
    tx, tn = tx[:used], tn[:used]
    peaks, minima = peaks[:used], minima[:used].clip(min=0.)
    if len(tn) < used or not (np.all(tn < tx) and np.all(tx[:-1] < tn[1:])):
        raise ArithmeticError("extrema do not alternate")
    links = tuple(minima[1:first_low] > LEVEL)
    answer = (first_low + 1)//2 if finished else -1
    gap = np.min(abs(np.r_[peaks, minima[1:first_low]] - LEVEL))
    amplitude = min(np.min(peaks - minima),
                    np.min(np.r_[1., peaks[:-1]] - minima))
    summary = (first_low, answer, sum(links),
               minima[0], peaks[first_low-1] if first_low else -1.,
               tx[-1] if finished else -1., peaks[-1] if finished else -1.,
               gap, amplitude)
    return summary, links, np.r_[tx, tn], np.r_[peaks, minima]


def group_replay(group, width, records):
    small, _, m1 = splitting(group, width, 320)
    large, _, m2 = splitting(group, 2*width, 320)
    fine, low, m3 = splitting(group, 2*width, 640)
    for i, params in enumerate(group):
        for j in range(12):
            prev = [profile(s[i, j], 320) for s in (small, large)]
            summary, links, times, values = profile(fine[i, j], 640)
            spatial = abs(small[i, j, :-1] - large[i, j, :-1]).max()
            temporal = abs(large[i, j, :-1] - fine[i, j, ::2]).max()
            val_gap = time_gap = 0.
            for old, joins, t, v in prev:
                if old[:2] != summary[:2] or joins != links:
                    val_gap = time_gap = -1.
                    break
                val_gap = max(val_gap, abs(values - v).max())
                time_gap = max(time_gap, abs(times - t).max())
            records[params, j] = (*summary, *low[i], spatial, temporal, val_gap, time_gap)
    return max(m1, m2, m3)


def independent():
    cases = [case for n in COUNTS for case in inputs(n)]
    records = {}
    defects = [group_replay([x for x in cases if x[0] != x[1]], 120, records)]
    for start in range(0, 6, 2):
        group = [x for x in cases if x[0] == x[1] and x[0] in COUNTS[start:start+2]]
        defects.append(group_replay(group, 36, records))
    answers = []
    for params in cases:
        for j in range(12):
            values = records[params, j]
            fields = [*params, j, *map(int, values[:3]),
                      *(format(x, ".12g") for x in values[3:])]
            answers.append(dict(zip(COLUMNS, fields)))
    return answers, max(defects)


def load(name):
    with (FOLDER / name).open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != COLUMNS:
            raise ValueError(f"{name} schema")
        data = list(reader)
    if len(data) != 1224:
        raise ValueError(f"{name} row count")
    for r in data:
        if None in r or not all(isfinite(float(r[c])) for c in COLUMNS):
            raise ValueError(f"{name} bad number")
        if any(float(r[c]) < 0 for c in ["first", "swing", "gap", "space", "time", *MODES]):
            raise ValueError(f"{name} invalid magnitude")
        high, call, joins = [int(r[f]) for f in COUNTS_OUT]
        if not (high >= 0 and 0 <= joins <= max(0, high-1)):
            raise ValueError(f"{name} count fields")
        if call == -1:
            if float(r["stop"]) != -1 or float(r["tstop"]) != -1:
                raise ValueError(f"{name} missing answer")
        elif not (call == (high+1)//2 and 0 <= float(r["stop"]) <= LEVEL+1e-14
                  and 0 < float(r["tstop"]) <= 19):
            raise ValueError(f"{name} low peak")
        if (high and float(r["last"]) < LEVEL-1e-14) or (not high and float(r["last"]) != -1):
            raise ValueError(f"{name} high peak")
    return data


def replay(expected, written):
    if len(expected) != len(written):
        raise ValueError("replay row count")
    for i, (b, r) in enumerate(zip(expected, written), 1):
        for k in COLUMNS:
            eps = 1e-4 if k in ("times", "tstop") else 1e-6
            if k in KEYS or k in COUNTS_OUT:
                eps = 0.
            if abs(float(b[k])-float(r[k])) > eps:
                raise ValueError(f"B replay failed, row {i}, {k}={r[k]} vs {b[k]}")


def resolve(left, right):
    """Keep a wrong stop distinct from both no stop and insufficient agreement."""
    if any(left[k] != right[k] for k in KEYS):
        raise ValueError("case order")
    if any(left[k] != right[k] for k in COUNTS_OUT):
        return None
    a, b = ({k: float(row[k]) for k in COLUMNS} for row in (left, right))
    for row in (a, b):
        if not (0 <= row["peaks"] <= 1e-5 and 0 <= row["times"] <= .005
                and max(row["space"], row["time"]) <= 2e-5):
            return None
    if abs(a["tstop"]-b["tstop"]) > .005:
        return None
    for k in HEIGHTS + MODES:
        if k != "tstop" and abs(a[k]-b[k]) > 1e-5:
            return None
    guard = 10*max(1e-8, a["peaks"], b["peaks"], abs(a["first"]-b["first"]),
                   abs(a["last"]-b["last"]), abs(a["stop"]-b["stop"]))
    if min(a["swing"], b["swing"], a["gap"], b["gap"]) <= guard:
        return None
    a["positive"] = min(a["first"], b["first"]) > guard
    a["growth"] = min(r["low12"]-100*r["low0"] for r in (a, b)) > 0
    a["growth"] &= min(a["low16"], b["low16"]) > .01
    return a


def outcome(r):
    if r is None:
        return "open"
    if r["call"] < 0:
        return "no stop"
    return "correct" if r["call"] == r["n"] else "wrong"


def score(first, other, details):
    results = [resolve(a, b) for a, b in zip(first, other)]
    totals = Counter(map(outcome, results))
    resolved = [r for r in results if r is not None]
    pure = [r for r in resolved if r["l"] == 0]
    axis = [r for r in resolved if r["n"] == r["l"] and r["j"] in (0, 6)
            and 0 <= r["call"] < r["n"]]
    large = [r for r in resolved if abs(r["ppm"]) == 100]
    tiny = [r for r in resolved if abs(r["ppm"]) == .1 and r["n"] == r["call"]]
    raised = [r for r in resolved if r["l"] in (1, 3) and r["positive"]]
    forecasts = {
        "pure": len(pure) == 72 and all(outcome(r) == "correct" for r in pure),
        "early on axis": bool(axis),
        "no stop": any(r["call"] == -1 for r in large),
        "joins": any(r["joined"] > 0 for r in large),
        "growth": len({(r["n"], r["ppm"]) for r in large}) == 12
                  and all(r["growth"] for r in large),
        "first valley": bool(raised),
        "smallest ripple": {r["n"] for r in tiny} == set(COUNTS),
    }
    print(f"{len(results)} paired traces, {len(resolved)} resolved,"
          f" {totals['open']} open, {totals['correct']} correct,"
          f" {totals['wrong']} wrong, {totals['no stop']} no stop through 19.")
    print("Missed numerical forecasts:", [k for k in forecasts if not forecasts[k]])
    if details:
        print("Resolved with joins:", sum(r["joined"] > 0 for r in resolved))
        print("Resolved positive first minima:", sum(r["positive"] for r in resolved))
        print("Early calls on n-ripple axes:", len(axis))
        print("n   correct wrong no-stop open")
        for n in COUNTS:
            by_n = Counter(outcome(r) for r, raw in zip(results, first)
                           if int(raw["n"]) == n)
            print(f"{n:2}  {by_n['correct']:7} {by_n['wrong']:5}"
                  f" {by_n['no stop']:7} {by_n['open']:4}")
        print("absolute ppm   correct wrong no-stop open")
        for power in (0, 600000, 100000, 100, 30, 10, 3, 1, .1):
            sub = Counter(outcome(r) for r, raw in zip(results, first)
                          if abs(float(raw["ppm"])) == power)
            print(f"{power:12g}   {sub['correct']:7} {sub['wrong']:5}"
                  f" {sub['no stop']:7} {sub['open']:4}")
        for n in COUNTS:
            choices = [r for r in axis if r["n"] == n and r["j"] == 0]
            if choices:
                hit = max(choices, key=lambda r: r["gap"])
                print("Example", " ".join(f"{k}={hit[k]:.8g}" for k in
                      ("n", "l", "ppm", "j", "high", "call", "joined",
                       "last", "tstop", "stop", "gap", "swing", "low12", "low16")))
        for label, table in (("A", first), ("B", other)):
            print(label, "maxima", " ".join(f"{k}={max(float(r[k]) for r in table):.4g}"
                                            for k in DIFFS))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--details", action="store_true")
    parser.add_argument("--write", action="store_true", help="replace controls.csv")
    opts = parser.parse_args()
    raw = load("tests.csv")
    values, sign = independent()
    print(f"B: {len(values)} traces. Maximum sign defect {sign:.5g}. "
          f"Sign prediction {'pass' if sign <= 1e-5 else 'miss'}.")
    if opts.write:
        with (FOLDER / "controls.csv").open("w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
            writer.writeheader()
            writer.writerows(values)
    second = load("controls.csv")
    replay(values, second)
    score(raw, second, opts.details)


if __name__ == "__main__":
    main()
