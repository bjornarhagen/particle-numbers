"""Audit the launches and signed totals. --replay uses a backward adjoint."""
import argparse
import csv
from math import ceil, cosh, exp, isclose, pi, sin, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
L = 8*pi
MODES = np.array([-2, -1, 0, 1, 2])
ENDS = [1., 2., 4., 6., 8., 10., 13., 18.]
NEAR1, NEAR2 = [70, 71, 73, 74], [142, 143, 145, 146]
BOTH = NEAR1+NEAR2+[72, 144]
TESTS = {"0-2": range(3), "0-36": range(37), "0-72": range(73),
         "72": [72], "144": [144], "near72": NEAR1, "near144": NEAR2,
         "70-74": range(70, 75), "142-146": range(142, 147),
         "65-69": range(65, 70), "137-141": range(137, 142),
         "centers": [72, 144], "neighbors": NEAR1+NEAR2, "both": BOTH,
         "3-36": range(3, 37), "37-72": range(37, 73)}


def table(name, source=None):
    file = HERE/(name+".csv")
    if source and not file.exists():
        file = HERE.parent/source/("masks.csv" if name == "masks" else "trials.csv")
    with file.open(newline="") as stream:
        return list(csv.DictReader(stream))


def close(row, field, ref, tol=1e-9, rel=0.):
    value = float(row[field])
    assert np.isfinite(value) and isclose(value, ref, rel_tol=rel, abs_tol=tol), (row, field, ref)


def partition(n):
    groups = {"low": range(3), "3-18": range(3, 19), "19-36": range(19, 37),
              "37-69": range(37, 70), "near72": NEAR1, "72": [72],
              "75-141": range(75, 142), "near144": NEAR2, "144": [144],
              "147+": range(147, 1+n//2)}
    assert sorted(i for v in groups.values() for i in v) == list(range(n//2+1))
    return groups


def marks():
    cumulative = [int(2*j/9+72/(27*pi)*(4*sin(pi*j/72)**2+sin(pi*j/36)**2))
                  for j in range(72)]
    x = np.diff(cumulative+[16])
    assert set(x) == {0, 1} and x.sum() == 16 and not np.dot(x, np.roll(x, 1))
    original, = [r for r in table("masks", "160-binary") if r["N"] == "72" and r["case"] == "156"]
    assert original["forward"] == "".join(map(str, x))
    return x


def velocity(bits, q, diamond, pulses):
    def at(z):
        s = (pulses*z) % 1.
        t = 2*np.minimum(s, 1-s)
        return 27*np.outer(bits, 10*t**3-15*t**4+6*t**5).ravel()-3
    if not diamond:
        return at((np.arange(q)+.5)/q)
    # Exact polynomial quadrature over half cells before joining at odd sites.
    halves = sum(w*at((np.arange(2*q)+.5+j*sqrt(.15))/(2*q))
                 for j, w in ((-1, 5/18), (0, 4/9), (1, 5/18)))
    return np.roll(halves, -1).reshape(-1, 2).mean(axis=1)


def winding(u):
    # Cross the positive imaginary ray. Move from right to left for positive winding.
    a = u.real > 0
    i = np.flatnonzero(a != np.roll(a, -1))
    j = (i+1) % len(u)
    area = (u[i].conjugate()*u[j]).imag
    return np.sum(a[i] & (area > 0))-np.sum(a[j] & (area < 0))


def clearance(u):
    v = np.roll(u, -1)
    h = v-u
    on = ((h*u.conjugate()).real < 0) & ((h*v.conjugate()).real > 0)
    area = (h[on]*u[on].conjugate()).imag
    return min(abs(u).min(), (abs(area)/abs(h[on])).min(initial=np.inf))


def outcomes(row, pair):
    for tag, u in zip("xy", pair, strict=True):
        assert np.isfinite(u).all()
        radius = clearance(u)
        close(row, "radius_"+tag, radius, 1e-5)
        if min(radius, float(row["radius_"+tag])) <= 1e-6:
            print("187 unresolved", row)
        else:
            assert int(row["winding_"+tag]) == winding(u), row


def advance(initial, diamond, track=False):
    # Evolve undamped coordinates in D and the pair of increments in C.
    n = initial.shape[-1]
    h = L/n
    last = 2*ceil(24/h) if diamond else ceil(48/h)
    d = h/2 if diamond else 24/last
    if diamond:
        amp = np.exp(np.arange(last+1)*(d/4))
        mix = 24/h-(last//2-1)
        old = np.zeros_like(initial, complex)
        old[:2 if track else len(old)] = 1
        cur = amp[1]*old+1j*d*initial
        c = 2*cosh(d/4)
    else:
        b = (4-d)/(4+d)
        omega = d*d/(1+d/4)
        inc = 1j*d*(1-d/4)*initial
        cur = inc.copy()
        cur[:2 if track else len(cur)] += 1

    if track:
        basis = np.exp(-2j*pi*np.outer(MODES, np.arange(n)+.5)/n)/n
        odd = basis*np.exp(-1j*pi*MODES/n)[:, None] if diamond else basis
        direct = np.einsum("kn,n->k", odd, cur[0]-cur[1])/(amp[1] if diamond else 1.)
        coeff = np.zeros((last, 2), complex)
        source = np.zeros((last, 2, 10, 5), complex)
        worst = 0.

    for i in range(1, last):
        if diamond:
            avg = (cur+np.roll(cur, 2*(i % 2)-1, axis=1))/2
            state = avg/amp[i]
        else:
            state = cur
        if track:
            defect = abs(cur[0]-cur[1]-cur[2:].sum(axis=0)).max()/(amp[i] if diamond else 1.)
            worst = max(worst, defect)
            x, y = state[:2]
            a = 1-x.real*x.real-x.imag*x.imag-y.real*y.real-y.imag*y.imag
            b0 = -y*x
            ma, mb = a.mean(), b0.mean()
            coeff[i] = ma, mb
            test = basis if i % 2 else odd
            z = state[2:]
            source[i, 0] = np.einsum("kn,jn->jk", test, (a-ma)*z)
            source[i, 1] = np.einsum("kn,jn->jk", test, (b0-mb)*z.conj())
            rhs = np.empty_like(state)
            rhs[2:] = a*z+b0*z.conj()
            rhs[:2] = (1-abs(state[:2])**2)*state[:2]
        else:
            rhs = (1-abs(state)**2)*state
        if diamond:
            after = c*avg-old+(d*d*amp[i])*rhs
            if i == last-1:
                final = mix*after/amp[last]+(1-mix)*old/amp[last-2]
            old, cur = cur, after
        else:
            diff = np.roll(cur, -1, axis=1)-cur
            lap = (diff-np.roll(diff, 1, axis=1))/(h*h)
            inc = b*inc+omega*(rhs+lap)
            cur = cur+inc
    if not diamond:
        final = cur
    if not track:
        return final
    for u, denom in [(cur, amp[last] if diamond else 1), (final, 1)]:
        worst = max(worst, abs(u[0]-u[1]-u[2:].sum(axis=0)).max()/denom)
    pieces = adjoint(coeff, source, direct, diamond, h, d, n)
    return final[:2], pieces, worst


def adjoint(coeff, source, direct, diamond, h, d, n):
    # Adjoint in the unscaled physical coordinates. Ten real output functionals.
    last = len(coeff)
    e = np.vstack((np.eye(5), 1j*np.eye(5)))
    if diamond:
        weight = 24/h-last//2+1
        decay = exp(-d/2)
        factor = d*d*exp(-d/4)
        average = np.cos(MODES*h/8)
        linear = (1+decay)*average
    else:
        weight = 1.
        decay = (1-d/4)/(1+d/4)
        factor = d*d/(1+d/4)
        average = 1.
        linear = 1+decay+factor*2*(np.cos(MODES*h/4)-1)/h**2
    cur = weight*e
    nxt = np.zeros_like(e)
    vectors = np.zeros((9, 2, 10, 10))
    for i in range(last-1, 0, -1):
        a, b = coeff[i]
        window = sum(i*d >= threshold for threshold in ENDS)
        vectors[window] += factor*np.einsum("...j,rj->...r", source[i], cur.conj()).real
        prior = ((linear+factor*a*average)*cur+
                 factor*b*average*np.flip(cur.conj(), axis=1)-decay*nxt)
        if i == last-2:
            prior += (1-weight)*e
        cur, nxt = prior, cur

    def unpack(v):
        return v[:5]+1j*v[5:]

    terms = {("low", "init", -1): unpack((cur.conj() @ direct).real)}
    for w in range(9):
        for channel, row in zip("AB", vectors[w], strict=True):
            for group, part in zip(partition(n), row, strict=True):
                terms[group, channel, w] = unpack(part)
    return terms


def check_terms(entries, row, groups, replayed):
    terms = {(r["band"], r["channel"], int(r["interval"])): r for r in entries}
    expected = {(g, c, w) for g in groups for c in "AB" for w in range(9)}
    assert len(terms) == len(entries) and set(terms) == expected | {("low", "init", -1)}
    assert 0 < float(row["projected_share"]) <= 1+1e-10
    assert 0 < float(row["projected_norm"])
    for key in ["low_error", "max_error"]:
        assert 0 <= float(row[key]) < 1e-5, (key, row)
    per_band = dict.fromkeys(groups, 0.)
    mass, early = 0., 0.
    for (group, _, w), part in terms.items():
        fraction = float(part["fraction"])
        assert abs(fraction)*float(row["projected_norm"]) <= float(part["norm"])+1e-10
        per_band[group] += fraction
        if w >= 0:
            mass += abs(fraction)
            if w <= 2:
                early += abs(fraction)
    total = sum(per_band.values())
    close(row, "total", total)
    assert abs(total-1) < 1e-5
    close(row, "high", total-per_band["low"])
    close(row, "absolute", mass)
    assert mass > 0
    close(row, "early", early/mass)
    for field in ["near72", "near144", "center72", "center144"]:
        close(row, field, per_band[field.removeprefix("center")])
    if replayed is not None:
        pair, vectors, error = replayed
        assert error < 1e-5, error
        outcomes(row, pair)
        difference = pair[0]-pair[1]
        full = np.sqrt(np.mean(abs(difference)**2))
        low = (np.fft.fft(difference, norm="forward")[MODES]*
               np.exp(-1j*pi*MODES/len(difference)))
        size = np.linalg.norm(low)
        assert np.linalg.norm(sum(vectors.values())-low) < 1e-5
        close(row, "projected_norm", size, 1e-5)
        close(row, "projected_share", (size/full)**2, 1e-5)
        assert set(vectors) == set(terms)
        for key, value in vectors.items():
            close(terms[key], "norm", np.linalg.norm(value), 1e-4, 1e-4)
            close(terms[key], "fraction", (value*low.conj()).real.sum()/size**2, 1e-4, 1e-4)


def count(indices, n):
    return 2*len(indices)-int(0 in indices)-int(n//2 in indices)


def compare171(row, trials, q, method, band):
    for tag, r in zip("xy", [0, 4], strict=True):
        original, = [v for v in trials if v["method"] == method and int(v["q"]) == q
                     and int(v["quarter"]) == 0 and int(v["eighth"]) == r
                     and int(v["band"]) == band]
        close(row, "winding_"+tag, int(original["winding"]))
        close(row, "radius_"+tag, float(original["radius"]), 1e-5)


def inspect(q, method, tables, trials, replay):
    n = 72*q
    is_d = method == "D"
    v = np.array([velocity(marks(), q, is_d, count) for count in (1, 2)])
    spectrum = np.fft.rfft(v)
    groups = partition(n)
    projected = []
    for key, modes in groups.items():
        row, = (r for r in tables["launch"] if r["band"] == key)
        cut = np.zeros_like(spectrum)
        cut[:, modes] = spectrum[:, modes]
        band = np.fft.irfft(cut)
        diff = band[0]-band[1]
        projected.append(diff)
        close(row, "modes", count(modes, n))
        for tag, signal in zip(["x", "y", "difference"], [*band, diff], strict=True):
            close(row, "rms_"+tag, np.sqrt(np.mean(signal**2)), 1e-11)
    assert abs(sum(projected)-(v[0]-v[1])).max() < 1e-11
    scores, = tables["balances"]
    compare171(scores, trials, q, method, 0)
    result = None
    if replay:
        print("187 replay", q, method, flush=True)
        result = advance(np.vstack((v, *projected)), is_d, True)
    check_terms(tables["contributions"], scores, groups, result)

    interventions, patched = {}, []
    for key, modes in TESTS.items():
        row, = (r for r in tables["interventions"] if r["swap"] == key)
        close(row, "modes", count(modes, n))
        modified = spectrum.copy()
        modified[:, modes] = spectrum[::-1, modes]
        swapped = np.fft.irfft(modified)
        close(row, "rms_change", np.sqrt(np.mean((v-swapped)**2)))
        close(row, "after_x", np.mean(v**2)*2-float(row["after_y"]))
        for tag, before, after in zip("xy", v, swapped, strict=True):
            close(row, "initial_"+tag, np.mean(before**2))
            close(row, "after_"+tag, np.mean(after**2))
        if not is_d and key.startswith("0-"):
            compare171(row, trials, q, method, int(key[2:]))
        interventions[key] = row
        patched.append(swapped)
    if replay:
        for i in range(0, len(patched), 2):
            pair = advance(np.vstack(patched[i:i+2]), is_d)
            for key, states in zip(list(TESTS)[i:i+2], np.split(pair, 2), strict=True):
                outcomes(interventions[key], states)

    def answer(row):
        if min(float(row["radius_"+tag]) for tag in "xy") <= 1e-6:
            return None
        return tuple(int(row["winding_"+tag]) for tag in "xy")

    coeff = abs(spectrum)/n
    original = answer(scores)
    swaps = {key: answer(r) for key, r in interventions.items()}
    for key in [scores, *interventions.values()]:
        assert all(np.isfinite(float(key["radius_"+tag])) and float(key["radius_"+tag]) >= 0 for tag in "xy")
        if answer(key) is None:
            print("187 unresolved", key)
    return {
        "carrier": max(coeff[0, 144], coeff[1, 72]) < 1e-11 and min(coeff[0, 72], coeff[1, 144]) > 1,
        "share": float(scores["projected_share"]) >= .95,
        "high": float(scores["high"]) > .5,
        "early": float(scores["early"]) > .5,
        "dominant72": abs(float(scores["center72"])) > abs(float(scores["center144"])),
        "cumulative": [swaps[k] for k in ("0-2", "0-36", "0-72")] == [(0, -1), (-1, -1), (-1, 0)],
        "72": None not in (original, swaps["72"]) and swaps["72"] != original,
        "144": original is not None and swaps["144"] == original,
        "both": swaps["both"] is not None and swaps["both"] == swaps["0-72"],
        "shift": original is not None and swaps["65-69"] == swaps["137-141"] == original,
    }


def run(replay, details):
    sizes = {"launch": 10, "balances": 1, "interventions": 16, "contributions": 181}
    data = {k: table(k) for k in sizes}
    assert all(len(data[k]) == 4*s for k, s in sizes.items())
    trials = table("trials171", "171-split")
    reports = []
    for q in (64, 128):
        for method in "CD":
            tables = {k: [r for r in rows if int(r["q"]) == q and r["method"] == method]
                      for k, rows in data.items()}
            assert all(len(tables[k]) == s for k, s in sizes.items())
            scores = inspect(q, method, tables, trials, replay)
            reports.append(scores)
            if details:
                print("187", q, method, "failed predictions", [k for k in scores if not scores[k]])
    print("187 robust predictions", [k for k in reports[0] if all(r[k] for r in reports)])
    print("187", "full adjoint replay" if replay else "tables only", "passed")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--replay", action="store_true")
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    run(args.replay, args.details)
