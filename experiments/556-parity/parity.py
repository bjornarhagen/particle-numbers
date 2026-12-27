"""Calibrate one detector intensity on two pulses and test unseen strengths."""

import csv
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT/"source551.py"
if not SOURCE.exists():
    SOURCE = ROOT.parent/"551-packets"/"packets.py"
SPEC = spec_from_file_location("source551", SOURCE)
packet = module_from_spec(SPEC)
SPEC.loader.exec_module(packet)
SIGNS = (-1, 1)
COLS = ("mode den a sigma rho site orientation threshold intensity "
        "margin answer field power").split()


def launch(x, den, mode, offset, signal, reference):
    y = packet.launch(x, -1, den)
    a, da = packet.bump(x+9-offset/4)
    b, db = packet.bump(x-9)
    assert not np.any(a*b)
    if mode == 1:
        reference = 0
    y[0] = np.exp(.7j*(signal*a+reference*b))
    direction = -1 if mode == 2 else 1
    y[2] = .7j*(-signal*da+direction*reference*db)*y[0]
    return y


def simulate(level):
    method = packet.Simulation(level)
    boundary = np.abs(method.x) >= 40
    energy = edge = sign_error = 0.
    results = {}
    for mode in range(4):
        g = 0 if mode == 3 else 2
        for den in (16, 32, 64):
            for offset in ((-4, -1, 0, 1, 4) if mode == 0 else (0,)):
                group = {}
                for s in SIGNS:
                    for r in SIGNS:
                        y = launch(method.x, den, mode, offset, s, r)
                        init = method.energy(y, g)
                        for length in (10, 6, 2, 2):
                            method.evolve(y, g, length)
                            energy = max(energy, abs(method.energy(y, g)/init-1))
                            far = y[:, boundary]
                            far[0] -= 1
                            edge = max(edge, np.max(np.abs(far)))
                        group[s, r] = y
                        results[mode, den, offset, s, r] = den*y[1, ::method.stride][:369].copy()
                for r in SIGNS:
                    mirrored = group[-1, -r].copy()
                    mirrored[::2] = np.conj(mirrored[::2])
                    sign_error = max(sign_error, np.max(np.abs(mirrored-group[1, r])))
        print("grid", method.size, "finished mode", mode, "energy", energy,
              "edge", edge, "sign error", sign_error, flush=True)
    assert energy < 1e-5 and edge < 1e-7 and sign_error < 1e-8
    return results


def analyze(data):
    pos = np.abs(data[0, 16, 0, 1, 1])**2
    neg = np.abs(data[0, 16, 0, 1, -1])**2
    site = int(np.argmax(np.abs(pos-neg)))
    orientation = 1 if pos[site] > neg[site] else -1
    threshold = (pos[site]+neg[site])/2
    classified = {}
    for key, wave in data.items():
        mode, den, offset, s, r = key
        other = data[mode, den, offset, s, -r]
        intensity = abs(wave[site])**2
        difference = orientation*(intensity-threshold)
        answer = -1 if difference < 0 else 1
        field = np.sqrt(np.sum(np.abs(wave-other)**2)/8)
        power = np.sqrt(np.sum((np.abs(wave)**2-np.abs(other)**2)**2)/8)
        if mode in (1, 3):
            assert max(field, power) < 1e-8
        classified[key] = (site, orientation, threshold, intensity,
                           difference*s*r, answer, field, power)
    return classified


def assess(data):
    main = [(k, v) for k, v in data.items() if k[0] == 0]
    print("calibration", data[0, 16, 0, 1, 1][:3])
    for a in (-4, -1, 0, 1, 4):
        group = [v[4] for k, v in main if k[2] == a]
        print("offset", a, "positive margins", sum(x > 0 for x in group),
              "minimum", min(group))
    large, small = [data[0, n, 0, 1, 1] for n in (32, 64)]
    print("ratios", 2*large[6]/small[6], 4*large[7]/small[7],
          "co-moving/main", data[2, 64, 0, 1, 1][7]/small[7])


if __name__ == "__main__":
    low = analyze(simulate(1))
    high = analyze(simulate(2))
    change = max(abs(x-y) for key in high for x, y in zip(high[key], low[key]))
    print("maximum change", change)
    assert change < 1e-5
    assess(high)
    for name, modes in (("tests.csv", [0]), ("controls.csv", [1, 2, 3])):
        rows = []
        for key, values in high.items():
            if key[0] in modes:
                rows.append((*key, *(v if j in (0, 1, 5) else round(1e7*v)
                                      for j, v in enumerate(values))))
        with (ROOT/name).open("w", newline="") as handle:
            out = csv.writer(handle, lineterminator="\n")
            out.writerow(COLS)
            out.writerows(rows)
        print(name, len(rows))
