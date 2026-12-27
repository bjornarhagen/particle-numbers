"""Verify the phase costs, stationary predictions and independent shell fits."""
import csv
from collections import defaultdict
from math import isclose, isfinite, sqrt
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
BASE = (4.5, .0625, 256)


def read(name):
    with (HERE/name).open() as file:
        for row in csv.DictReader(file):
            r = {k: x if k == "kind" else float(x) for k, x in row.items()}
            assert all(isfinite(x) for k, x in r.items() if k != "kind")
            yield r


def check_shells(data):
    groups = defaultdict(list)
    main = data[BASE]
    for row in read("profiles.csv"):
        groups[row["width"], row["omega"]].append(row)
    assert set(groups) == {(256, .900), (256, main["fold"]["omega"]),
                           (256, main["rms_min"]["omega"]), (128, .99925),
                           (256, .99925), (384, .99925)}
    for (width, w), rows in groups.items():
        ref = next(r for r in data[4.5, .0625, width].values() if r["omega"] == w)
        assert len(rows) == 128
        dw = .002*(1-w)
        assert all(isclose(r["dw"], dw) for r in rows)
        y, a, left, x, right, v = (np.array([r[k] for r in rows]) for k in
                                   "fraction weight r_minus r r_plus twice_gradient".split())
        assert all(z[0] > 0 and np.diff(z).min() > 0 for z in (y, left, x, right))
        assert y[-1] < 1 and a.min() > 0
        for k in (0, 1, 2, 6):
            assert isclose(a@(y**k), 1/(k+1))
        shift = (right-left)/(2*dw)
        power = a@(shift*shift)
        rms = sqrt(a@(x*x))
        fit = (a@(x*shift))/(rms*sqrt(power))
        error = sqrt((a@((shift-v)**2))/power)
        assert isclose(rms, ref["rms"], rel_tol=1e-5)
        assert isclose(a@(x*x/(100+x*x)), ref["mean_standard"], rel_tol=1e-5)
        assert isclose(power/4, ref["cost_optimal"], rel_tol=.001)
        assert isclose(fit, ref["shell_cos"], abs_tol=1e-10)
        assert isclose(error, ref["shell_error"], abs_tol=1e-10)
        if ref["kind"] == "rms_min":
            middle, outer = (shift[np.argmin(abs(y-t))] for t in (.5, .9))
            assert -6.6 < middle < -6.5 and 6.3 < outer < 6.5
        # In an exponential tail d(shift)/dx should approach w/(1-w²).
        i, j = (np.argmin(abs(1-y-t)) for t in (1e-4, 1e-5))
        slope = (shift[j]-shift[i])/(x[j]-x[i])
        if w == .99925 and width == 128:
            assert -1334 < slope < -1332
        elif w == .99925 and width == 256:
            assert 626 < slope < 627
        else:
            assert isclose(slope, w/(1-w*w), rel_tol=.001)


def check():
    groups = defaultdict(dict)
    for r in read("efficiency.csv"):
        grid = (r["g"], r["h"], r["width"])
        key = r["kind"]
        if key == "scan":
            key = r["omega"]
        if key in ("compact", "diffuse"):
            q = round(r["q"])
            assert abs(q-r["q"]) < 1e-7
            key = (key, q)
        assert key not in groups[grid]
        groups[grid][key] = r
        assert 0 <= r["residual"] < 2e-12
        assert all(abs(r[k]) <= 1 for k in ("amplitude_cos", "standard", "quadratic", "shell_cos"))
        assert min(r["cost_optimal"], r["cost_quadratic"], r["cost_standard"]) > 0
        # Predict signed phase overlaps from derivatives of two scalar observables.
        for name, numerator in (("quadratic", r["rms"]*r["drms_dw"]),
                                ("standard", r["dmean_dw"]/2)):
            expected = numerator/sqrt(r["cost_optimal"]*r["cost_"+name])
            assert abs(r[name]-expected) < 1e-10
        assert isclose(r["efficiency"], r["quadratic"]**2)
        assert abs(r["shell_cos"]**2-r["efficiency"]) < (5e-5 if grid == BASE else .0003)
        assert 0 <= r["shell_error"] < (.0003 if grid == BASE else .005)

    assert set(groups) == {BASE, (4.5, .25, 256), (4.5, .125, 256), (4.5, .0625, 128),
                           (4.5, .0625, 384), (4.45, .0625, 256), (4.55, .0625, 256)}
    scan = [i/1000 for i in range(864, 991, 2)]+[i/1000 for i in range(991, 999)]+[.9987, .999, .99925]
    for grid, data in groups.items():
        expected = {"fold", "rms_min", "standard_min"}
        if grid[0] == 4.5:
            expected.add(.99925)
        if grid == BASE:
            expected.update(scan)
            expected.update({"rms_prediction", "standard_prediction", ("diffuse", 100)})
            expected.update(("compact", q) for q in (100, 134, 135, 136, 137, 138))
        assert set(data) == expected
        fold = data["fold"]
        assert abs(fold["dq_dw"]) < 1e-6 and .984 < fold["efficiency"] < .986
        assert .966 < fold["amplitude_cos"]**2 < .968
        assert abs(data["rms_min"]["quadratic"]) < 1e-8
        assert abs(data["standard_min"]["standard"]) < 1e-8
        assert data["rms_min"]["omega"] < data["standard_min"]["omega"] < fold["omega"]
    main = groups[BASE]
    for w in scan:
        assert (main[w]["dq_dw"] > 0) == (w > main["fold"]["omega"])
        assert (main[w]["quadratic"] > 0) == (w > main["rms_min"]["omega"])
        assert (main[w]["standard"] > 0) == (w > main["standard_min"]["omega"])
    for key, ratio in (("fold", .728), (.998, .908), (.99925, .958)):
        r = main[key]
        w = r["omega"]
        assert abs(r["drms_dw"]/r["rms"]*(1-w*w)/w-ratio) < .001
    for label, field, phase in (("rms", "rms", "quadratic"), ("standard", "mean_standard", "standard")):
        w = min(scan, key=lambda t: main[t][field])
        a, b, c = (main[round(w+step, 3)][field] for step in (-.002, 0, .002))
        trial = main[label+"_prediction"]
        assert isclose(trial["omega"], w+.001*(a-c)/(a+c-2*b))
        assert abs(trial["omega"]-main[label+"_min"]["omega"]) < 2e-5
        assert abs(trial[phase]) < .0015
    assert .736 < main["compact", 100]["efficiency"] < .737
    assert .999 < main["diffuse", 100]["efficiency"] < .9991
    for label, q in (key for key in main if isinstance(key, tuple)):
        assert (main[label, q]["dq_dw"] < 0) == (label == "compact")
    neighborhood = [main["compact", q]["efficiency"] for q in range(134, 139)]
    assert neighborhood[0] > neighborhood[1] < neighborhood[2] < neighborhood[3] < neighborhood[4]
    assert .0046 < main["compact", 137]["efficiency"] < .0048
    assert main[.9]["standard"]**2 > .99 and main[.9]["quadratic"] < 0
    for g, q in ((4.45, 159.51), (4.5, 135.10), (4.55, 116.15)):
        assert abs(groups[g, .0625, 256]["rms_min"]["q"]-q) < .01
    assert abs(main[.99925]["efficiency"]-groups[4.5, .0625, 384][.99925]["efficiency"]) < 2e-6
    assert groups[4.5, .0625, 128][.99925]["efficiency"] < .994
    check_shells(groups)
    print("35   Verified both phase zeros and shell fits across the compact and diffuse families")


if __name__ == "__main__":
    check()
