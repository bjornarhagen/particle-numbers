"""Check launch profiles, cumulative currents, controls and threshold outcomes."""
import csv
from itertools import product
from math import asin, pi
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
if not (HERE/"profiles.py").is_file():
    sys.path.insert(0, str(HERE.parent/"16-profiles"))
import profiles

MAIN, FINE, WIDE = (.5, .2, 48, 80), (1/3, 2/15, 48, 80), (.5, .2, 72, 104)
PAIRS = ((24,.984,.978,1), (24,.984,.978,-1), (24,.984,.979,0),
         (20,.984,.978,0), (28,.984,.978,0))


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def tables():
    starts = read(HERE/"starts.csv")
    with (HERE/"history.csv").open() as f:
        fields = next(csv.reader(f))
        data = np.loadtxt(f, delimiter=",")
    assert np.isfinite(data).all() and len(starts) == 29
    assert set(data[:,0]) == set(range(len(starts)))
    trials = {}
    for i, start in enumerate(starts):
        assert i == int(start["id"])
        old = start.pop("source")
        assert old in ("old","new")
        s = {k: float(v) for k,v in start.items()}
        assert all(np.isfinite(x) for x in s.values())
        grid = tuple(s[k] for k in ("h","dt","radius","width"))
        case = tuple(s[k] for k in ("distance","wl","wr","offset"))
        key = (old, grid, case)
        assert key not in trials
        y = dict(zip(fields, data[data[:,0]==i].T, strict=True))
        for side in "lr":
            rate = 2*asin(grid[1]*s["w"+side]/2)/grid[1]
            assert abs(rate-s["omega_"+side]) < 1e-12
        stop = 2*pi/(s["omega_l"]-s["omega_r"]) if old=="old" else 1300
        assert np.array_equal(y["time"], np.arange(0, int(stop)+1, 4))
        trials[key] = s,y
    singles = {(d,w,0,0) for d,w,_,_ in PAIRS} | {(d,0,w,0) for d,_,w,_ in PAIRS}
    expected = {("new",g,c) for g,c in product((MAIN,FINE), singles | set(PAIRS))}
    expected.update(("old",g,(24,.984,.978,0)) for g in (MAIN,FINE,WIDE))
    expected.update({("old",MAIN,(24,.984,.978,2)), ("old",MAIN,(24,.984,.980,0))})
    assert trials.keys() == expected
    return trials


def older(trials):
    """Recompute the sign averages from 65 without using the new driver's loader."""
    def prior(kind):
        local = HERE/(kind+"65.csv")
        return local if local.exists() else HERE.parent/"65-coupling"/(kind+".csv")

    starts = read(prior("starts"))
    with prior("history").open() as f:
        names = next(csv.reader(f))
        data = np.loadtxt(f, delimiter=",").reshape(len(starts),1001,-1)
    for (source, grid, case), (_,y) in trials.items():
        if source != "old":
            continue
        _, left, right, offset = case
        groups = []
        for a, b, o in ((left,right,offset/2),(left,0,0),(0,right,0)):
            indices = [int(r["id"]) for r in starts if tuple(float(r[k]) for k in
                       "h dt radius width wl wr offset".split()) == (*grid,a,b,o)]
            assert len(indices) == (4 if a and b else 2)
            cut = data[indices, :len(y["time"])]
            groups.append(dict(zip(names, cut.transpose(2,0,1), strict=True)))
        pair, first, second = groups
        for k in "time ql qr sinkl sinkr transfer work defect flux energy half".split():
            assert np.max(abs(pair[k].mean(axis=0)-y[k])) < 1e-9
        for k, column in (("transfer","single_q"), ("flux","single_e")):
            assert np.max(abs(first[k].mean(axis=0)+second[k].mean(axis=0)-y[column])) < 1e-9
        for k in ("lpeak","rpeak","rcenter","mid","lcenter"):
            fun = np.max if k in ("mid","lcenter") else np.min
            assert np.max(abs(fun(pair[k], axis=0)-y[k])) < 1e-9


def ledger(y):
    ql = y["ql"]-y["ql"][0]+y["sinkl"]+y["transfer"]
    qr = y["qr"]-y["qr"][0]+y["sinkr"]-y["transfer"]
    balance = y["half"]+y["work"]-y["defect"]-y["half"][0]
    assert np.all(np.diff(y["work"]) >= 0)
    error = np.max(np.abs([ql,qr,ql+qr,balance]))
    drift = np.max(abs(y["energy"]+y["work"]-y["energy"][0]))/y["energy"][0]
    assert error < 1e-6
    return error, drift


def check_single(trials, grid, case, y):
    dist, wl, wr, _ = case
    _, a = trials["new",grid,(dist,wl,0,0)]
    _, b = trials["new",grid,(dist,0,wr,0)]
    for k, col in (("transfer","single_q"), ("flux","single_e")):
        assert np.max(abs(y[col]-a[k]-b[k])) < 1e-10
    assert max(abs(y["ql"][0]/a["ql"][0]-1),abs(y["qr"][0]/b["qr"][0]-1)) < .02


def forecast(s, y, solved):
    """Evaluate both bond currents on actual complex tails, then sum ticks directly."""
    h, dt = s["h"], s["dt"]
    rho = np.arange(h/2, s["radius"], h)
    z = np.array([-h/2,h/2])[:,None]
    field = np.zeros((3,2,len(rho)), complex)
    for side, orientation in (("l",-1),("r",1)):
        r, _, v, _ = solved[s["w"+side]]
        shape = np.interp(np.sqrt(rho**2+(z-orientation*s["distance"])**2), r, v)
        # Set the relative phase to a quarter turn to extract the signed coefficients.
        phase = s["omega_"+side]*np.array([-dt,0.,dt]) + (pi/2 if side=="l" else 0)
        field += np.exp(1j*phase)[:,None,None]*shape
    left, right = field[1]
    change = (field[2]-field[0]).sum(axis=0)
    measure = 2*pi*rho
    charge = np.sum(measure*(left*right.conj()).imag)
    energy = np.sum(measure*((left-right)*change.conj()).real)/(4*dt)
    assert abs(charge-s["amplitude_q"]) < 1e-13 and abs(energy-s["amplitude_e"]) < 1e-13
    ticks = np.rint(y["time"]/dt).astype(int)
    times = np.arange(ticks[-1])*dt
    oscillation = np.sin((s["omega_l"]-s["omega_r"])*times-s["offset"]*pi/2)
    for value, k in ((charge,"predicted_q"), (energy,"predicted_e")):
        expected = np.r_[0., np.cumsum(dt*value*oscillation)][ticks]
        assert np.max(abs(y[k]-expected)) < 1e-10


def score(s,y,measure,details):
    field = "transfer" if measure == "q" else "flux"
    period = 2*pi/(s["omega_l"]-s["omega_r"])
    time = y["time"][y["time"] <= period]
    expected = y["predicted_"+measure][:len(time)]
    actual = (y[field]-y["single_"+measure])[:len(time)]
    mask = time <= period*(.5 if abs(s["offset"])==1 else .75)
    i, j = np.argmax(abs(expected[mask])), np.argmax(abs(actual[mask]))
    ratio = actual[j]/expected[i]
    errors = []
    for prediction, reading in ((expected, actual), (np.diff(expected)/4, np.diff(actual)/4)):
        residual = np.linalg.norm(reading-prediction)
        assert residual < np.linalg.norm(reading)
        if abs(s["offset"]) == 1:
            assert residual < np.linalg.norm(reading+prediction)
        errors.append(residual/np.linalg.norm(prediction))
    timing = abs(time[i]-time[j])/period
    passed = abs(1-ratio) <= .2 and timing <= .1 and max(errors) <= .25
    if details:
        print(int(s["id"]),measure,"peak predicted, actual", expected[i],actual[j],"times",
              int(time[i]),int(time[j]),"relative errors cumulative, rate",*errors,"pass",passed)
    assert 0 < ratio < 1
    return bool(passed)


def challenge(s,y,details):
    """Post hoc checks of the return and how much the two observables differ."""
    q = y["transfer"]-y["single_q"]
    e = y["flux"]-y["single_e"]
    p = y["predicted_q"]
    first = y["time"]*(s["omega_l"]-s["omega_r"]) <= 2*pi
    proportional = (s["amplitude_e"]/s["amplitude_q"])*q
    error = np.linalg.norm((e-proportional)[first])/np.linalg.norm(e[first])
    assert error < .0011
    if details:
        print("Energy deviation from scaled measured charge flux", error,
              "last sample in period", y["time"][first][-1], q[first][-1], p[first][-1],
              "full-record rate error", np.linalg.norm(np.diff(q-p))/np.linalg.norm(np.diff(p)))


def main(details):
    trials = tables()
    older(trials)
    solved = {w: profiles.at_frequency(w,h=.0625,width=128) for w in (.978,.979,.980,.984)}
    errors, results = [], {}
    for (source,grid,case), (s,y) in trials.items():
        errors.append(ledger(y))
        if not s["wl"] or not s["wr"]:
            assert all(not y[k].any() for k in ("single_q","single_e","predicted_q","predicted_e"))
            continue
        assert np.minimum(-y["lcenter"],y["rcenter"]).min() >= 12
        peak = np.minimum(y["lpeak"],y["rpeak"])
        assert np.min(peak) >= .03 and np.all(y["mid"] < .25*peak)
        if source == "new":
            check_single(trials, grid, case, y)
            challenge(s,y,details)
        forecast(s,y,solved)
        verdict = [score(s,y,k,details) for k in ("q","e")]
        assert verdict == [case[0] != 20]*2
        if source == "new":
            results[grid,case] = all(verdict)
    if details:
        print("Largest ledger error and maximum relative energy drift with work", *np.max(errors,axis=0))
    robust = sum(all(results[g,c] for g in (MAIN,FINE)) for c in PAIRS)
    print(f"71   Recomputed five old comparisons and 24 new histories. "
          f"{robust}/5 new settings passed on both grids.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable validation")
    main("--details" in sys.argv)
