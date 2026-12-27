"""Recheck charge and energy balances, isolate each signed response and test timing."""
import csv
from itertools import product
from math import asin, pi
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
TIMES = np.arange(0, 4001, 4)
GRIDS = ((.5, .2, 48, 80), (.5, .2, 72, 104), (1/3, 2/15, 48, 80))
PAIRS = ((0, .978, 0), (0, .978, 1), (0, .980, 0), (1, .978, 0), (2, .978, 0))
RATE = {.984: .014658050758829, .978: .021979733429441, .980: .019760757618132}
SIGNS = (-1, 1)


def load():
    with (HERE/"starts.csv").open() as f:
        starts = list(csv.DictReader(f))
    assert len(starts) == 34
    with (HERE/"history.csv").open() as f:
        fields = next(csv.reader(f))
        records = np.loadtxt(f, delimiter=",")
    assert records.shape == (34*len(TIMES), 21) and np.isfinite(records).all()
    data = {}
    errors = []
    for i, row in enumerate(starts):
        r = {k: float(v) for k,v in row.items()}
        assert i == r["id"]
        h, dt, radius, width = (r[k] for k in ("h","dt","radius","width"))
        g = GRIDS.index((h, dt, radius, width))
        key = (g, *(r[k] for k in ("wl","wr","offset","sl","sr")))
        assert key not in data
        for s in "lr":
            assert abs(r["carrier_"+s]-2*asin(dt*r["w"+s]/2)/dt) < 1e-12
        block = records[i*len(TIMES):(i+1)*len(TIMES)]
        y = data[key] = dict(zip(fields, block.T, strict=True))
        assert all(y["id"] == i) and np.array_equal(y["time"], TIMES)
        for field in "ql qr energy half".split():
            assert abs(y[field][0]-r[field]) < 1e-9
        for field in "transfer defect work flux sinkl sinkr".split():
            assert y[field][0] == 0
        assert np.all(np.diff(y["work"]) >= 0)
        er_l = y["ql"]-r["ql"]+y["sinkl"]+y["transfer"]
        er_r = y["qr"]-r["qr"]+y["sinkr"]-y["transfer"]
        er_e = y["half"]-r["half"]+y["work"]-y["defect"]
        maximum = np.max(np.abs([er_l, er_r, er_l+er_r, er_e]))
        assert maximum < 1e-6
        drift = np.max(abs(y["energy"]+y["work"]-r["energy"]))/r["energy"]
        errors.append((maximum, drift))
        for side, sign in zip("lr", (-1, 1)):
            z = sign*y[side+"center"]
            assert np.all((z>0) & (z<width-24))
            assert np.min(y[side+"width"]) > 0 and np.min(y[side+"peak"]) > 0
    return data, np.max(errors, axis=0)


def distinct(y):
    checks = {
        "position": np.minimum(-y["lcenter"], y["rcenter"]) >= 12,
        "power": np.minimum(y["lpeak"], y["rpeak"]) >= .03,
        "midplane": y["mid"] < .25*np.minimum(y["lpeak"], y["rpeak"])
    }
    broken = {k: TIMES[~v][0] for k,v in checks.items() if not v.all()}
    return min((t,k) for k,t in broken.items()) if broken else (4004, "ok")


def rms(x):
    return np.sqrt(np.mean(x**2))


def phase_fit(y, t, rate, carrier_diff):
    design = np.array([np.ones_like(t), (t-t.mean())/800,
                       np.cos(rate*t), np.sin(rate*t),
                       np.cos(carrier_diff*t), np.sin(carrier_diff*t)]).T
    coefs = np.linalg.lstsq(design, y, rcond=None)[0]
    return complex(coefs[2], -coefs[3]), rms(y-design@coefs)/rms(y)


def drift(y, isolated, w, carrier_diff, details):
    rate = RATE[w]
    if rate*1600 < 6*pi:
        return None
    changes, resolved = [], True
    for start in (800, 2400):
        take = (TIMES >= start) & (TIMES < start+1600)
        pair, err = phase_fit(y[take], TIMES[take], rate, carrier_diff)
        reference, err0 = phase_fit(isolated[take], TIMES[take], rate, carrier_diff)
        if details:
            print(start, "pair residual, isolated residual, amplitude ratio",
                  err, err0, abs(pair/reference))
        if max(err, err0) >= .30 or abs(pair) < .5*abs(reference):
            resolved = False
        changes.append(pair/reference)
    return np.angle(changes[1]/changes[0])/(2*pi) if resolved else None


def analyze(data, group, details):
    g, wr, off = group
    pairs = {(a,b): data[g,.984,wr,off,a,b] for a,b in product(SIGNS, repeat=2)}
    left = {a: data[g,.984,0,0,a,0] for a in SIGNS}
    right = {b: data[g,0,wr,0,0,b] for b in SIGNS}
    stop, reason = min(map(distinct, pairs.values()))
    allowed = TIMES < stop
    assert allowed[0]
    start_err = max(abs(y[k][0]/solo[k][0]-1) for (a,b), y in pairs.items()
                    for k, solo in (("ql", left[a]), ("qr", right[b])))
    assert start_err <= .02
    threshold = .01*min(np.mean([y[k][0] for y in pairs.values()]) for k in ("ql","qr"))

    def excess(field):
        return np.array([y[field]-left[a][field]-right[b][field] for (a,b),y in pairs.items()])

    q, energy = excess("transfer"), excess("flux")
    net = q.mean(axis=0)
    passed = np.flatnonzero(allowed & (abs(net) >= threshold))
    peak = np.argmax(abs(net[allowed]))
    direction = int(np.sign(net[passed[0]])) if passed.size else 0
    if details:
        print("Grid, right w, offset", group, "charge mismatch", start_err)
        print("Distinct through", TIMES[allowed][-1], "first failure", reason, "by signs",
              [distinct(y) for y in pairs.values()])
        print("Charge threshold, peak mean, time, mean energy transfer there",
              threshold, net[peak], TIMES[peak], energy[:, peak].mean())
        if passed.size:
            i = passed[0]
            print("Passage", TIMES[i], "Q by signs", q[:, i], "E by signs", energy[:, i])
        print("Free slip period", 2*pi/abs(3*RATE[.984]-2*RATE[wr]))
    if stop <= 4000:
        return direction, None
    dt = GRIDS[g][1]
    beat = 2*(asin(dt*.984/2)-asin(dt*wr/2))/dt
    if details:
        early = np.argmax(abs(net[TIMES < 2*pi/beat]))
        print("First carrier half period, observed extremum in first full period",
              pi/beat, TIMES[early], net[early])
        print("Excess transfer by signs at peak, final mean", q[:, peak], net[-1])
    late = (TIMES >= 800) & (TIMES < 4000)
    independent = True
    phases = []
    for side, single, w in (("l", left, .984), ("r", right, wr)):
        for field in ("width", "q12"):
            name = side+field
            y = np.array([[pairs[a,b][name] for b in SIGNS] for a in SIGNS])
            if side == "r":
                y = y.swapaxes(0,1)
            direct, adjacent = (np.diff(y.mean(axis=j), axis=0)[0]/2 for j in (1,0))
            mixed = (y[0,0]+y[1,1]-y[0,1]-y[1,0])/4
            iso = (single[1][name]-single[-1][name])/2
            errors = [rms(f[late])/rms(iso[late]) for f in (direct-iso, adjacent, mixed)]
            if field == "width":
                independent &= max(errors) <= .25
                phases.append(drift(direct, iso, w, beat, details))
                if details:
                    print("RMS width response in isolation, own and neighboring pushes",
                          rms(iso[late]), rms(direct[late]), rms(adjacent[late]))
            if details:
                print(name, "direct error, neighbor, mixed relative to isolated", *errors)
    if details:
        print("Relative phase changes, turns", *phases)
    assert phases == [None, None]
    return direction, bool(independent)


def main(details):
    data, errors = load()
    results = {key: analyze(data, key, details) for key in PAIRS}
    assert set(results.values()) == {(0, False)}
    primary = [results[g, .978, 0] for g in range(3)]
    directions, verdicts = zip(*primary)
    transport = len(set(directions)) == 1 and 0 not in directions
    separate = "unresolved" if None in verdicts else str(all(verdicts))
    if details:
        print("Peak ledger error, peak centered energy drift with work", *errors)
    print(f"65   All 34 histories. Robust net transfer {transport}. Independent widths {separate}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O to enable validation")
    main("--details" in sys.argv)
