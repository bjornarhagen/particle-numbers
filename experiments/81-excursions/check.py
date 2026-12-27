"""Test the new runs and apply the same net rule to the earlier directed runs."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LIMIT = np.sqrt(2)*(.9-.9**3/3)-1e-6
THRESHOLDS = ((.25,.55), (.15,.40), (.35,.65))


def read(path, name):
    with (path/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def degree(z):
    step = np.angle(np.roll(z, -1)*np.conj(z))
    n = step.sum()/(2*np.pi)
    assert abs(n-round(n)) < 1e-8
    return round(n)


def patch(r):
    z = np.array([complex(float(r[c+"r"]),float(r[c+"i"])) for c in "abcd"])
    ok = True
    for a,b in combinations(z, 2):
        p = np.clip(((a-b).conjugate()*a).real/max(abs(a-b)**2, 1e-300), 0, 1)
        if abs(a+p*(b-a)) <= 1e-8:
            ok = False
    assert ok == (int(r["ambiguous"]) == 0)
    signs = tuple(int(r[k]) for k in ("abc","acd","bcd","bda"))
    if ok:
        for s,indices in zip(signs, ((0,1,2),(0,2,3),(1,2,3),(1,3,0)), strict=True):
            assert s == degree(z[list(indices)])
        assert sum(signs[:2]) == sum(signs[2:]) == degree(z)
    return int(r["tick"]), int(r["j"]), signs, ok


def classify(dip, patches, h, dt, sign, on, off):
    starts, stops = [], []
    for tick, val in enumerate(dip):
        if len(starts) == len(stops):
            if val <= on:
                starts.append(tick)
        elif val >= off:
            stops.append(tick)
    isolated = len(stops) == len(starts) and all(
        dt*(b-a) >= .5 for a,b in zip(stops, starts[1:]))
    net = np.zeros((2, len(starts)), int)
    extra = np.zeros(2, int)
    micro = np.zeros_like(net)
    for tick, j, signs, ok in patches:
        x = (j+.375)*h-32
        found = [i for i,(a,b) in enumerate(zip(starts,stops))
                 if a <= tick <= b and -12 <= x <= 12-h]
        assert len(found) <= 1
        for side in range(2):
            tri = signs[2*side:2*side+2]
            if found:
                net[side, found[0]] += sum(tri)
                micro[side, found[0]] += sum(map(abs, tri))
            else:
                extra[side] += sum(map(abs, tri))
    return dict(n=len(starts), isolated=isolated, net=net, micro=micro, extra=extra,
                signed=bool(len(starts) and (net == sign).all()), clean=not extra.any())


def field(r, channels, new):
    h = r["h"]
    u, v = (channels[a+"r"]+1j*channels[a+"i"] for a in ("u", "v"))
    assert len(u) == len(v) == round(256/h)
    assert degree(u) == r["turns"]
    b,c = np.roll(u,-1)-u, np.roll(v,-1)-v
    # Integrate every term of the quartic polynomial over each edge.
    A, B, C = 1-abs(u)**2, -2*(u.conj()*b).real, -abs(b)**2
    pot = A*A+A*B+(B*B+2*A*C)/3+B*C/2+C*C/5
    kin = abs(v)**2+(v.conj()*c).real+abs(c)**2/3
    energy = h*np.sum(.25*pot+.5*kin+.5*abs(b/h)**2)
    assert abs(energy-r["energy"]) < 1e-10
    # Compute the current as the imaginary part of a logarithmic derivative.
    assert abs(u).min() > .7
    loc = 256/(2*np.pi)*((np.roll(u,-1)-np.roll(u,1))/(2*h*u)).imag
    errors, all_origins = [], []
    for m in (4,8,16):
        estimates = loc.reshape(m, -1).mean(axis=0)
        all_origins.append(np.max(abs(estimates-r["turns"])))
        for j, suffix in ((0, ""), (len(estimates)//2, "shift")):
            if new:
                assert abs(estimates[j]-r[f"j{m}"+suffix]) < 1e-10
            errors.append(abs(estimates[j]-r["turns"]))
    return np.array(errors), np.array(all_origins)


def load(path):
    new = path == HERE
    trials, patches, final = {}, defaultdict(list), defaultdict(dict)
    for row in read(path, "trials"):
        i = int(row["id"])
        if new or row["kind"] == "main":
            trials[i] = {k:(v if k=="kind" else float(v)) for k,v in row.items()}
    for row in read(path, "events"):
        i = int(row["id"])
        if i in trials:
            patches[i].append(patch(row))
    for row in read(path, "final"):
        i = int(row["id"])
        if i in trials:
            final[i][row["channel"]] = np.fromstring(row["values"], sep=" ")
    y = np.loadtxt(path/"history.csv", skiprows=1, delimiter=",")
    for i,r in trials.items():
        h,dt = r["h"], r["dt"]
        early, end = round(120/dt), round(640/dt)
        ticks,dip,edge,winding = y[y[:,0]==i, 1:].T
        assert np.array_equal(ticks, np.r_[0:early+1, early+round(4/dt):end+1:round(4/dt)])
        assert winding[0] == 0 and winding[-1] == r["turns"]
        assert dip[0] == 1 and np.all(edge <= dip+1e-8)
        assert abs(r["half"]+r["work"]-r["defect"]-r["half0"]) <= r["error"]+1e-8
        assert max(r["error"], r["max_charge"]) < 1e-7
        assert abs(r["half0"]-(1+.5*dt*r["gamma"])**2*r["energy0"]) < 1e-8
        p = patches[i]
        assert len(p) == len(set((a,b) for a,b,_,_ in p))
        r["resolved"] = all(item[-1] for item in p)
        if r["resolved"]:
            for side in (0,2):
                delta = np.zeros(end+1, int)
                for tick,j,signs,_ in p:
                    delta[tick] += sum(signs[side:side+2])
                assert np.array_equal(np.cumsum(delta)[ticks.astype(int)], winding)
        r["errors"], r["origins"] = field(r, final[i], new)
        sign = 1 if r["kind"]=="mirror" else -1
        r["late"] = (r["late_edge"] >= .7 and r["late_min"] > .35 and
                     np.all(winding[early:] == r["turns"]) and all(a <= early for a, *_ in p))
        tests = [classify(dip[:early+1], p, h, dt, sign, *pair) for pair in THRESHOLDS]
        r.update(tests[0])
        r["alts"] = tuple(x["n"] for x in tests[1:])
        r["passed"] = (r["late"] and r["resolved"] and r["turns"] == sign*r["n"] and
                       all(t["isolated"] and t["n"] == r["n"] and t["signed"] and t["clean"]
                           for t in tests))
    return list(trials.values())


def check():
    new, old = load(HERE), load(HERE.parent/"72-slips")
    assert len(new) == 36 and len(old) == 48
    for k in ("main", "narrow", "wide", "cubic", "lower", "higher", "mirror", "symmetric"):
        group = [r for r in new if r["kind"]==k]
        strengths = ((4.3,4.5,4.7,4.9,5.1,5.3) if k=="main" else
                     (4.5,) if k in ("mirror","symmetric") else (4.5,5.1))
        assert len(group) == 2*len(strengths)
        assert {(r["strength"],r["h"]) for r in group} == {(a,h) for a in strengths for h in (.125,.0625)}
        for r in group:
            assert r["dt"] == .4*r["h"] and r["gamma"] == {"lower":.14,"higher":.18}.get(k,.16)
            ref = next(s for s in new if s["kind"]=="main" and s["h"]==r["h"] and s["strength"]==r["strength"])
            # Reflect the continuum shape as in 72. Sampling it on the
            # shifted grid changes its initial energy slightly.
            tolerance = 4e-11 if k == "mirror" else 1e-13
            assert abs(r["energy0"]/ref["energy0"]-1) < tolerance
    if "--details" in sys.argv:
        for name, data in (("new",new),("old",old)):
            print(name, "id h damping A kind dips alternates net microscopic extra turns energy pass")
            for r in data:
                print(int(r["id"]),r["h"],r["gamma"],r["strength"],r["kind"],r["n"],r["alts"],
                      *[r[k][0].tolist() for k in ("net","micro","extra")],
                      int(r["turns"]),round(r["energy"],5),r["passed"])
            print("Maximum probe errors",np.max([r["errors"] for r in data],axis=0))
            print("All origins",np.max([r["origins"] for r in data],axis=0))
            print("Passed by count",Counter(r["n"] for r in data if r["passed"]))
    directed = [r for r in new if r["kind"] not in ("mirror","symmetric")]
    assert all(r["n"] == 3 and r["passed"] for r in directed)
    assert all(np.array_equal(r["micro"][0],r["micro"][1]) for r in new)
    assert all(list(r["micro"][0]) == [3,3,1] for r in new if r["kind"]=="main")
    assert all((r["turns"] == 0 if r["kind"]=="symmetric" else r["passed"]) for r in new)
    assert all(r["energy"] < LIMIT and max(r["origins"]) < .00005 for r in new)
    assert sum(r["n"] > 0 for r in old) == 40 and sum(r["passed"] for r in old) == 22
    assert {r["n"] for r in old if r["passed"]} == {1,2,3,4,5}
    assert all(max(r["origins"]) < .00087 for r in old)
    print("81   Verified 36 launches and 48 earlier controls. All 32 directed launches retained −3.")


if __name__ == "__main__":
    check()
