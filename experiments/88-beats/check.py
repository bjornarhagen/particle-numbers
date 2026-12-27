"""Reconstruct simultaneous crossings, shape distances, ledger tests and forecasts."""
from collections import defaultdict
import csv
from math import asin, pi
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
TUNED = (97,91,101,95,109,115,113,119)
EXTENDED = {97,91,109,115}
GRIDS = (.5,1/3,.25)


def records(name):
    with (HERE/(name+".csv")).open() as f:
        for row in csv.DictReader(f):
            yield {k:(v if k == "kind" else float(v) if v else None) for k,v in row.items()}


def arrays(name):
    with (HERE/(name+".csv")).open() as f:
        labels = f.readline().strip().split(",")
        values = np.loadtxt(f,delimiter=",")
    assert np.isfinite(values).all()
    partitions = np.flatnonzero(np.any(np.diff(values[:,:1+(name=="returns")],axis=0),axis=1))+1
    groups = {}
    for block in np.split(values,partitions):
        key = (int(block[0,0]),block[0,1]) if name == "returns" else int(block[0,0])
        assert key not in groups
        groups[key] = dict(zip(labels,block.T,strict=True))
    return groups


def synthetic():
    """Feed artificial, noiseless continuous rotations through the actual detector."""
    if not (HERE/"tails.py").exists():
        sys.path.extend(str(HERE.parent/folder) for folder in ("16-profiles","65-coupling","71-tails"))
    import beats
    for sign,offset in ((1,0),(1,1),(1,-1),(-1,0)):
        case = beats.Case("pair",.5,97,offset=offset,sign=sign)
        t = np.arange(5601)*1.2
        rates = np.array([1.,96/97])
        ideal = t[:,None]*rates
        values = np.zeros((len(t),2,3),complex)
        values[:,:,0] = np.exp(1j*(ideal*[1,sign]+[0,offset*pi/2]))
        values[:,:,1] = np.exp(1j*ideal*[1,sign])
        values[:,:,2] = 1.
        phase,stats = beats.phase(values,sign,[True,True],1.2,6720)
        assert stats[0] == 6720 and np.max(abs(phase.T-ideal/(2*pi))) < 1e-9
        series = list(beats.synchronized(case,values,t,1.2,phase,6720))
        for row in series:
            k,time,*_,distance = row
            assert abs(time-k*2*pi) < 1e-8
            assert abs(distance**2-(1-np.cos(2*pi*k/97))) < 2.1e-5
        measured = list(beats.crossings(case,1.2,phase,6720,series))
        for j,row in enumerate(measured,1):
            assert row[1:3] == (1,1) and row[11] == 97*j
            assert abs(row[3]-97*j*2*pi) < 1e-6
            assert abs(row[4]-97*j) < 1e-6
        assert measured[0][10] == 97
    values[30,1,0] = 0
    assert beats.phase(values,-1,[True,True],1.2,6720)[1][0] == 29*1.2


def settings(trials):
    want = set()
    for h in GRIDS:
        want.add(("left",h,None,24,0,1))
        for code in ((97,91) if h==.25 else (*TUNED,0,-1)):
            for k in ("right","matched"):
                want.add((k,h,code,24,0,1))
            for d in (20,24):
                want.add(("pair",h,code,d,0,1))
            if code in (97,91):
                extra = {(1,1),(0,-1)}
                if h != .25:
                    extra.add((-1,1))
                for off,sign in extra:
                    want.add(("pair",h,code,24,off,sign))
    assert len(want) == len(trials) == 107
    for index,row in enumerate(trials):
        assert row["id"] == index
        h = min(GRIDS,key=lambda g:abs(g-row["h"]))
        assert abs(row["h"]-h) < 1e-12 and abs(row["dt"]-.4*h) < 1e-12
        row["h"] = h
        kind,code = row["kind"],row["code"]
        want.remove((kind,h,code,row["distance"],row["offset"],row["sign"]))
        end = 6720 if h != .25 and (code in EXTENDED or code is None) else 960
        wr = .984*(code-1)/code if code in TUNED else {None:0.,0:.974,-1:.975}[code]
        assert end == row["end"] and abs(row["wr"]-wr)<1e-12
        assert row["wl"] == (0 if kind=="right" else .984)
        if kind in ("left","right"):
            assert row["period"] is None and row["turns"] is None
        else:
            left, right = [2*asin(.2*h*w)/(.4*h) for w in (.984,wr)]
            assert abs(2*pi/(left-right)-row["period"]) < 1e-8
            assert abs(left/(left-right)-row["turns"]) < 1e-8
            assert row["target"] == round(.984/(.984-wr))
        if kind == "matched":
            a,b = (trials[int(row[k])] for k in ("left_id","right_id"))
            assert a["h"] == b["h"] == h and a["kind"] == "left" and b["kind"] == "right"
            assert a["end"] >= end and b["end"] == end and b["code"] == code
    assert not want


def ledger(row, y):
    assert np.array_equal(y["time"],np.arange(0,row["end"]+1,24))
    left = y["ql"]+y["sinkl"]+y["transfer"]
    right = y["qr"]+y["sinkr"]-y["transfer"]
    total = y["half"]+y["work"]-y["defect"]
    error = max(abs(v-v[0]).max() for v in (left,right,total))
    assert error < 1e-7 and min(np.diff(y["work"])) >= -1e-10
    good = y["time"] <= row["limit"]+1e-9
    for side,sign in (("l",-1),("r",1)):
        if row["w"+side]:
            assert (y[side+"peak"][good] > .04).all()
            assert (sign*y[side+"center"][good] >= 10).all()
    if row["kind"] == "pair":
        assert (y["mid"][good] < .01*np.minimum(y["lpeak"],y["rpeak"])[good]).all()
    return error


def same_direction(row, y, data, sample, tick):
    # When a phase bracket ends on a saved history sample, compare the
    # reported turns directly with the two original complex center values.
    stride = round(24/sample)
    witnesses = 0
    for side,sign in (("left",1),("right",row["sign"])):
        signal = y[side[0]+"re"]+1j*y[side[0]+"im"]
        for j in (0,1):
            at = (tick+j)%stride == 0
            z = signal[(tick[at]+j)//stride]/signal[0]
            want = np.exp(2j*pi*sign*data[side+str(j)][at])
            assert (abs(z/abs(z)-want) < 1e-8).all()
            witnesses += at.sum()
    return witnesses


def turns(row, data, sample, hist):
    k = data["k"]
    assert np.array_equal(k,np.arange(1,len(k)+1))
    lo,hi = data["left0"],data["left1"]
    a,b = data["right0"],data["right1"]
    assert (lo < k).all() and (k <= hi+1e-10).all() and (b > a).all()
    assert np.max(np.maximum(hi-lo,b-a)) < .45
    alpha = (k-lo)/(hi-lo)
    tick = np.rint(data["time"]/sample-alpha).astype(int)
    assert (abs(data["time"]-(tick+alpha)*sample)<1e-7).all()
    assert (abs(k-(1-alpha)*a-alpha*b-data["beat"]) < 1e-8).all()
    base,power,dot = (data[k] for k in ("start_power","power","overlap"))
    assert base[0] > 0 and (base == base[0]).all() and (power>0).all()
    assert (abs(dot) <= np.sqrt(base*power)+1e-10).all()
    assert np.max(abs(data["distance"]**2-(1+power/base-2*dot/base))) < 1e-10
    if row["kind"] == "matched":
        u,v = [hist[row[k]] for k in ("left_id","right_id")]
        y = {"lre":u["lre"],"lim":u["lim"],"rre":v["rre"],"rim":v["rim"]}
    else:
        y = hist[row["id"]]
    return same_direction(row,y,data,sample,tick)


def event(row,data,measured):
    j = int(measured["j"])
    aim = int(row["target"])*j
    if len(data["k"]) >= aim:
        assert abs(measured["requested_miss"]-(data["beat"][aim-1]-j)) < 1e-10
        assert measured["requested_distance"] == data["distance"][aim-1]
    else:
        assert measured["requested_distance"] is None and measured["requested_miss"] is None
    if not measured["resolved"]:
        assert measured["crossings"] == 0 and np.max(data["beat"]) < j
        return
    i = int(measured["tick"])
    x = (measured["time"]/measured["sample"])-i
    assert 0 <= x <= 1 and measured["b0"] < j <= measured["b1"]
    assert abs((1-x)*measured["b0"]+x*measured["b1"]-j)<1e-8
    left = (1-x)*measured["l0"]+x*measured["l1"]
    assert abs(left-measured["left"]) < 1e-8
    assert round(left) == measured["nearest"]
    if j==1 and len(data["k"])>=int(aim*1.25):
        error = abs(data["beat"]-1)
        k = data["k"]
        error[(k<.75*aim)|(k>1.25*aim)] = np.inf
        assert measured["best"] == np.argmin(error)+1


def compare(trials,series,verbose):
    """Score the frozen rules. Keep the later isolated-drift correction separate."""
    lookup = {(r["h"],r["code"],r["distance"],r["offset"],r["sign"],r["kind"]):r
              for r in trials if r["kind"] in ("pair","matched")}

    def pick(h,n,d=24,angle=0,s=1,kind="pair"):
        return lookup[h,n,d,angle,s,kind]

    def first(r,interval=1.2):
        return series[r["id"],interval][0]

    def miss(r):
        return r["target"]*abs(first(r)["requested_miss"])

    assert all(r["limit"] == r["end"] and r["minimum"]>.05 and
               0<r["minstep"]<=r["maxstep"]<.9*pi for r in trials)
    assert sum(map(len,series.values())) == 344
    assert all(q["resolved"] == q["crossings"] == 1 for b in series.values() for q in b)
    for h,expected_count in ((.5,8),(1/3,3)):
        for d in (24,20):
            group = [pick(h,n,d) for n in TUNED]
            scores = (sum(first(r)["nearest"] == round(r["turns"]) for r in group),
                      sum(first(r)["best"] == r["target"] for r in group),
                      sum(first(r)["requested_distance"] < .10 for r in group))
            assert scores == ((expected_count,expected_count,8) if d==24 else (0,0,0))
            gaps = np.array([miss(pick(h,c,d))-miss(pick(h,p,d))
                             for p,c in zip(TUNED[::2],TUNED[1::2])])
            base = np.array([miss(pick(h,c,kind="matched"))-miss(pick(h,p,kind="matched"))
                             for p,c in zip(TUNED[::2],TUNED[1::2])])
            if d==24:
                assert ((gaps-base>0)&(gaps-base<.25)).all()
            else:
                assert (gaps[:2]<0).all() and (gaps[2:]>0).all()
            if verbose:
                print("First beat",h,2*d,scores,"raw",gaps.round(4),"adjusted",(gaps-base).round(4))
    errors = []
    for key,r in lookup.items():
        if r["h"]!=.25:
            continue
        a,b,c,d = first(pick(.5,*key[1:])),first(pick(1/3,*key[1:])),first(r),first(r,.1)
        errors.append(np.diff([[v["left"],v["requested_distance"]] for v in (a,b,c,d)],axis=0))
    maxima = np.max(np.abs(errors),axis=0)
    assert len(errors)==10 and (maxima[1]<[.25,.01]).all() and (maxima[2]<[.01,.005]).all()
    if verbose:
        print("Maximum changes in K₁ and D when refining twice, then sampling more often",maxima)
    runs = []
    for r in lookup.values():
        if r["end"]<=960:
            continue
        h,n = r["h"],r["code"]
        x = series[r["id"],1.2]
        y = series[pick(h,n,kind="matched")["id"],1.2]
        ref = np.array([x[0]["time"],1.])
        coords = lambda b: np.array([[q["time"],q["left"]] for q in b])
        measured,single = coords(x),coords(y)
        j = np.arange(2,9)[:,None]
        forecasts = (j*measured[0],j*[r["period"],r["turns"]],single[1:],
                     single[1:]+j*(measured[0]-single[0]))
        err = np.abs(measured[1:]-forecasts)/ref
        per_run = np.max(err,axis=1)
        assert per_run[0,0]<.1 and per_run[0,1]>.25
        if r["kind"]=="pair":
            assert (per_run[3,1]<.25)==(r["distance"]==24)
            runs.append(err)
    passed = np.asarray(runs)<[.1,.25]
    assert len(runs) == 28
    assert np.array_equal(passed.all(axis=2).sum(axis=0),[[28,0],[19,0],[20,12],[28,20]])
    assert np.array_equal(passed[:,0].sum(axis=(0,1)),[196,18])
    if verbose:
        print("Time and count passes over whole runs, first, nominal, isolated, drift correction")
        print(passed.all(axis=2).sum(axis=0))
        print("Maximum errors",np.max(runs,axis=(0,2)))


def details(trials,series):
    paired = [r for r in trials if r["kind"] in ("pair","matched")]
    print("kind h code separation angle sign, K₁, K₀, best, e, D, beats, max timing and count errors, last angular miss and D")
    for r in paired:
        b = series[r["id"],1.2]
        one = b[0]
        label = [r[k] for k in ("kind","h","code","distance","offset","sign")]
        label[3] *= 2
        observed = [q for q in b if q["resolved"]]
        if not observed or one["requested_miss"] is None:
            print(*label,"unresolved")
            continue
        first = one["time"]
        dt = max(abs(q["time"]/first-q["j"]) for q in observed)
        dk = max(abs(q["left"]-q["j"]*one["left"]) for q in observed)
        miss = b[-1]["requested_miss"]
        print(*label,round(one["left"],4),round(r["turns"],4),one["best"],
              round(abs(one["requested_miss"])*r["target"],4),round(one["requested_distance"],4),
              len(observed),round(dt,4),round(dk,4),round(abs(miss-round(miss)),5),
              b[-1]["requested_distance"])


def check():
    synthetic()
    trials = list(records("trials"))
    settings(trials)
    hist = arrays("history")
    stored = arrays("returns")
    assert len(hist) == 85
    maximum = max(ledger(trials[i],y) for i,y in hist.items())
    series = defaultdict(list)
    for row in records("beats"):
        series[row["id"],row["sample"]].append(row)
    expected = {(r["id"],step) for r in trials if r["kind"] in ("pair","matched")
                for step in ((1.2,.1) if r["h"] == .25 else (1.2,))}
    assert stored.keys() == series.keys() == expected
    checked = 0
    for (i,sample),data in stored.items():
        row = trials[i]
        checked += turns(row,data,sample,hist)
        beats = series[i,sample]
        assert [r["j"] for r in beats] == list(range(1,9 if row["end"]>960 else 2))
        for r in beats:
            event(row,data,r)
    compare(trials,series,"--details" in sys.argv)
    if "--details" in sys.argv:
        details(trials,series)
    print(f"88   Checked 85 launches, 22 isolated comparisons, {checked} center readings. "
          f"Largest ledger error {maximum:.3g}.")


if __name__ == "__main__":
    check()
