"""Validate event times, both signed detectors, selected raw loops and energy accounting."""
from collections import defaultdict
import csv
from itertools import groupby
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open() as f:
        for r in csv.DictReader(f):
            yield {k: x if k in ("grid","state","name") else float(x) if x else None
                   for k,x in r.items()}


def close(x, y):
    assert math.isclose(x, y, rel_tol=2e-10, abs_tol=2e-10), (x,y)


def energy(r, side):
    return sum(r[k+side] for k in "kgu")


def measurements(trial, rows, cores, contours):
    h, dt = trial["h"], trial["dt"]
    case = trial["case"]
    assert 2*dt == h and trial["L"] > 16 + 2*trial["end"] + 3*h
    assert [r["t"] for r in rows] == [i*dt for i in range(1+int(trial["end"]/dt))]
    for i,r in enumerate(rows):
        assert r["case"] == case
        for v in r.values():
            if isinstance(v,float):
                assert math.isfinite(v)
        candidates = cores.pop((case,r["t"]), [])
        assert [p["index"] for p in candidates] == list(range(int(max(r["n0"],r["n1"]))))
        assert len([p for p in candidates if p["s0"]]) == r["n0"]
        assert len([p for p in candidates if p["s1"]]) == r["n1"]
        assert r["lower"] >= 0
        if i:
            assert 0 <= r["slab"] <= min(r["lower"],rows[i-1]["lower"])+1e-12
        else:
            assert r["slab"] is None
        sample = r["t"] in (0,6,8,12,trial["end"])
        for k,radius in (("outer",16-h/2),("one",1.),("half",.5)):
            low, jump = r["low_"+k], r["jump_"+k]
            assert (r[k] is not None) == (low>=.01 and jump<.85*math.pi)
            if sample and (i==0 or k!="outer"):
                contours[case,r["t"],k] = 0,0,radius,h,r[k],low,jump
        assert r["lower"] <= r["low_outer"]+1e-12
        for a in candidates:
            if a["x"] is None:
                continue
            close(a["x"], (a["x0"]+a["x1"])/2)
            close(a["y"], (a["y0"]+a["y1"])/2)
            assert math.hypot(a["x0"]-a["x1"],a["y0"]-a["y1"]) <= h/2
            assert a["s0"] == a["s1"] and abs(a["s0"]) == 1
            others = [max(abs(a["x"]-b["x"]),abs(a["y"]-b["y"])) for b in candidates if a is not b]
            radius = min(.75,16-h/2-max(abs(a["x"]),abs(a["y"])),min(others,default=math.inf)/3)
            if radius < 2*h:
                assert a["radius"] is a["local"] is None
                continue
            close(a["radius"],radius)
            assert (a["local"] is not None) == (a["low"]>=.01 and a["jump"]<.85*math.pi)
            if sample:
                contours[case,r["t"],"core"+str(int(a["index"]))] = (
                    a["x"],a["y"],radius,h,a["local"],a["low"],a["jump"])
        state = "unresolved"
        if not candidates and not r["ambiguous"] and r["lower"]>.03 and r["outer"]==0:
            state = "clear"
        if candidates and not r["ambiguous"] and all(
                p["local"] is not None and p["local"]==p["s0"]==p["s1"] for p in candidates):
            signs = sorted(p["local"] for p in candidates)
            if sum(signs) == r["outer"]:
                state = "pair" if signs == [trial["second"],1] else "other"
        assert state == r["state"]
        if state == "pair":
            a,b = candidates
            x,y = a["x"]-b["x"], a["y"]-b["y"]
            close(r["gap"],math.hypot(x,y))
            close(r["far"],max(math.hypot(p["x"],p["y"]) for p in candidates))
            theta = math.degrees(math.atan2(y,x))-trial["degrees"]
            assert abs(r["axis"]-abs((theta+90)%180-90)) < 2e-6
        else:
            assert r["gap"] is r["far"] is r["axis"] is None
    for side in ("4","16"):
        balance = 0
        work = 0
        for i,r in enumerate(rows):
            if i:
                work += dt*(r["p"+side]+rows[i-1]["p"+side])/2
            close(work,r["w"+side])
            assert min(r[k+side] for k in "kgu") >= 0
            balance = max(balance,abs(energy(r,side)-energy(rows[0],side)+work))
        close(balance,trial["balance"+side])
        assert balance <= .0061*energy(rows[0],"16")


def loops(contours):
    """Check the saved winding sums independently by positive-axis crossings."""
    for key,group in groupby(read("loops"),lambda q:(q["case"],q["t"],q["name"])):
        x,y,r,h,charge,low,jump = contours.pop(key)
        points = list(group)
        total = 0
        distance = math.inf
        peak = 0
        perimeter = 0
        for j,q in enumerate(points):
            p = points[j-1]
            assert q["index"]==j
            close(max(abs(q["x"]-x),abs(q["y"]-y)),r)
            dx,dy = q["x"]-p["x"], q["y"]-p["y"]
            assert dx*dy == 0 and abs(dx)+abs(dy)<=h+1e-12
            perimeter += abs(dx)+abs(dy)
            z,w = complex(p["re"],p["im"]),complex(q["re"],q["im"])
            cross = z.real*w.imag-z.imag*w.real
            total += int(z.imag<=0<w.imag and cross>0) - int(w.imag<=0<z.imag and cross<0)
            d = w-z
            if abs(d) and 0 < -(z.conjugate()*d).real < abs(d)**2:
                distance = min(distance,abs((z.conjugate()*d).imag)/abs(d))
            else:
                distance = min(distance,abs(z),abs(w))
            peak = max(peak,abs(math.atan2(cross,(z.conjugate()*w).real)))
        close(perimeter,8*r)
        close(distance,low)
        close(peak,jump)
        if charge is not None:
            assert total == charge
    assert not contours


def events(trial, rows):
    pairs = [r for r in rows if r["state"]=="pair"]
    best = min(pairs, key=lambda r:r["gap"], default={})
    assert (trial["nearest"],trial["t_nearest"]) == (best.get("gap"),best.get("t"))
    assert trial["last_pair"] == (pairs[-1]["t"] if pairs else None)
    assert trial["unresolved"] == sum(r["state"]=="unresolved" for r in rows)
    contact = next((b["t"] for a,b in zip(pairs,pairs[1:])
                    if b["far"]<1 and a["gap"]>b["gap"]),None)
    assert trial["contact"] == contact
    crossing = next((b for a,b in zip(pairs,pairs[1:]) if a["gap"]<4<=b["gap"]),{})
    assert (trial["t4"],trial["angle4"]) == (crossing.get("t"),crossing.get("axis"))
    empty = duration = back = returned = None
    if contact is not None:
        groups = groupby((r for r in rows if r["t"]>=contact), lambda r:r["state"]=="clear")
        for clear,seq in groups:
            span = list(seq)
            if clear and span[-1]["t"]-span[0]["t"] >= .25:
                empty = span[0]["t"]
                duration = span[-1]["t"]-empty
                break
    if empty is not None:
        groups = groupby((r for r in rows if r["t"]>empty+duration),
                         lambda r:r["state"]=="pair" and r["far"]<8)
        for pair,seq in groups:
            if not pair:
                continue
            first = None
            for wide,chunk in groupby(seq, lambda r:r["gap"]>=4):
                segment = list(chunk)
                if not wide and first is None:
                    first = segment[0]["t"]
                if wide and first is not None and segment[-1]["t"]-segment[0]["t"]>=.25:
                    back,returned = first,segment[0]["t"]
                    break
            if returned is not None:
                break
    assert (empty,duration,back,returned) == tuple(trial[k] for k in ("empty","duration","back","returned"))


def check():
    trials = list(read("trials"))
    assert [r["case"] for r in trials] == list(range(1,36))
    settings = {"main":(.125,68,24,0),"wide":(.125,84,32,0),"coarse":(.25,68,24,0),
                "rotated":(.125,68,24,45),"fine":(.0625,68,24,0),"finest":(.03125,44,12,0)}
    expected = {("main",s,v,0) for s in (-1,1) for v in (0,.25,.5,.75,.9,.97,-.75)}
    expected |= {("main",s,.75,6) for s in (-1,1)} | {("main",0,0,0)}
    expected |= {(g,s,v,0) for g in settings if g!="main" for s in (-1,1)
                 for v in (.75,.97) if v==.97 or g!="finest"}
    cores,contours = defaultdict(list),{}
    for p in read("cores"):
        cores[p["case"],p["t"]].append(p)
    groups = groupby(read("history"),lambda r:r["case"])
    histories = {}
    for trial,(case,group) in zip(trials,groups,strict=True):
        key = tuple(trial[k] for k in ("grid","second","speed","impact"))
        expected.remove(key)
        grid,sign,v,b = key
        assert settings[grid] == tuple(trial[k] for k in ("h","L","end","degrees"))
        assert trial["case"]==case
        rows = histories[key] = list(group)
        measurements(trial,rows,cores,contours)
        events(trial,rows)
        if grid=="wide":
            for a,d in zip(histories["main",sign,v,b],rows):
                assert {k:a[k] for k in a if k!="case"} == {k:d[k] for k in d if k!="case"}
        if sign==0:
            assert all(energy(r,"16")==0 and r["lower"]==1 and r["state"]=="clear" for r in rows)
            continue
        assert rows[0]["state"]=="pair" and rows[0]["outer"]==1+sign
        if sign==-1 and v in (.75,.97):
            assert trial["returned"] and trial["empty"]<trial["back"]<trial["returned"]
            clear = [r for r in rows if trial["empty"]<=r["t"]<=trial["empty"]+trial["duration"]]
            assert min(r["slab"] for r in clear[1:])>.03
            assert min(energy(r,"4") for r in clear)>18
        if sign==1 and v==.75:
            assert trial["contact"] is None
        if sign==1 and v==.97:
            assert trial["contact"] and trial["angle4"]>75
            six = next(r for r in rows if r["t"]==9)
            assert six["state"]=="other" and six["n0"]==6 and six["outer"]==2
    assert not expected and not cores
    loops(contours)
    weak = histories["main",-1,.5,0]
    assert 2.47<max(r["gap"] for r in weak if r["t"]>8 and r["state"]=="pair")<2.48
    assert histories["wide",-1,.75,0][-1]["gap"]>26
    print(f"55   Verified {len(trials)} collisions and controls, {sum(map(len,histories.values()))} samples,"
          " signed loops, energy flux, returns and the six-core observation.")


if __name__=="__main__":
    check()
