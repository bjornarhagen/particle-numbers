"""Audit energy budgets, timings and the ability of a snapshot to recover a count."""
import csv
from math import ceil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(path):
    with path.open() as f:
        return [{k:v if k in ("case","status") else float(v) if v else None
                 for k,v in row.items()} for row in csv.DictReader(f)]


def expected():
    source = read(HERE.parent/"47-escape"/"results.csv")
    centers = [r["speed"] for r in source if r["h"]==1/32 and r["half_gap"]==8 and r["fraction"]==0]
    offsets = [r["speed"] for r in source if r["h"]==1/32 and r["half_gap"]==8 and r["fraction"]==.4]
    assert len(centers)==len(offsets)==4
    cases = set()
    for h in (1/32,1/48):
        cases.update((h,8,v,"broad") for v in (.265,.1988,.1884))
        cases.update((h,8,v,"middle") for v in centers)
        cases.update([(h,8,0,"rest"),(h,0,0,"packet")])
    cases.update((1/32,8,v,"broad") for v in (.267,.22645,.18841))
    cases.update((1/32,8,v,"stress") for v in (.213,.24))
    cases.update((1/32,8,v,"offset") for v in offsets)
    cases.update((1/32,10,v,"shift") for v in (.265,max(centers),min(centers)))
    return cases


def verify(launches,signals,events):
    cases = expected()
    assert len(cases)==len(launches)==30 and launches[0]["speed"]==.265
    assert all(r["id"] in range(30) and r["radius"] in (14,18) for r in events)
    unit = signals[0,ceil(events[0]["time"]*8)+160,4]
    assert unit>0 and np.isfinite(signals).all()
    mismatches = {}
    for i,(r,s) in enumerate(zip(launches,signals,strict=True)):
        cases.remove((r["h"],r["gap"],r["speed"],r["case"]))
        assert r["id"]==i and r["dt"]==r["h"]/5 and r["width"]==224
        assert r["duration"]==180 and r["unit"]==unit
        assert np.all(s[:,0]==i) and np.array_equal(s[:,1],np.arange(1441)/8)
        assert r["energy"]==s[0,3] and abs(r["drift"]-max(abs(s[:,3]/s[0,3]-1)))<1e-14
        assert r["drift"]<1e-7 and np.all(s[:,4]>=s[:,7]) and np.all(s[:,7]>=0)
        if r["case"]!="packet":
            assert abs(r["energy"]-8/(3*np.sqrt(1-r["speed"]**2)))<1e-7
        # Independent cross-check of energy from the nearby flux samples.
        # The two derivative stencils and finite time quadrature need not agree exactly.
        for col in (4,7):
            x,f = s[:,col],s[:,col+1]
            change = np.cumsum((f[1:]+f[:-1])/16)
            assert max(abs(x[1:]-x[0]-change))<.006*max(x)+1e-12
        times = []
        for k in range(1,len(s)):
            if s[k-1,2]>0>=s[k,2]:
                if not times or max(s[ceil(times[-1]*8):k,2],default=-1)>.5:
                    times.append((k+s[k,2]/(s[k-1,2]-s[k,2]))/8)
        full = [[e["time"] for e in events if e["id"]==i and e["radius"]==a] for a in (14,18)]
        assert len(full[0])==r["count"] and full[0]==full[1]
        if len(times)!=len(full[0]):
            mismatches[i] = (len(times),len(full[0]))
        assert all(abs(t-u)<.004 for t,u in zip(times,full[0]))
        for t in full[0]:
            j = ceil(t*8)
            assert s[j-1,2]>0>=s[j,2]
    assert mismatches=={15:(9,10)} and launches[15]["speed"]==.24
    assert not cases
    return unit


def best_possible(records):
    # For any positive scale, the largest simultaneous pass count occurs
    # at a lower endpoint of one of the allowable calibration intervals.
    bounds = [(max(y)/(n+.25),min(y)/(n-.25)) for n,y in records]
    return max(sum(a<=x<=b for a,b in bounds) for x,_ in bounds)


def reversals(records):
    return [(i,j) for i,(a,x) in records.items() for j,(b,y) in records.items()
            if a<b and max(x)>=min(y)]


def station(launches,signals,events,unit,radius):
    col,wait,delay = (4,10,20) if radius==14 else (7,11,25)
    probes,changes,late,fixed = [],[],{},{}
    crowd,blocked = 0,[]
    for i,(r,s) in enumerate(zip(launches,signals,strict=True)):
        y = s[:,col]/unit
        end = next((j for j,v in enumerate(s[:,col+2]) if v>-.6),len(s))
        if end<len(s):
            blocked.append(i)
        if r["speed"]==0:
            assert r["count"]==0
            if r["case"]=="rest":
                assert max(y)<.25
            else:
                assert 171<y[1280]<172
            continue
        rows = [e for e in events if e["id"]==i and e["radius"]==radius]
        last = 0.
        for n,e in enumerate(rows,1):
            k = ceil(e["time"]*8)+delay*8
            assert e["number"]==n and k+16<end
            assert (e["first"],e["second"])==(y[k],y[k+16])
            if n<len(rows) and rows[n]["time"]-e["time"]<wait:
                assert e["status"]=="crowded"
                crowd+=1
                last = None
            else:
                assert e["status"]=="scored"
                if i:
                    probes.append((n,y[[k,k+16]]))
                    if last is not None:
                        changes.append((n,y[k]-last))
                last = y[k]
        if not i:
            continue
        j = ceil(8*rows[-1]["time"])
        if j+384<end:
            late[i] = len(rows),y[j+256:j+385]
        if j<=1024 and end>1280:
            fixed[i] = len(rows),y[1280:1281]
    assert blocked==[2,3,22] and len(late)==24 and len(fixed)==21
    errors = [max(abs(y-n)) for n,y in probes]
    adjacent = [d for n,d in changes if n>1]
    assert min(adjacent)>0
    totals = (len(probes),crowd,sum(e<=.25 for e in errors),sum(e<.5 for e in errors),
              len(changes),sum(.75<=d<=1.25 for _,d in changes),
              len(adjacent),sum(.75<=d<=1.25 for d in adjacent))
    assert totals==((89,21,0,25,76,29,51,4) if radius==14 else (83,27,21,58,68,18,43,14))
    for records,maximum in ((late,3),(fixed,7)):
        assert all(max(abs(y-n))>.5 for n,y in records.values())
        assert best_possible(records.values())==maximum
        assert (7,8) in reversals(records)
    assert best_possible(probes)==(44 if radius==14 else 38)
    if radius==14:
        assert np.all(late[7][1]>late[8][1])
        for a,b in ((10,12),(26,27)):
            assert late[a][1][0]>late[b][1][0] and late[a][1][-1]<late[b][1][-1]
    return totals


def check():
    launches = read(HERE/"launches.csv")
    events = read(HERE/"meetings.csv")
    data = np.loadtxt(HERE/"signals.csv",delimiter=",",skiprows=1).reshape(30,1441,10)
    unit = verify(launches,data,events)
    first = station(launches,data,events,unit,14)
    station(launches,data,events,unit,18)
    print(f"73   Verified all 30 launches. {first[-1]}/{first[-2]} adjacent energy changes at 14"
          " matched one step. No complete late window held the count.")


if __name__=="__main__":
    check()
