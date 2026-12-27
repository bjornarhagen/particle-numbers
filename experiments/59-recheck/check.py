"""Check the saved bilinear witnesses, detector decisions and event windows."""
from collections import defaultdict
import csv
from itertools import combinations, groupby
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(folder, name):
    with (folder/(name+".csv")).open() as f:
        for r in csv.DictReader(f):
            yield {k: v if k in ("grid","state","final") else float(v) if v else None
                   for k,v in r.items()}


def witness(r,h):
    a,b,c,d = z = [complex(r[k+"r"],r[k+"i"]) for k in "abcd"]
    width = r["width"]
    assert width in [h/2**k for k in range(7)]
    for name,offset in (("x",.31),("y",.17)):
        grid = (r[name+"0"]-offset*h)/width
        assert abs(grid-round(grid))<1e-9
    s,t = [(r[k]-r[k+"0"])/width for k in "xy"]
    assert 0<s<1 and 0<t<1
    assert abs((1-t)*((1-s)*a+s*b)+t*((1-s)*d+s*c))<1.1e-10
    # Check degree by adding angles around the boundary and verify
    # the Jacobian separately at all four corners.
    steps = [z[i-1].conjugate()*z[i] for i in range(4)]
    assert abs(sum(math.atan2(q.imag,q.real) for q in steps)-2*math.pi*r["sign"])<1e-8
    assert abs(r["sign"])==1 and all(q.imag*r["sign"]>1e-12*width**2 for q in steps)
    for col in (b-a,c-d):
        for row in (d-a,c-b):
            assert (col.conjugate()*row).imag*r["sign"] > 1e-12*width**2


def verify(folder=HERE):
    tests = list(read(folder,"tests"))
    roots,frames = defaultdict(list),defaultdict(list)
    for r in read(folder,"zeros"):
        roots[r["case"],r["t"]].append(r)
    for r in read(folder,"frames"):
        frames[r["case"]].append(r)
    assert set(frames) == {r["case"] for r in tests}
    used=set()
    for test in tests:
        case,h,dt,end,L = [test[k] for k in ("case","h","dt","end","L")]
        assert L>16+end*h/dt+3*h
        rows = frames[case]
        assert [r["t"] for r in rows] == [j*dt for j in range(1+round(end/dt))]
        assert test["final"]==rows[-1]["state"]
        assert test["unresolved"]==sum(r["state"]=="unresolved" for r in rows)
        for j,r in enumerate(rows):
            key = case,r["t"]
            group = roots.get(key,[])
            if group:
                used.add(key)
            assert [a["index"] for a in group]==list(range(int(r["n"])))
            for a in group:
                witness(a,h)
            for a,b in combinations(group,2):
                assert any(a[k]+a["width"]<=b[k]+1e-11 or b[k]+b["width"]<=a[k]+1e-11
                           for k in ("x0","y0"))
            sign = sorted(a["sign"] for a in group)
            assert r["positive"]==sign.count(1) and r["negative"]==sign.count(-1)
            assert r["lower"]>=0 and (not group or r["lower"]==0)
            for radius in ("4","16"):
                valid = r["edge"+radius]>.01 and r["jump"+radius]<.85*math.pi
                assert (r["turn"+radius] is not None)==valid
            for side,low in (("slab","lower"),("side4","edge4"),("side16","edge16")):
                if j:
                    assert 0<=r[side]<=min(r[low],rows[j-1][low])+1e-12
                else:
                    assert r[side] is None
            state="unresolved"
            if not r["uncertain"] and sum(sign)==r["turn16"]:
                if sign==[]:
                    state="clear" if r["lower"]>.03 else "weak"
                elif sign==[-1,-1,1,1,1,1]:
                    state="six"
                elif sign==[test["second"],1]:
                    state="pair"
                else:
                    state="other"
            assert state==r["state"]
            if state=="pair":
                a,b = group
                assert abs(r["gap"]-math.hypot(a["x"]-b["x"],a["y"]-b["y"]))<1e-10
                assert abs(r["far"]-max(math.hypot(a["x"],a["y"]) for a in group))<1e-10
            else:
                assert r["gap"] is r["far"] is None
        assert rows[0]["state"]=="pair"
        for a in roots[case,0]:
            direction = 1 if a["x"]<0 else -1
            assert a["sign"]==(1 if direction==1 else test["second"])
            assert abs(a["x"]+6*direction)<.02 and abs(a["y"]-test["b"]*direction/2)<.02
        events(test,rows)
    assert used==set(roots)
    return tests,frames,roots


def events(test,rows):
    pairs=[r for r in rows if r["state"]=="pair"]
    contact=next((r["t"] for r in pairs if r["far"]<1),None)
    assert contact==test["contact"]
    spans=[]
    dt=test["dt"]
    if contact is not None:
        low=None
        for r in rows:
            if r["t"]<=contact:
                continue
            if r["slab"]>.03:
                assert r["state"]=="clear"
                if low is None:
                    low=r["t"]-dt
                if r["t"]-low>=.25:
                    spans.append((low,r["t"]))
            else:
                low=None
    start=spans[0][0] if spans else None
    stop=max((hi for lo,hi in spans if lo==start),default=None)
    assert (start,stop)==(test["empty"],test["stop"])
    later=[r for r in pairs if stop is not None and r["t"]>stop]
    back=next((r["t"] for r in later if r["far"]<1),None)
    assert back==test["back"] and max((r["gap"] for r in later),default=None)==test["peak"]
    side=opening=None
    if back is not None:
        side=min(r["side4"] for r in rows if contact<r["t"]<=back)
        opening=next((r["t"] for r in later if r["t"]>back and r["gap"]>=4),None)
    assert (side,opening)==(test["side_min"],test["opening"])
    assert test["sustained"]==(back is not None and all(
        r["gap"] is not None and r["gap"]>=4 for r in rows if r["t"]>=12))
    early=[r for r in rows if r["t"]<=14]
    smallest=min(r["gap"] for r in early if r["gap"] is not None)
    assert smallest==test["nearest14"]
    old=all(r["state"]=="pair" for r in early) and 2<smallest<min(early[0]["gap"],early[-1]["gap"])
    assert test.get("miss",test.get("miss59"))==old
    assert test["six"]==all(r["state"]=="six" for r in rows if 9<=r["t"]<=9.25)
    segments=[list(g) for yes,g in groupby(rows,lambda r:r["state"]=="six") if yes]
    longest=max(segments,key=len,default=[])
    assert (test["start6"],test["end6"])==((longest[0]["t"],longest[-1]["t"]) if longest else (None,None))


def check():
    tests,frames,roots = verify()
    grids=[("main",1/8,1/16,24,68),("time",1/8,1/32,14,76),("fine",1/16,1/32,14,48)]
    launches=[(-1,.5,.5,0),(-1,.75,.75,0),(-1,.75,.75,.25),(-1,.76,.74,.25),
              (-1,.75,.75,12),(-1,.75,.75,18),(1,.97,.97,0),(1,.97,.97,.25),(1,.972,.968,.25)]
    assert len(tests)==27
    for j,r in enumerate(tests):
        case=j+1
        assert r["case"]==case
        assert tuple(r[k] for k in ("grid","h","dt","end","L"))==grids[j//9]
        assert tuple(r[k] for k in ("second","left","right","b"))==launches[j%9]
        if r["second"]==1:
            assert r["six"]
            assert len(roots[case,14])==(6 if r["b"]==0 else 2)
        elif r["b"]>=12:
            assert not r["miss"]
        else:
            assert r["contact"]<r["empty"]<r["stop"]<r["back"] and r["side_min"]>.98
            if r["left"]==.5:
                assert 2.47<r["peak"]<2.49 and r["final"]=="clear"
            else:
                assert (r["empty"],r["stop"],r["back"],r["opening"])==(6.3125,8.5,8.5625,10.25)
                assert r["sustained"] and r["final"]=="pair"
                assert all(p["sign"]*p["x"]>0 for p in roots[case,14])
    print(f"59   Verified {sum(map(len,roots.values()))} bilinear zeros over {sum(map(len,frames.values()))}"
          " frames. Returns and six-count windows reproduced. Both intended misses failed.")


if __name__=="__main__":
    check()
