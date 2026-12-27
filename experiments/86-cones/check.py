"""Audit angular crossings, threshold searches, matched controls and finite-stencil windows."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, groupby, product
from math import atan2, isclose, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
H = tuple(2**-m for m in range(3,9))
RATIOS = (.4,.8)
SHIFTS = (.375,.875)
SCAN = (3.85,3.9,3.95,4.,4.05)
CONTROL = (3.85,3.95,4.05,4.55)
LIMIT = min(256*(1-.9**2)**2/4,sqrt(2)*(.9-.9**3/3))


def rows(name):
    path = HERE/(name+".csv")
    if name=="trials83" and not path.exists():
        path = HERE.parent/"83-thresholds"/"trials.csv"
    with path.open() as stream:
        yield from csv.DictReader(stream)


def close(a,b):
    assert isclose(a,b,abs_tol=1e-9,rel_tol=1e-12),(a,b)


def speed(row):
    """Independent binomial expansion of the ramps."""
    h = row["h"]
    x = np.arange(-32,224,h)+row["shift"]*h
    def ramp(center,width,quintic=False):
        z = np.clip((x-center+width/2)/width,0,1)
        t = 1-z
        if quintic:
            return z**5+5*t*z**4+10*t**2*z**3
        return z**7+7*t*z**6+21*t**2*z**5+35*t**3*z**4
    ref = ramp(0,4,True)-ramp(138,144,True)
    sharp = .55*ramp(-7,4)+.45*ramp(7,4)
    broad = ramp(128,136)
    base = sharp-broad
    scale = row["strength"]*sqrt(np.var(ref)/np.var(base))
    if row["rise"]:
        sharp = ramp(-.7,6)
    if row["fall"]:
        broad = ramp(128,48)
    return x,scale*(sharp-broad-base.mean())


def verify_energy(r):
    h,d = r["h"],r["h"]*r["ratio"]
    _,s = speed(r)
    close(.5*h*np.sum(s*s),r["energy0"])
    close(h*(1+.04*d)*abs(s.sum()),r["charge0"])
    close(r["energy0"]*(1+.04*d)**2,r["half0"])
    assert abs(r["half"]+r["work"]-r["defect"]-r["half0"])<=r["error"]+1e-10
    assert r["work"]>=0 and 0<=r["energy"]<=r["upper"]+1e-10
    minimum = (2*pi*r["turns"]*r["late_edge"])**2/(2*256)
    assert r["energy"]>=minimum-1e-9


def signed(z):
    pairs = [a.conjugate()*b for a,b in zip(z,z[1:]+z[:1])]
    total = sum(atan2(v.imag,v.real) for v in pairs)/(2*pi)
    close(total,round(total))
    return round(total)


def values(text):
    v = np.array([float(s) for s in text.split()])
    assert np.isfinite(v).all()
    return v


def verify_snapshot(row,frame):
    x,y,low,e = [values(frame[k]) for k in ("real","imag","margin","upper")]
    assert len(x)==len(y)==len(low)==len(e)==128
    z = x+1j*y
    b = np.roll(z,-1)
    assert signed(list(z))==row["sparse"]
    close(min(low),row["margin"])
    close(float(e.sum()),row["upper"])
    assert np.all(low<=np.minimum(abs(z)**2,(z.conj()*b).real)+1e-10)
    # Cauchy–Schwarz applied to each of 128 arcs of length two.
    assert np.all(abs(b-z)**2/4<=e+1e-10)


def segment(a,b):
    if a==b:
        return abs(a)
    t = max(0,min(1,(a/(a-b)).real))
    return abs(a+t*(b-a))


def verify_patch(e):
    p = [complex(float(e[k+"r"]),float(e[k+"i"])) for k in "abcd"]
    assert np.isfinite(p).all()
    bad = min(segment(a,b) for a,b in combinations(p,2))<=1e-8
    assert int(e["ambiguous"])==bad
    signs = tuple(int(e[k]) for k in ("abc","acd","bcd","bda"))
    if not bad:
        triangles = ((0,1,2),(0,2,3),(1,2,3),(1,3,0))
        assert signs==tuple(signed([p[j] for j in order]) for order in triangles)
        assert any(signs) and sum(signs[:2])==sum(signs[2:])==signed(p)
    return signs,bad


def events(row,patches):
    h,d = row["h"],row["h"]*row["ratio"]
    last,net,bad = 0,0,0
    totals = Counter()
    windows = {"near":[],"far":[]}
    for tick,block in groupby(patches,key=lambda e:int(e["tick"])):
        assert last<tick<=round(row["end"]/d)
        last = tick
        prior = net
        seen,before,after = set(),set(),set()
        for e in block:
            j = int(e["j"])
            assert 0<=j<256/h and j not in seen
            seen.add(j)
            before.add(e["before"])
            after.add(e["after"])
            signs,ambiguous = verify_patch(e)
            bad += int(ambiguous)
            change = sum(signs[:2])
            net += change
            x = h*(j+row["shift"])-32
            local = x>=-12 and x+h<=12
            if local and tick<=round(30/d):
                windows["near"].append(e)
                totals["near30"] += change
            elif x>=116 and x+h<=140 and tick<=round(80/d):
                windows["far"].append(e)
                totals["far80"] += change
            else:
                totals["outside_ac"] += sum(map(abs,signs[:2]))
                totals["outside_bd"] += sum(map(abs,signs[2:]))
            if not local:
                totals["remote_end"] += change
                if tick<=round(120/d):
                    totals["remote120"] += change
                if tick<=round(240/d):
                    totals["remote240"] += change
        if tick<=round(120/d) and not bad and not row["mismatch"]:
            assert before=={str(prior)} and after=={str(net)}
    assert last==row["last_tick"] and bad==row["ambiguous"]
    if not bad and not row["mismatch"]:
        assert row["turns"]==net
    for k in ("near30","far80","outside_ac","outside_bd","remote120","remote240","remote_end"):
        if k=="remote240" and row["end"]<240:
            assert row[k] is None
        else:
            assert totals[k]==row[k]
    return windows


def tables():
    data,windows,groups = {},{},defaultdict(dict)
    patches = defaultdict(list)
    for row in rows("events"):
        patches[int(row["id"])].append(row)
    for i,(trial,snapshot) in enumerate(zip(rows("trials"),rows("snapshot"),strict=True)):
        assert i==int(snapshot["id"])==int(trial["id"])
        r = {k:(v if k=="stage" else float(v) if v else None) for k,v in trial.items()}
        assert all(np.isfinite(v) for k,v in r.items() if k!="stage" and v is not None)
        verify_energy(r)
        verify_snapshot(r,snapshot)
        windows[i] = events(r,patches.pop(i,[]))
        ok = (not r["ambiguous"] and not r["mismatch"] and r["turns"]==r["sparse"]
              and r["margin"]>1e-8 and r["error"]<1e-6 and abs(r["max_charge"]-r["charge0"])<1e-6)
        assert ok==r["resolved"]
        stage = r["stage"]
        assert stage in ("focus","scan","bisect","low","high","control")
        assert r["end"]==(120 if stage in ("scan","bisect") else 640)
        assert r["h"] in H and r["ratio"] in RATIOS and r["shift"] in SHIFTS
        assert stage=="bisect" or r["iteration"]==0
        if stage=="control":
            key = (r["h"],r["ratio"],r["strength"],r["rise"],r["fall"])
            assert r["shift"]==.375 and r["translated"] in (0,1)
        else:
            assert r["rise"]==r["fall"]==0 and r["translated"] is None
            if stage in ("low","high","focus"):
                key = (r["h"],r["ratio"],r["shift"])
            else:
                assert r["shift"]==.375
                key = (r["h"],r["ratio"],r["iteration"] if stage=="bisect" else r["strength"])
        assert key not in groups[stage]
        data[i] = groups[stage][key] = r
    assert not patches
    return groups,data,windows


def original(groups):
    # The original records of 83 at A = 3.95 and damping 0.08 are 400 and 401.
    old = {int(row["id"]):row for row in rows("trials83")}
    for n,h in ((400,1/8),(401,1/16)):
        r = groups["focus"][h,.4,.375]
        assert int(old[n]["setting"])==162 and float(old[n]["h"])==h
        for field in ("energy0","half0","half","work","defect","late_min","late_edge",
                      "energy","turns","sparse","margin","last_tick"):
            close(float(old[n][field]),r[field])


def brackets(groups,details):
    assert groups["focus"].keys()==set(product(H,RATIOS,SHIFTS))
    assert all(r["strength"]==3.95 for r in groups["focus"].values())
    assert groups["scan"].keys()==set(product(H,RATIOS,set(SCAN)-{3.95}))
    ends,iterations,replays = {},set(),set()
    downward,guards = [],[]
    for h,ratio in product(H,RATIOS):
        mesh = h,ratio
        trial = groups["focus"][h,ratio,.375]
        sweep = [trial if a==3.95 else groups["scan"][h,ratio,a] for a in SCAN]
        flags = [r["remote120"]>0 for r in sweep]
        if any(a and not b for a,b in zip(flags,flags[1:])):
            downward.append(mesh)
        if not all(r["resolved"] for r in sweep) or flags[0] or not any(flags):
            continue
        index = flags.index(True)
        lower,upper = sweep[index-1],sweep[index]
        for iteration in range(1,15):
            key = h,ratio,iteration
            iterations.add(key)
            mid = groups["bisect"][key]
            assert mid["strength"]==(lower["strength"]+upper["strength"])/2
            if not mid["resolved"]:
                break
            if mid["remote120"]>0:
                upper = mid
            else:
                lower = mid
        else:
            lo,hi = lower["strength"],upper["strength"]
            close(hi-lo,.05/2**14)
            ends[mesh] = lo,hi
            for shift,label in product(SHIFTS,("low","high")):
                source = lower if label=="low" else upper
                r = groups[label][h,ratio,shift]
                replays.add((h,ratio,shift))
                assert source["strength"]==r["strength"]
                if shift==.375:
                    assert r["remote120"]==source["remote120"]
                signs = [r[k]>0 for k in ("remote120","remote240","remote_end")]
                late = r["last_tick"]>round(120/(h*ratio))
                ok = bool(r["resolved"]) and signs==[label=="high"]*3
                guards.append((h,ratio,shift,label,ok,late,signs))
            if details:
                print("Bracket",h,ratio,lo,hi,"mesh focus W",
                      [groups["focus"][h,ratio,d]["turns"] for d in SHIFTS])
    assert groups["bisect"].keys()==iterations
    assert groups["low"].keys()==groups["high"].keys()==replays
    if details:
        print("Downward",downward)
        print("Replay exceptions",[g for g in guards if not g[4] or g[5]])
    return ends,downward,guards


def compare_cones(data,windows,details):
    observed = Counter()
    matched = set()
    for comparison in rows("cones"):
        i,j = (int(comparison[k]) for k in ("id1","id2"))
        first,second = data[i],data[j]
        window = comparison["window"]
        assert first["stage"]==second["stage"]=="control" and window in ("near","far")
        assert all(first[k]==second[k] for k in ("h","ratio","strength"))
        a,b = ("rise","fall") if window=="near" else ("fall","rise")
        assert first[a]==second[a] and first[b]==0 and second[b]==1
        assert (i,j) not in matched
        matched.add((i,j))
        h,ratio = first["h"],first["ratio"]
        end = 30 if window=="near" else 80
        steps = round(end/(h*ratio))
        radius = 12+steps*h
        assert int(comparison["steps"])==steps and float(comparison["radius"])==radius
        x,v = speed(first)
        _,w = speed(second)
        center = 0 if window=="near" else 128
        span = abs(x-center)
        inside = np.minimum(span,256-span)<=radius
        variation = np.max(abs(v[inside]-w[inside]))
        close(float(comparison["velocity_error"]),variation)
        assert np.max(abs(v-w))>.01
        m,n = (values(comparison[k]) for k in ("samples1","samples2"))
        assert len(m)==len(n)==4*end+1 and m[0]==n[0]==1
        error = float(comparison["dip_error"])
        assert max(abs(m-n))<=error+1e-14 and (error==0)==bool(int(comparison["dip_equal"]))
        p,q = windows[i][window],windows[j][window]
        signature = lambda events:[tuple(e[k] for k in ("tick","j","abc","acd","bcd","bda","ambiguous"))
                                  for e in events]
        same = signature(p)==signature(q)
        assert same==bool(int(comparison["patches_equal"]))
        difference = None
        if same:
            difference = max((abs(float(u[k])-float(v[k])) for u,v in zip(p,q)
                              for k in ("ar","ai","br","bi","cr","ci","dr","di")),default=0.)
            assert difference==float(comparison["corner_error"])
        else:
            assert comparison["corner_error"]==""
        exact = same and difference==0 and error==0
        observed[ratio,window,"exact"] += exact
        observed[ratio,window,"different"] += not same
        observed[ratio,window,"large"] += error>1e-10 or not same or difference>1e-10
        if ratio==.8:
            assert variation==0
        if details and not exact:
            print("Cone",i,j,window,"min error",error,"corners",difference)
    assert len(matched)==96
    return observed


def controls(groups,details):
    cases = groups["control"]
    assert cases.keys()==set(product(H[1:4],RATIOS,CONTROL,(0,1),(0,1)))
    result = Counter()
    for h,r,a in product(H[1:4],RATIOS,CONTROL):
        row = {(i,j):cases[h,r,a,i,j] for i,j in product((0,1),repeat=2)}
        stable = all(q["resolved"] and q["translated"] for q in row.values())
        target = row[1,1]
        near,far = row[1,0]["near30"],row[0,1]["far80"]
        parts = (near,far)==(target["near30"],target["far80"])
        total = near+far==target["turns"]
        clean = target["outside_ac"]==target["outside_bd"]==0
        result[r,"sum"] += total
        result[r,"strict"] += total and parts and clean and stable
        result[r,"near_change"] += any(row[0,j]["near30"]!=row[1,j]["near30"] for j in (0,1))
        result[r,"far_change"] += any(row[i,0]["far80"]!=row[i,1]["far80"] for i in (0,1))
        if details:
            print("Control",h,r,a,"parts",near,far,"actual",target["turns"],
                  "outside",target["outside_ac"],target["outside_bd"],"resolved",stable)
    return result


def conclusions(groups,data,ends,reversals,guards,windows,sums):
    assert len(data)==384 and all(r["resolved"] for r in data.values())
    assert len(ends)==12 and not reversals and len(guards)==48
    assert all(ok and not late for *_,ok,late,signs in guards)
    fine = [ends[h,r] for h,r in product(H[-2:],RATIOS)]
    low,high = min(t[0] for t in fine),max(t[1] for t in fine)
    assert low-3.95>high-low
    close(low,3.951092529296875)
    close(high,3.951107788085937)
    for r in groups["focus"].values():
        assert r["turns"]==(-2 if r["h"]==.125 else -3)
        assert r["near30"]==-3 and r["far80"]==int(r["h"]==.125)
    for stage in ("low","high","focus"):
        for r in groups[stage].values():
            assert r["upper"]<LIMIT-1e-6 and r["late_edge"]>=.7
            assert r["last_tick"]<=round(120/(r["h"]*r["ratio"]))
            if stage!="focus":
                assert r["turns"]==(-3 if stage=="low" else -2)
    assert sum(r["last_tick"]>round(80/(r["h"]*r["ratio"])) for r in groups["high"].values())==18
    for ratio in RATIOS:
        for window in ("near","far"):
            assert windows[ratio,window,"exact"]==24
        assert all(sums[ratio,k]==12 for k in ("sum","strict","near_change","far_change"))
    assert all(r["translated"] and not r["outside_ac"] and not r["outside_bd"]
               for r in groups["control"].values())


def review(details=False):
    groups,data,windows = tables()
    original(groups)
    ends,reversals,guards = brackets(groups,details)
    windows_checked = compare_cones(data,windows,details)
    sums = controls(groups,details)
    conclusions(groups,data,ends,reversals,guards,windows_checked,sums)
    if details:
        print(windows_checked)
        print(sums)
    focus = [r for r in groups["focus"].values() if r["h"]<=1/64]
    passed = sum(r["resolved"] and r["turns"]==-3 and r["late_edge"]>=.7
                 and r["last_tick"]<=round(120/(r["h"]*r["ratio"])) for r in focus)
    print("86   Verified",len(data),"trials,",len(ends),"threshold brackets and 96 cone comparisons.",
          int(passed),"of 12 fine checks retained −3.")
    return groups,data,ends,reversals,guards,windows_checked,sums


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
