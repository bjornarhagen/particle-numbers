"""Check forecasts, zero crossings and winding from the saved evidence. No solver needed."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations, groupby, product
from math import atan2, copysign, floor, isclose, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
PROFILES = {
    "cosine": [(1,"C",0,5),(-1,"C",140,156)],
    "skew": [(1,"U",0,7),(-1,"D",130,128)],
    "wide": [(1,"H",0,18),(-1,"C",129,170)],
    "split": [(.55,"H",-7,4),(.45,"H",7,4),(-1,"H",128,136)],
    "short": [(1,"C",0,5),(-1,"C",120,34)],
    "remote": [(1,"H",0,5),(-.45,"H",100,12),(-.55,"H",154,24)]
}
GAMMA = (.08,.12,.16)
STRENGTHS = (.85,1.1,1.45,1.7,1.95,2.15,2.55,2.85,3.25,3.95,4.55,5.15,5.95,6.85,7.65,8.25)
CONTROL = (1.7,2.85,4.55,6.85)
MODELS = ("blend","rotor","linear","contrast","nearest","interpolate","zero","three")
GRIDS = {"base":(.125,.05),"fine":(.0625,.025),"finer":(.03125,.0125),"time":(.125,.025)}


def read(name):
    path = HERE/(name+".csv")
    if name=="trials72" and not path.exists():
        path = HERE.parent/"72-slips"/"trials.csv"
    with path.open() as f:
        yield from csv.DictReader(f)


def agree(actual,expected):
    assert isclose(float(actual),expected,abs_tol=1e-9,rel_tol=1e-11),(actual,expected)


def nearest(x):
    return int(copysign(floor(abs(x)+.5),x))


def keys():
    basic = set(product(PROFILES,GAMMA,STRENGTHS,(0,)))
    return basic|set(product(PROFILES,GAMMA,(4.55,),(1,)))


@lru_cache(None)
def x_axis(h):
    return np.arange(-32,224,h)+3*h/8


def ramp(x,kind,center,width):
    t = np.clip((x-(center-width/2))/width,0,1)
    if kind=="C":
        return t-np.sin(2*pi*t)/(2*pi)
    if kind=="H":
        return 35*t**4-84*t**5+70*t**6-20*t**7
    z = {"U":t*t,"D":(1-t)**2,"Q":t}[kind]
    q = 6*z**5-15*z**4+10*z**3
    return 1-q if kind=="D" else q


@lru_cache(None)
def profile(family,mirror,h):
    x = x_axis(h)
    ref = ramp(x,"Q",0,4)-ramp(x,"Q",138,144)
    target = ref-ref.mean()
    if family=="old":
        return target
    if mirror:
        x = np.where(x>32,256-x,-x)
    values = sum(b*ramp(x,kind,c,w) for b,kind,c,w in PROFILES[family])
    values -= values.mean()
    # Sum squares directly. Avoid a threaded matrix operation in a small verification.
    return values*sqrt(np.sum(target*target)/np.sum(values*values))


@lru_cache(64)
def angles(family,mirror,a,h):
    s = a*profile(family,mirror,h)
    # Solve the cubic by iteration, independent of the inverse hyperbolic formula.
    w = s.copy()
    for _ in range(12):
        w -= (w+w**3-s)/(1+3*w*w)
    assert np.max(abs(w+w**3-s)) < 1e-11
    return s,3*w-2*np.arctan(w)


@lru_cache(None)
def damping_multiplier(n,scale):
    k = np.minimum(np.arange(n),n-np.arange(n))
    return np.exp(-2*(pi*k*scale/256)**2)


def theory(key,weight,c,h):
    family,gamma,a,mirror = key
    s,g = angles(family,mirror,a,h)
    theta = (g+weight*(s-g))/gamma
    if c:
        transform = np.fft.fft(theta)
        theta = np.fft.ifft(transform*damping_multiplier(len(s),c/gamma)).real
    increment = np.diff(theta,append=theta[0])
    release = -np.sign(increment)*np.maximum(abs(increment)-h/sqrt(3),0)/(2*pi)
    x = x_axis(h)
    far = (x < -12)|(x > 12-h)
    return float(release.sum()),float(release[far].sum())


def historical():
    labels = {(float(r["gamma"]),float(r["strength"])):int(r["turns"]) for r in read("trials72")
              if float(r["h"])==.125 and r["kind"]=="main"}
    assert len(labels)==24
    scores = []
    for i,j in product(range(6),range(9)):
        errors = [abs(theory(("old",gamma,a,0),i/5,j/10,1/64)[0]-y)
                  for (gamma,a),y in labels.items()]
        scores.append((sum(errors)/24,i/5,j/10))
    return labels,sorted(scores)


def baseline(labels,key):
    family,gamma,a,mirror = key
    sg = -1 if mirror else 1
    z = sorted({s for _,s in labels})
    left = max(x for x in z if x<=a)
    right = min(x for x in z if x>=a)
    f = (a-left)/(right-left)
    y = [(1-f)*labels[g,left]+f*labels[g,right] for g in (.08,.16)]
    mix = {.08:y[0],.12:(y[0]+2*y[1])/3,.16:y[1]}[gamma]
    close = labels[.08 if gamma==.08 else .16,left if f<.5000000001 else right]
    v = profile(family,mirror,1/64)
    return {"zero":0,"three":-3*sg,"nearest":sg*close,"interpolate":sg*mix,
            "contrast":sg*a*(v.min()-v.max())/(2*pi*gamma)}


def forecasts():
    labels,scores = historical()
    _,weight,c = scores[0]
    choices = {"blend":(weight,c),"rotor":(0.,0.),"linear":(1.,0.)}
    groups,answer = {},defaultdict(dict)
    for row in read("predictions"):
        key = row["family"],float(row["gamma"]),float(row["strength"]),int(row["mirror"])
        number,method = int(row["setting"]),row["model"]
        assert groups.setdefault(number,key)==key
        assert method in MODELS and method not in answer[key]
        if method in choices:
            params = choices[method]
            assert params==(float(row["blend"]),float(row["smoothing"]))
            total,far = theory(key,*params,1/64)
            control,far_control = theory(key,*params,1/32)
            agree(row["remote_raw"],far)
            agree(row["raw32"],control)
            agree(row["remote32"],far_control)
            assert int(row["remote"])==nearest(far)
        else:
            total = baseline(labels,key)[method]
            assert all(row[k]=="" for k in ("blend","smoothing","remote_raw","remote","raw32","remote32"))
        agree(row["raw"],total)
        assert int(row["turns"])==nearest(total)
        answer[key][method] = row
    assert groups.keys()==set(range(306)) and answer.keys()==keys()
    assert all(set(m)==set(MODELS) for m in answer.values())
    return groups,answer,scores


def floor_on_line(a,b):
    if a==b:
        return abs(a)
    p = max(0,min(1,((a-b).conjugate()*a).real/abs(b-a)**2))
    return abs(a+(b-a)*p)


def degree(z):
    products = [a.conjugate()*b for a,b in zip(z,z[1:]+z[:1])]
    value = sum(atan2(u.imag,u.real) for u in products)/(2*pi)
    agree(value,round(value))
    return round(value)


def verify_patch(row):
    z = [complex(float(row[k+"r"]),float(row[k+"i"])) for k in "abcd"]
    low = min(floor_on_line(a,b) for a,b in combinations(z,2))
    bad = int(row["ambiguous"])
    assert np.isfinite(z).all() and bad==(low<=1e-8)
    signs = [int(row[c]) for c in ("abc","acd","bcd","bda")]
    if not bad:
        assert any(signs) and sum(signs[:2])==sum(signs[2:])==degree(z)
        for triple,sign in zip(((0,1,2),(0,2,3),(1,2,3),(1,3,0)),signs):
            assert sign==degree([z[i] for i in triple])
    return signs,bad


def crossings(row,events):
    h,d = float(row["h"]),float(row["dt"])
    counts = Counter()
    bad,prior,last = 0,0,0
    for tick,chunk in groupby(events,key=lambda r:int(r["tick"])):
        assert last<tick<=round(640/d)
        last = tick
        entering = prior
        before,after,bonds = set(),set(),set()
        for ev in chunk:
            signs,ambiguous = verify_patch(ev)
            bad += ambiguous
            j = int(ev["j"])
            assert 0<=j<256/h and j not in bonds
            bonds.add(j)
            x = h*(j+3/8)-32
            region = "local" if -12<=x and x+h<=12 else "far"
            for diagonal,pair in (("ac",signs[:2]),("bd",signs[2:])):
                for sign in pair:
                    if sign:
                        suffix = "p" if sign==1 else "m"
                        counts[f"{region}_{diagonal}_{suffix}"] += 1
            before.add(ev["before"])
            after.add(ev["after"])
            prior += sum(signs[:2])
        if tick<=round(120/d) and not bad and int(row["mismatch"])==0:
            assert before=={str(entering)} and after=={str(prior)}
    for region,diag,sign in product(("local","far"),("ac","bd"),("p","m")):
        field = f"{region}_{diag}_{sign}"
        assert counts[field]==int(row[field])
    assert last==int(row["last_tick"]) and bad==int(row["ambiguous"])
    if bad==0 and int(row["mismatch"])==0:
        assert prior==int(row["turns"])
    return counts


def verify_snapshot(row,saved):
    x,y,floor = ([float(s) for s in saved[k].split()] for k in ("real","imag","margin"))
    assert len(x)==len(y)==len(floor)==128
    z = [complex(a,b) for a,b in zip(x,y)]
    agree(min(floor),float(row["margin"]))
    for a,b,low in zip(z,z[1:]+z[:1],floor):
        assert low<=min(abs(a)**2,(a.conjugate()*b).real)+1e-10
    assert degree(z)==int(row["sparse"])


def trials(groups):
    runs = defaultdict(dict)
    patches = defaultdict(list)
    for row in read("events"):
        patches[int(row["id"])].append(row)
    for i,(r,f) in enumerate(zip(read("trials"),read("snapshot"),strict=True)):
        assert int(r["id"])==int(f["id"])==i
        key = groups[int(r["setting"])]
        family,gamma,a,mirror = key
        grid = r["grid"]
        h,d = GRIDS[grid]
        assert grid not in runs[key] and (float(r["h"]),float(r["dt"]))==(h,d)
        v = a*profile(family,mirror,h)
        e = .5*h*np.sum(v*v)
        agree(r["energy0"],e)
        agree(r["half0"],e*(1+.5*d*gamma)**2)
        delta = float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"])
        assert abs(delta)<=float(r["error"])+1e-10 and float(r["work"])>=0
        assert np.isfinite([float(v) for k,v in r.items() if k!="grid"]).all()
        verify_snapshot(r,f)
        crossings(r,patches.pop(i,[]))
        ok = (int(r["last_tick"])<=round(120/d) and float(r["late_edge"])>=.7 and
              max(float(r["error"]),float(r["max_charge"]))<1e-6 and float(r["margin"])>1e-8
              and int(r["sparse"])==int(r["turns"]) and int(r["ambiguous"])==int(r["mismatch"])==0)
        assert int(r["resolved"])==ok
        runs[key][grid] = {k:float(v) for k,v in r.items() if k!="grid"}
    assert runs.keys()==keys() and not patches and i+1==756
    for (_,_,a,mirror),group in runs.items():
        assert set(group)==(set(GRIDS) if not mirror and a in CONTROL else {"base","fine"})
    return runs


def pair(rows,remote=False):
    def value(r):
        if not r["resolved"]:
            return None
        return int(r["far_ac_p"]-r["far_ac_m"] if remote else r["turns"])
    return tuple(value(rows[m]) for m in ("base","fine"))


def bracket(seq,threshold):
    for j,v in enumerate(seq):
        if v is None:
            return "unknown"
        if -v>=threshold:
            return "left" if j==0 else STRENGTHS[j]
    return "right"


def metrics(pred,runs,method,cases):
    result = Counter()
    boundaries = []
    for family,gamma in cases:
        observed,predicted = [],[]
        for a in STRENGTHS:
            key = family,gamma,a,0
            rows,forecast = runs[key],pred[key][method]
            truth = pair(rows)
            w = int(forecast["turns"])
            result["hit"] += truth==(w,w)
            result["n"] += 1
            for grid in ("base","fine"):
                result["error_"+grid] += abs(w-rows[grid]["turns"])
            observed.append(truth)
            predicted.append(w)
            if forecast["remote"]:
                remote = pair(rows,True)
                far = int(forecast["remote"])
                matched = remote==(far,far)
                result["far"] += matched
                if any(rows[k]["far_ac_p"]!=rows[k]["far_ac_m"] for k in ("base","fine")):
                    result["nonzero"] += 1
                    result["nonzero_hit"] += matched
        for k in (1,2,3):
            values = tuple(bracket(seq,k) for seq in (*zip(*observed),predicted))
            result["brackets"] += len(set(values))==1 and isinstance(values[0],float)
            boundaries.append((family,gamma,k,*values))
    return result,boundaries


def compare(pred,runs,details):
    results = {}
    for method in MODELS:
        d,bounds = metrics(pred,runs,method,product(PROFILES,GAMMA))
        results[method] = d
        assert d["n"]==288 and len(bounds)==54
        if details:
            print(method,d)
            if method=="blend":
                for family,gamma in product(PROFILES,GAMMA):
                    r = [runs[family,gamma,a,0] for a in STRENGTHS]
                    common = [pair(x) for x in r]
                    estimates = [pred[family,gamma,a,0]["blend"]["turns"] for a in STRENGTHS]
                    print(family,gamma,
                          " ".join(str(x) if x==y else f"{x}/{y}" for x,y in common),
                          "|"," ".join(estimates))
                for b in bounds:
                    print("brackets",*b)
    return results


def sensitivity(pred,runs,details):
    issues = defaultdict(list)
    classes = defaultdict(set)
    for key,group in runs.items():
        family,gamma,a,mirror = key
        base,fine = pair(group)
        if mirror:
            original = runs[family,gamma,a,0]
            for grid,value in zip(("base","fine"),(base,fine)):
                old = original[grid]
                if not old["resolved"] or value!=-old["turns"]:
                    issues["reflection"].append((key,grid))
            continue
        if base is None or fine is None or base!=fine:
            issues["disagree"].append((key,base,fine))
        else:
            classes[family].add(base)
        for grid,coarser in (("finer",fine),("time",base)):
            if grid in group:
                v = group[grid]
                if not v["resolved"] or v["turns"]!=coarser:
                    issues[grid].append((key,coarser,v["turns"]))
        for model in ("rotor","linear","blend"):
            f = pred[key][model]
            if int(f["turns"])!=nearest(float(f["raw32"])):
                issues["forecast_mesh"].append((key,model))
            if int(f["remote"])!=nearest(float(f["remote32"])):
                issues["remote_mesh"].append((key,model))
    for family,gamma,grid in product(PROFILES,GAMMA,("base","fine")):
        values = [runs[family,gamma,a,0][grid] for a in STRENGTHS]
        for j,(old,new) in enumerate(zip(values,values[1:])):
            if new["turns"]>old["turns"]:
                issues["down"].append((family,gamma,grid,STRENGTHS[j:j+2],old["turns"],new["turns"]))
    if details:
        print("Common windings",dict(classes))
        for name,rows in sorted(issues.items()):
            print(name,len(rows))
            for r in rows:
                print(*r)
    return classes,issues


def conclusions(pred,runs,scores,results,classes,issues):
    assert scores[0][1:]==(.6,.5)
    checks = {"blend":(196,24,113,112),"rotor":(87,4,267,266),
              "linear":(32,0,478,477),"contrast":(0,0,1015,1014),
              "nearest":(161,19,208,207),"interpolate":(159,22,212,211),
              "zero":(74,0,512,513),"three":(47,0,482,481)}
    for model,(hits,brackets,coarse,fine) in checks.items():
        d = results[model]
        assert (d["hit"],d["brackets"],d["error_base"],d["error_fine"])==(hits,brackets,coarse,fine)
    blend = results["blend"]
    assert (blend["far"],blend["nonzero_hit"],blend["nonzero"])==(226,36,85)
    assert min(map(len,classes.values()))==3
    assert issues.keys()=={"disagree","down"}
    assert issues["disagree"]==[(("split",.08,3.95,0),-2,-3)]
    assert Counter(y[2] for y in issues["down"])=={"base":19,"fine":20}
    all_rows = [row for group in runs.values() for row in group.values()]
    assert all(r["resolved"] for r in all_rows)
    assert sum(any(r[k+"_ac_p"]!=r[k+"_bd_p"] for k in ("local","far")) for r in all_rows)==6
    wrong_location = 0
    for key,group in runs.items():
        if key[3]:
            continue
        predicted = pred[key]["blend"]
        if pair(group)==(int(predicted["turns"]),)*2:
            wrong_location += pair(group,True)!=(int(predicted["remote"]),)*2
    assert wrong_location==11


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    groups,pred,scores = forecasts()
    runs = trials(groups)
    results = compare(pred,runs,"--details" in sys.argv)
    classes,issues = sensitivity(pred,runs,"--details" in sys.argv)
    conclusions(pred,runs,scores,results,classes,issues)
    print("83   Verified 756 launches, both triangulations, final windings and all forecasts.",
          results["blend"]["hit"],"of 288 exact matches,",
          results["blend"]["brackets"],"of 54 transition brackets.")
