"""Independent geometry, subset transform, timing and numerical checks."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations, product
from math import isclose, pi, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np


HERE = Path(__file__).resolve().parent
GRIDS = dict(base=(.125,.1),fine=(.0625,.05),finer=(.03125,.025),
             time=(.0625,.025),extra=(.015625,.0125))
NORMAL = tuple(GRIDS)[:4]
CASES = [(2.2,.06)]
for a in (.01,.03,.08):
    CASES.extend((round(2.2+s*a,2),.06) for s in (-1,1))
for g in (.001,.003,.006):
    CASES.extend((2.2,round(.06+s*g,3)) for s in (-1,1))
RULES = tuple("span7 span8 span9 span10 span11 order3 order4 order5".split())


def read(name,prior=False):
    base = HERE.parent/"103-neighborhoods" if prior else HERE
    with (base/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def ints(s):
    return tuple(map(int,s.split()))


def near(x,y):
    assert isclose(float(x),float(y),rel_tol=2e-11,abs_tol=2e-10),(x,y)


def code(x):
    return sum(1<<(26-j) for j in x)


def decode(b):
    return tuple(j for j in range(27) if b&(1<<(26-j)))


def shifts(b):
    ring = b+(b<<27)
    return [(ring>>j)&((1<<27)-1) for j in range(27)]


@lru_cache(None)
def orbit(x):
    return decode(max(shifts(code(x))))


def reflected(x):
    return orbit(tuple((-i)%27 for i in x))


def lags(x):
    return tuple((code(x)&s).bit_count() for s in shifts(code(x)))


def words(x,k):
    return tuple(sorted(b>>(27-k) for b in shifts(code(x))))


def length(x):
    return min(u.bit_length() for u in shifts(code(x)))


def subsets(x):
    return [orbit(s) for n in range(len(x)+1) for s in combinations(x,n)]


class Layout(NamedTuple):
    masks: list
    ids: dict
    spans: np.ndarray
    sizes: np.ndarray
    mirrors: list
    seeds: list
    classes: list
    matches: list
    deps: list
    seen: dict


def geometry():
    inventory = defaultdict(list)
    catalogs = defaultdict(list)
    for extra in combinations(range(1,27),5):
        x = (0,)+extra
        if max(shifts(code(x)))==code(x):
            catalogs[words(x,7)].append(x)
            if x<=reflected(x):
                inventory[lags(x)].append(x)
    pairs = sorted(pair for group in inventory.values() for pair in combinations(group,2))
    assert len(pairs)==189
    wanted = Counter({64*i+4*j+k:2*((i+j+k)%2)-1 for i,j,k in product((0,1),repeat=3)})
    aligned = []
    for x,y in pairs:
        if words(x,6)!=words(y,6):
            continue
        options = []
        for a,b in ((x,y),(reflected(x),reflected(y))):
            delta = Counter(words(a,7))
            delta.subtract(words(b,7))
            if delta==wanted:
                options.append((a,b))
            if {k:-v for k,v in delta.items() if v}==wanted:
                options.append((b,a))
        assert len(options)<=1
        if options:
            aligned.extend(options[0])
    assert len(aligned)==14
    classes = [catalogs[words(x,7)] for x in aligned]
    assert len({x for g in classes for x in g})==sum(map(len,classes))==59
    masks = sorted({t for g in classes for m in g for t in subsets(m)},key=lambda m:(len(m),m))
    ids = {m:i for i,m in enumerate(masks)}
    assert Counter(map(len,masks))=={0:1,1:1,2:13,3:96,4:317,5:260,6:59}
    seen = {}
    for row in read("pairs",True):
        if row["n"]=="27":
            for side in "XY":
                x = orbit(ints(row[side]))
                for sign,m in ((1,x),(-1,reflected(x))):
                    if m in ids:
                        seen[ids[m]] = int(row["pair"]),side,sign
    seeds = [ids[m] for m in aligned]
    assert len(seen)==4 and {seeds.index(i)//2 for i in seen}=={2,4}
    assert aligned[4]==(0,1,6,10,12,19)
    classes = [[ids[m] for m in group] for group in classes]
    matches = []
    for group in classes:
        for i,j in combinations(group,2):
            x,y = masks[i],masks[j]
            k = next(k for k in range(8,28) if words(x,k)!=words(y,k))-1
            matches.append((i,j,k,lags(x)==lags(y)))
    assert [sum(m[2]>=k for m in matches) for k in range(7,12)]==[120,36,12,2,0]
    assert sum(int(m[3]) for m in matches)==2
    spans = np.array(list(map(length,masks)))
    sizes = np.array(list(map(len,masks)))
    assert min(spans[sizes==6])==16
    mirrors = [ids.get(reflected(x),-1) for x in masks]
    deps = []
    for i,(row,x) in enumerate(zip(read("masks"),masks,strict=True)):
        group = next((j for j,g in enumerate(classes) if i in g),-1)
        assert ints(row["marks"])==x
        assert tuple(int(row[k]) for k in ("mask","size","span","mirror","group","seed","seen"))==(
            i,len(x),spans[i],mirrors[i],group,seeds.index(i) if i in seeds else -1,int(i in seen))
        sub = np.array([ids[s] for s in subsets(x)])
        assert len(sub)==2**len(x) and max(sub)==i==sub[-1]
        deps.append(sub)
    return Layout(masks,ids,spans,sizes,mirrors,seeds,classes,matches,deps,seen)


@lru_cache(None)
def unit(h):
    x = (np.arange(round(8/h))+.5)*h/8
    t = 1-abs(2*x-1)
    v = 10*t**3-15*t**4+6*t**5
    mu = 2*v.mean()/9
    return v,mu,sqrt(2*np.mean(v*v)/9-mu*mu)


def spectra(layout):
    for h in {h for h,d in GRIDS.values()}:
        v,mu,sig = unit(h)
        cache = {}
        for m in layout.masks[-59:]:
            p = (np.kron([int(j in m) for j in range(27)],v)-mu)/sig
            assert abs(np.mean(p))<1e-12 and abs(np.mean(p*p)-1)<1e-12
            power = abs(np.fft.fft(p))**2
            ref = cache.setdefault(lags(m),power)
            assert max(abs(ref-power))<1e-11*max(ref)


def schedule(layout):
    for full in (False,True):
        for i,g in product(range(13),GRIDS):
            for j,n in enumerate(layout.sizes):
                if (n==6)==full and (g!="extra" or n in (3,6)):
                    yield i,g,j


class Trial(NamedTuple):
    net: np.ndarray
    ok: bool
    stable: bool
    end: int
    last: float
    alternate: bool
    sparse: bool


def trial(i,g,size,row,events,snap):
    h,d = GRIDS[g]
    A,gamma = CASES[i]
    assert (float(row["h"]),float(row["dt"]),float(row["strength"]),float(row["gamma"]))==(h,d,A,gamma)
    v,mu,sigma = unit(h)
    gain = A/sigma
    p = size/27
    initial = .5*216*gain**2*(p*np.mean((v-mu)**2)+(1-p)*mu*mu)
    charge = 216*gain*(1+d*gamma/2)*abs(p*v.mean()-mu)
    for name,value in (("mean",mu),("gain",gain),("energy0",initial),("charge0",charge),
                       ("half0",initial*(1+d*gamma/2)**2)):
        near(row[name],value)
    residual = float(row["half"])+float(row["work"])-float(row["defect"])-float(row["half0"])
    assert float(row["work"])>=0 and abs(residual)<=float(row["error"])+1e-9
    assert float(row["late_edge"])>=0
    ac,bd = [np.array(ints(events[k]),dtype=np.int32).reshape(-1,3) for k in ("ac","bd_changes")]
    for a in (ac,bd):
        assert np.all(np.diff(a[:,0])>0) and np.all((a[:,0]>0)&(a[:,0]<=round(320/d)))
        assert np.all(a[:,1:]>=0)
    pos = np.searchsorted(ac[:,0],bd[:,0])
    assert np.array_equal(ac[pos,0],bd[:,0])
    assert np.all(ac[pos,1]!=bd[:,1]) and np.array_equal(ac[pos,1]-ac[pos,2],bd[:,1]-bd[:,2])
    assert len(ac)<=int(row["count"]) and int(ac[:,0].max(initial=0))==int(row["last_tick"])
    changes = ac[:,1]-ac[:,2]
    assert int(row["turns120"])==changes[ac[:,0]<=round(120/d)].sum()
    end = int(changes.sum())
    assert int(row["turns"])==end
    ok = (end==int(row["angle"]) and int(row["bad"])==int(row["mismatch"])==0 and
          float(row["error"])<1e-6 and abs(float(row["max_charge"])-float(row["charge0"]))<1e-6)
    assert ok==int(row["resolved"])
    last = int(row["last_tick"])*d
    stable = ok and last<=120 and float(row["late_edge"])>=.7
    sparse = True
    if size==6:
        assert float(row["power"])<1e-11
        z = np.array(ints(snap["phase"]))*1e-8
        assert z.size==216
        sparse = float(row["margin"])>1e-7
        if sparse:
            assert -np.rint(np.diff(np.r_[z,z[0]])/(2*pi)).sum()==int(row["sparse"])==end
    else:
        assert snap is None
    net = np.column_stack((ac[:,0],changes))[changes!=0]
    return Trial(net,ok,stable,end,last,len(bd)>0,sparse)


def records(layout):
    saved = defaultdict(dict)
    snaps = read("snapshot")
    streams = zip(schedule(layout),read("trials"),read("changes"),strict=True)
    for index,((i,g,m),row,log) in enumerate(streams):
        assert index==int(row["id"])==int(log["id"])
        assert (int(row["setting"]),row["mesh"],int(row["mask"]))==(i,g,m)
        snap = next(snaps) if layout.sizes[m]==6 else None
        assert snap is None or int(snap["id"])==index
        saved[i,g][m] = trial(i,g,int(layout.sizes[m]),row,log,snap)
    assert next(snaps,None) is None and sum(map(len,saved.values()))==40859
    prior = {(int(r["pair"]),r["mark"],r["mesh"]):int(r["turns"])
             for r in read("trials",True) if r["setting"]=="10"}
    for j,(pair,side,sign) in layout.seen.items():
        for mesh in NORMAL:
            assert sign*prior[pair,side,mesh]==saved[0,mesh][j].end
    return saved


def timeline(grid,layout,group):
    h,d = GRIDS[grid]
    times = np.array([0,round(19.2/d),round(32/d),round(120/d),round(320/d)],int)
    ticks = np.unique(np.concatenate([times]+[r.net[:,0] for r in group.values()]))
    history = np.zeros((len(layout.masks),len(ticks)),np.int32)
    for i,row in group.items():
        history[i,np.searchsorted(ticks,row.net[:,0])] = row.net[:,1]
    np.cumsum(history,axis=1,out=history)
    for i,row in group.items():
        assert history[i,-1]==row.end
        j = layout.mirrors[i]
        if j!=-1:
            assert j in group and np.array_equal(history[i],-history[j])
        if layout.sizes[i]<=2:
            assert not history[i].any()
    pairs = [(a,b,6) for a,b in zip(layout.seeds[::2],layout.seeds[1::2])]
    for x,y,k in pairs+[(a,b,m) for a,b,m,_ in layout.matches]:
        cut = np.searchsorted(ticks,(k-1)*round(8/h)//2,side="right")
        assert np.array_equal(history[x,:cut],history[y,:cut])
    return ticks,history,np.searchsorted(ticks,times)


def span_transform(grid,layout,ticks,history):
    # Direct alternating sum independent of the recursive driver.
    terms = np.empty_like(history)
    for j,subs in enumerate(layout.deps):
        signs = 1-2*((layout.sizes[j]-layout.sizes[subs])%2)
        terms[j] = signs@history[subs]
        assert np.array_equal(terms[subs].sum(axis=0),history[j])
        if layout.spans[j]>=2:
            bound = (layout.spans[j]-2)*round(8/GRIDS[grid][0])//2
            last = np.searchsorted(ticks,bound,side="right")
            assert not terms[j,:last].any()
    return terms


def nonzero_parts(vector,ids,layout,weights):
    result = []
    for j in sorted(set(ids)):
        coeff = int(vector[j])
        if coeff:
            result.append((layout.masks[j],coeff,*(w[j] for w in weights)))
    return result


def analysis(i,grid,layout,group,forecasts):
    ticks,hist,(_,t7,t11,t120,t320) = timeline(grid,layout,group)
    triple_ids = [layout.ids[orbit(m)] for m in ((0,1,6),(0,4,6),(0,6,7))]
    x,y = layout.seeds[4:6]
    result = dict(end=hist[:,t320].copy(),hold7=hist[:,t7].copy(),hold11=hist[:,t11].copy(),
                  valid=np.zeros(len(hist),bool),pred={},parts={})
    result["triple"] = hist[triple_ids][:,[t11,t120,t320]].astype(int)
    result["key"] = (int(hist[x,-1]),int(hist[y,-1]))
    result["last"] = tuple(group[j].last for j in (x,y))
    if grid=="extra":
        return result
    terms = span_transform(grid,layout,ticks,hist)
    weights = [Counter(map(int,layout.deps[z])) for z in (x,y)]
    all_ids = set(weights[0])|set(weights[1])
    for label,t in ((32,t11),(120,t120),(320,t320)):
        result["parts"][label] = nonzero_parts(terms[:,t],all_ids,layout,weights)
    for key,j in zip(("short","eight"),triple_ids[1:]):
        changes = np.where(np.diff(hist[j]))[0]+1
        result[key] = [(round(float(ticks[k]*GRIDS[grid][1]),5),int(hist[j,k])) for k in changes]
    delta = hist[x]-hist[y]
    residual = delta-hist[triple_ids[1]]+hist[triple_ids[2]]
    for key,signal in (("residual",residual),("gap",delta)):
        changes = np.where(np.diff(signal))[0]+1
        result[key] = [(round(float(ticks[k]*GRIDS[grid][1]),5),int(signal[k])) for k in changes]
    for j in range(len(hist)-59,len(hist)):
        ids = layout.deps[j][:-1]
        v = terms[ids,t120]
        preds = [v[layout.spans[ids]<=k].sum() for k in range(7,12)]
        preds.extend(v[layout.sizes[ids]<=k].sum() for k in (3,4,5))
        ok = all(group[k].ok for k in ids)
        row = next(forecasts)
        assert (int(row["setting"]),row["mesh"],int(row["mask"]))==(i,grid,j)
        assert tuple(int(row[key]) for key in RULES)==tuple(preds)
        assert ok==int(row["resolved"])
        result["valid"][j] = ok
        result["pred"][j] = dict(zip(RULES,map(int,preds),strict=True))
    for a,b in zip(layout.seeds[::2],layout.seeds[1::2]):
        pred = result["pred"][a]["span7"]-result["pred"][b]["span7"]
        assert pred==hist[triple_ids[1],t120]
    return result


def diff(x):
    return x[0]-x[1]


def comparison(i,x,y,saved,waves):
    end = {}
    for grid in GRIDS:
        end[grid] = tuple(saved[i,grid][k].end for k in (x,y))
    ok = all(saved[i,g][k].stable for k in (x,y) for g in GRIDS)
    stable = ok and len(set(end.values()))==1
    middle = waves[i,"fine"]
    predictions = {key:tuple(int(middle[key][k]) for k in (x,y)) for key in ("hold7","hold11")}
    predictions.update(zero=(0,0),fixed=(0,1))
    agree = {}
    for rule in RULES:
        outputs = [tuple(waves[i,g]["pred"][k][rule] for k in (x,y)) for g in NORMAL]
        predictions[rule] = outputs[1]
        agree[rule] = len(set(outputs))==1
    return dict(setting=i,x=x,y=y,stable=stable,answers=end,truth=end["fine"],estimate=predictions,
                valid=all(middle["valid"][k] for k in (x,y)),agree=agree)


def score(rows,rule):
    counts = Counter()
    for r in rows:
        counts["total"] += 1
        if not r["stable"]:
            continue
        counts["stable"] += 1
        target = diff(r["truth"])
        early = diff(r["estimate"]["hold11"])
        counts["changed"] += target!=early
        counts["nonzero"] += target!=0
        if rule in RULES and not r["valid"]:
            continue
        value = diff(r["estimate"][rule])
        counts["hit"] += value==target
        counts["both"] += r["estimate"][rule]==r["truth"]
        counts["nonzero_hit"] += target!=0 and target==value
        counts["low"] += value<target
        counts["high"] += value>target
        counts["opposite"] += value*target<0
        counts["fixed"] += target!=early and target==value
        counts["spoiled"] += target==early and target!=value
    counts["agreement"] = sum(r["agree"].get(rule,False) for r in rows)
    return counts


def summary(layout,saved,waves,aligned,relocations):
    print("Unresolved, late failure, unsigned changes, sparse failure",
          tuple(sum(test(v) for group in saved.values() for v in group.values())
                for test in (lambda r:not r.ok,lambda r:not r.stable,lambda r:r.alternate,lambda r:not r.sparse)))
    for name,sub in (("new",[r for r in aligned if r["pair"] not in (2,4)]),
                     ("sparse",[r for r in aligned if r["pair"]==2]),
                     ("control",[r for r in aligned if r["pair"]==4]),
                     ("same words",relocations)):
        for rule in ("zero","fixed","hold7","hold11",*RULES):
            print(name,rule,dict(score(sub,rule)))
    for i in range(13):
        for grid in GRIDS:
            w = waves[i,grid]
            print(i,grid,w["key"],w["triple"].tolist(),w["last"])
            if i==0 or grid=="fine":
                print("Terms",w["parts"])
    for k in range(7,11):
        same = [r for r in relocations if r["k"]>=k]
        print("Matching through",k,dict(score(same,"zero")))
    for row in relocations:
        if row["stable"] and diff(row["truth"]) and (row["k"]>=9 or row["lags"]):
            print("Counterexample",row["setting"],row["x"],row["y"],row["k"],row["lags"],row["truth"])


def verify(details=False):
    csv.field_size_limit(8_000_000)
    layout = geometry()
    spectra(layout)
    saved = records(layout)
    forecasts = read("forecasts")
    waves = {}
    for i,g in product(range(13),GRIDS):
        waves[i,g] = analysis(i,g,layout,saved[i,g],forecasts)
    assert next(forecasts,None) is None
    aligned,relocations = [],[]
    for i in range(13):
        for j,(x,y) in enumerate(zip(layout.seeds[::2],layout.seeds[1::2])):
            aligned.append(dict(pair=j,**comparison(i,x,y,saved,waves)))
        for x,y,k,lags_match in layout.matches:
            row = comparison(i,x,y,saved,waves)
            assert all(diff(row["estimate"][f"span{b}"])==0 for b in range(7,k+1))
            relocations.append(dict(k=k,lags=lags_match,**row))
    if details:
        summary(layout,saved,waves,aligned,relocations)
    test = score([r for r in aligned if r["pair"] not in (2,4)],"span7")
    print("111  Verified 40,859 histories, closure of the subset sums and 3,068 forecasts.",
          f"Seven-slot rule correct on {test['hit']}/65 new signed differences.")
    return layout,saved,waves,aligned,relocations


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    verify("--details" in sys.argv)
