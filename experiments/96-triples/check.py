"""Rebuild opposite-slot families and audit every winding and timing comparison."""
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
GRIDS = {"base":(.125,.1),"fine":(.0625,.05),"finer":(.03125,.025),
         "time":(.0625,.025),"mirror":(.0625,.05),"reverse":(.0625,.05),
         "opposite":(.0625,.05)}
MAIN = ("base","fine","finer")
STRENGTHS = (.4,.7,1.,1.3,1.6,1.9,2.2,2.6)
INPUTS = list(product(range(9),(8,16),("septic","even"),(.06,.16),STRENGTHS))


def read(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def equal(x,y):
    assert isclose(float(x),float(y),abs_tol=1e-9,rel_tol=1e-11),(x,y)


def rotations(x,n):
    return tuple(((x>>k)|(x<<(n-k)))&((1<<n)-1) for k in range(n))


def lag_counts(x,n):
    return tuple((x&other).bit_count() for other in rotations(x,n))


def positions(x,n):
    return tuple(i for i in range(n) if x>>i&1)


def enumerate_pairs(q):
    n = 2*q
    families = defaultdict(list)
    covered = set()
    for half in range(1<<q):
        x = half|((((1<<q)-1)^half)<<q)
        if x in covered:
            continue
        mirror = int(f"{x:0{n}b}"[::-1],2)
        orbit = set(rotations(x,n)+rotations(mirror,n))
        covered |= orbit
        canonical = min(positions(v,n) for v in orbit)
        families[lag_counts(x,n)].append(canonical)
    assert len(covered)==2**q
    return sorted(p for group in families.values() for p in combinations(sorted(group),2))


def seq(s):
    return tuple(map(int,s.split()))


def masks(details=False):
    table = iter(read("masks"))
    answers = []
    for q in range(3,14):
        found = enumerate_pairs(q)
        n = 2*q
        assert len(found)=={12:6,13:3}.get(q,0)
        for a,b in found:
            index = len(answers)
            row = next(table)
            assert index==int(row["pair"]) and n==int(row["n"])
            assert (a,b)==(seq(row["a"]),seq(row["b"]))
            x,y = [sum(1<<i for i in s) for s in (a,b)]
            xx,yy = rotations(x,n),rotations(y,n)
            assert lag_counts(x,n)==lag_counts(y,n)==seq(row["counts"])
            assert x^xx[q]==y^yy[q]==(1<<n)-1
            for i,j in product(range(n),repeat=2):
                # Check each of the eight joint frequencies explicitly.
                for v,w in product((0,1),repeat=2):
                    p = (xx[i] if v else ~xx[i])&(xx[j] if w else ~xx[j])
                    z = (yy[i] if v else ~yy[i])&(yy[j] if w else ~yy[j])
                    assert (x&p).bit_count()==(y&z).bit_count()
                    assert (xx[q]&p).bit_count()==(yy[q]&z).bit_count()
            assert int(row["triples"])==0
            fourth = [(i,j,k) for i,j,k in combinations(range(1,n),3) if
                      (x&xx[i]&xx[j]&xx[k]).bit_count()!=(y&yy[i]&yy[j]&yy[k]).bit_count()]
            assert len(fourth)==int(row["fourth"]) and fourth[0]==seq(row["first"])
            def words(bits,r):
                return sorted(m%2**r for m in bits)
            length = next(r for r in range(1,n+1) if words(xx,r)!=words(yy,r))
            assert length==int(row["word"])
            if details:
                print("Pair",index,n,a,b,"unequal fourth",len(fourth),"shortest word",length)
            answers.append((n,x,y,length))
    assert next(table,None) is None
    assert Counter(r[3] for r in answers)=={4:6,6:3}
    return answers


@lru_cache(None)
def pulse(width,shape,h,reflected):
    power,alpha = (([0,0,0,0,35,-84,70,-20],.25) if shape=="septic" else ([0,0,0,10,-15,6],.5))
    frac = (np.arange(int(width/h))+.375)*h/width
    if reflected:
        frac = 1-frac
    values = np.polynomial.polynomial.polyval(np.minimum(frac/alpha,(1-frac)/(1-alpha)),power)
    x,w = np.polynomial.legendre.leggauss(8)
    bend = np.polynomial.polynomial.polyval((x+1)/2,np.polynomial.polynomial.polyder(power,2))
    curvature = sqrt(np.dot(w,bend*bend)/2*(alpha**-3+(1-alpha)**-3))/width**2
    return values,curvature


def input_check(r,group,grid,patterns):
    pair,width,shape,gamma,strength = INPUTS[group]
    n,x,y,m = patterns[pair]
    assert (int(r["pair"]),int(r["n"]),int(r["width"]),r["pulse"],float(r["gamma"]),
            float(r["strength"]))==(pair,n,width,shape,gamma,strength)
    h,d = GRIDS[grid]
    assert h==float(r["h"]) and d==float(r["dt"])
    mark = r["mark"]
    assert mark in ("A","B") and int(r["mask"])==(x if mark=="A" else y)
    p,curvature = pulse(width,shape,h,grid=="mirror")
    def layout(code):
        mask = np.array([(code>>i)&1 for i in range(n)])
        if grid=="mirror":
            mask = mask[::-1]
        if grid=="opposite":
            mask = 2*mask-1
        return (mask[:,None]*p).ravel()
    a,b = layout(x),layout(y)
    assert np.array_equal(np.sort(a),np.sort(b))
    gain = (-strength if grid=="reverse" else strength)/np.std(a)
    equal(r["mean"],np.mean(a))
    equal(r["gain"],gain)
    equal(r["curvature"],curvature)
    u,v = [gain*(w-np.mean(w)) for w in (a,b)]
    sa,sb = [abs(np.fft.fft(w))**2 for w in (u,v)]
    error = max(abs(sa-sb))/max(sa)
    assert max(float(r["power"]),error)<1e-11
    equal(r["energy0"],.5*n*width*strength**2)
    equal(r["half0"],.5*n*width*strength**2*(1+gamma*d/2)**2)
    equal(r["charge0"],0.)
    assert abs(float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"]))<=float(r["error"])+1e-10
    assert float(r["work"])>=0
    return error


class Record(NamedTuple):
    resolved: bool
    stable: bool
    turns: int
    maximum: int
    changes: dict
    positives: int
    compact: bool


def verify(r,log,saved):
    assert r["id"]==log["id"]==saved["id"]
    h,d = float(r["h"]),float(r["dt"])
    encoded = seq(log["values"])
    assert len(encoded)%5==0
    changes = {}
    last = net = early = maximum = events = 0
    for j in range(0,len(encoded),5):
        k,p,m,q,l = encoded[j:j+5]
        assert last<k<=round(320/d) and min(p,m,q,l)>=0
        if not int(r["bad"]):
            assert p-m==q-l and p+m+q+l>0
        last = k
        if p!=m:
            changes[k] = p-m
        net += p-m
        events += p
        maximum = max(maximum,abs(net))
        if k<=round(120/d):
            early = net
    assert last==int(r["last_tick"])
    if not int(r["bad"]) and not int(r["mismatch"]):
        assert (net,early,maximum)==tuple(int(r[k]) for k in ("turns320","turns120","max_turns"))
    resolved = (int(r["mismatch"])==int(r["bad"])==0 and int(r["angle"])==int(r["turns320"])
                and float(r["error"])<1e-6 and abs(float(r["max_charge"])-float(r["charge0"]))<1e-6)
    assert resolved==int(r["resolved"])
    phase = np.array(seq(saved["phase"]))*1e-8
    assert len(phase)==8*int(r["n"]) and np.max(abs(phase))<=pi+1e-8
    raw = np.diff(phase,append=phase[0])
    compact = float(r["margin"])>1e-8
    if compact:
        assert np.max(abs((raw+pi)%(2*pi)-pi))<=pi/2+2e-8
        assert int(sum(raw<-pi)-sum(raw>pi))==int(r["sparse"])==int(r["angle"])
    stable = resolved and last<=round(120/d) and float(r["late_edge"])>=.7
    return Record(resolved,stable,int(r["turns320"]),maximum,changes,events,compact)


def records(patterns,details):
    data = defaultdict(dict)
    tally = Counter()
    power = 0
    for i,(r,log,phase) in enumerate(zip(read("trials"),read("changes"),read("snapshot"),strict=True)):
        assert int(r["id"])==i
        group,grid = int(r["group"]),r["mesh"]
        assert 0<=group<len(INPUTS) and grid in GRIDS
        discrepancy = input_check(r,group,grid,patterns)
        power = max(power,discrepancy,float(r["power"]))
        z = verify(r,log,phase)
        key = grid,r["mark"]
        assert key not in data[group]
        data[group][key] = z
        tally["unresolved"] += not z.resolved
        tally["sparse misses"] += not z.compact
        tally["low"] += float(r["late_edge"])<.7
        tally["late"] += int(r["last_tick"])*float(r["dt"])>120
        if grid=="opposite":
            tally["opposite with paired changes"] += z.positives>0
            tally["opposite winding"] += z.maximum>0
    assert i+1==8064 and set(data)==set(range(576))
    assert all(set(g)==set(product(GRIDS,"AB")) for g in data.values())
    if details:
        print("Run checks",tally,"maximum relative power discrepancy",power)
    return data,tally


def first(a,b):
    return min((t for t in a.keys()|b.keys() if a.get(t,0)!=b.get(t,0)),default=None)


def comparisons(patterns,data,details):
    stats = defaultdict(Counter)
    times = defaultdict(dict)
    reasons = Counter()
    statuses = {}
    for group,case in enumerate(INPUTS):
        pair,width,pulse,gamma,strength = case
        n,_,_,m = patterns[pair]
        values = data[group]
        answers = {g:tuple(values[g,mark].turns for mark in "AB") for g in GRIDS}
        final = answers["finer"]
        failures = set()
        if any(not z.resolved for z in values.values()):
            failures.add("resolution")
        if any(not z.stable for (grid,_),z in values.items() if grid!="opposite"):
            failures.add("late")
        if any(answers[g]!=final for g in MAIN):
            failures.add("mesh")
        if answers["time"]!=answers["fine"]:
            failures.add("step")
        for grid in ("mirror","reverse"):
            if any(x!=-y for x,y in zip(answers[grid],answers["fine"])):
                failures.add(grid)
        for mark in "AB":
            if values["opposite",mark].maximum:
                failures.add("opposite")
            flip = {k:-w for k,w in values["fine",mark].changes.items()}
            if flip!=values["reverse",mark].changes:
                failures.add("reversal history")
        reasons.update(failures)
        decisive = not failures and final[0]!=final[1]
        statuses[group] = (not failures,decisive,final)
        arrivals = {}
        for grid in MAIN:
            a,b = values[grid,"A"],values[grid,"B"]
            if not (a.resolved and b.resolved):
                continue
            tick = first(a.changes,b.changes)
            h,d = GRIDS[grid]
            bound = (m-2)*width
            safe = int((bound/h-2)//2)
            assert (2*safe+1)*h<bound<=(2*safe+3)*h
            if tick is not None:
                assert tick>safe,(group,grid,tick,safe)
            time = tick*d if tick is not None else None
            arrivals[grid] = time
            times[grid,n,width,pulse,gamma,strength][pair] = time
        labels = ("all",n,("word",m),("pair",pair),("width",width),("strength",strength),pulse,gamma)
        for key in labels:
            count = stats[key]
            count["settings"] += 1
            count["stable"] += not failures
            count["different"] += decisive
            count["ever"] += any(t is not None for t in arrivals.values())
        if details:
            print(group,case,"answers",answers,"first",arrivals,
                  "different",decisive,"failures",sorted(failures))
    order = defaultdict(Counter)
    for (grid,n,*_),arrivals in times.items():
        four,six = ([i for i,(size,_,_,length) in enumerate(patterns) if size==n and length==m]
                    for m in (4,6))
        for p,q in product(four,six):
            if p not in arrivals or q not in arrivals:
                status = "missing"
            elif arrivals[p] is None or arrivals[q] is None:
                status = "censored"
            else:
                status = ("later" if arrivals[q]>arrivals[p] else
                          "earlier" if arrivals[q]<arrivals[p] else "tie")
            order[grid][status] += 1
            order[grid,n][status] += 1
    if details:
        print("Failure types",reasons)
        for label,counts in stats.items():
            print(label,counts)
        for grid,counts in order.items():
            print("Six compared with four",grid,counts)
    return stats,reasons,order,statuses


def review(details=False):
    patterns = masks(details)
    data,tally = records(patterns,details)
    stats,reasons,order,status = comparisons(patterns,data,details)
    print("96   Verified all 8,064 launch records and protected intervals.",
          stats["all"]["different"],"of 576 robust differences.")
    return patterns,data,tally,stats,reasons,order,status


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
