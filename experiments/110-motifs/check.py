"""Verify the masks, event histories, frozen transfers and diagnostic replays."""
from collections import Counter
import csv
from functools import lru_cache
from itertools import product
from math import isclose, pi, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np


HERE = Path(__file__).resolve().parent
MESH = {"base":(.125,.1),"fine":(.0625,.05),"finer":(.03125,.025),"time":(.0625,.025)}
ANCHORS = list(product((4,8),("even","septic"),(.8,1.2,1.6,2.)))
METHODS = ("zero","one","two","replay1","replay2","hold1","hold2","origin")


def data(name):
    with (HERE/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def ints(s):
    return tuple(map(int,s.split()))


def near(x,y):
    assert isclose(float(x),float(y),rel_tol=2e-11,abs_tol=2e-10),(x,y)


def shifts(n,x):
    return [tuple(sorted((j-k)%n for j in x)) for k in x] or [()]


def words(n,x,k):
    return Counter(tuple(int((j+i)%n in x) for i in range(k)) for j in range(n))


def geometry():
    rows = list(data("masks"))
    assert len(rows)==75 and [int(r["mask"]) for r in rows]==list(range(75))
    marks = [ints(r["marks"]) for r in rows]
    library = marks[:63]
    assert library==sorted(set(library),key=lambda x:(len(x),x)) and library[0]==()
    for r,m in zip(rows[:63],library):
        assert r["side"]=="ref" and int(r["n"])==112 and min(shifts(112,m))==m
    used = set()
    seen = set()
    for j,(q,a) in enumerate(product((2,3,4),(20,13))):
        start = 63+2*j
        for idx,side in enumerate("XY",start):
            row = rows[idx]
            assert (int(row["n"]),int(row["q"]),int(row["spacing"]),row["side"])==(160,q,a,side)
            cores = []
            labels = []
            for s,order in ((0,(4,2,1,7)),(a,(7,1,4,2))):
                for k,bits in enumerate(order):
                    label = bits if side=="X" else 7-bits
                    origin = 40*k+s
                    positions = [origin+u for u,bit in zip((0,q,6),format(label,"03b")) if bit=="1"]
                    cores.append((origin,positions))
                    labels.append((origin,label))
            assert ints(row["labels"])==tuple(b for _,b in sorted(labels))
            cores = [p for _,p in sorted(cores)]
            pts = marks[idx]
            assert tuple(sum(cores,[]))==pts and len(set(pts))==12
            canonical = min(shifts(160,pts)+shifts(160,[-x for x in pts]))
            assert canonical not in seen
            seen.add(canonical)
            for tag in ("singles","adjacent"):
                ids = ints(row[tag])
                assert len(ids)==8
                for i,index in enumerate(ids):
                    p = list(cores[i])
                    if tag=="adjacent":
                        p.extend(x+160*(i==7) for x in cores[(i+1)%8])
                    assert min(shifts(112,p))==library[index]
                    used.add(index)
        x,y = marks[start:start+2]
        assert (Counter((i-j)%160 for i in x for j in x)==
                Counter((i-j)%160 for i in y for j in y))
        assert words(160,x,6)==words(160,y,6)
        delta = words(160,x,7)
        delta.subtract(words(160,y,7))
        expected = {}
        for a0,b0,c0 in product((0,1),repeat=3):
            word = [0]*7
            word[0],word[q],word[-1] = a0,b0,c0
            expected[tuple(word)] = 2*(-1)**(3-a0-b0-c0)
        assert delta==Counter(expected)
    assert used==set(range(63))
    # A zero-only patch cannot change winding. Verify the catalog identities
    # at the two longest protected word lengths. Summing suffixes gives
    # every shorter nonempty word as well.
    for i in range(63,75):
        single,adjacent = (ints(rows[i][tag]) for tag in ("singles","adjacent"))
        for k in (int(rows[i]["spacing"])-6,34):
            target = words(160,marks[i],k)
            ref = Counter()
            if k==34:
                for index in adjacent:
                    ref.update(words(112,marks[index],k))
            for index in single:
                if k==34:
                    ref.subtract(words(112,marks[index],k))
                else:
                    ref.update(words(112,marks[index],k))
            del ref[(0,)*k],target[(0,)*k]
            assert ref==target
    return rows,marks


def condition(i):
    width,pulse,A = ANCHORS[i%16]
    return width,pulse,.064 if i>=32 else .06,round(A+.02,2) if 16<=i<32 else A


@lru_cache(None)
def unit(width,pulse,h):
    B = round(width/h)
    x = (np.arange(B)+.5)/B
    alpha = .5 if pulse=="even" else .25
    t = np.where(x<alpha,x/alpha,(1-x)/(1-alpha))
    coefficients = [0,0,0,10,-15,6] if pulse=="even" else [0,0,0,0,35,-84,70,-20]
    v = np.polynomial.polynomial.polyval(t,coefficients)
    mu = 3/40*v.mean()
    return v,mu,sqrt(3/40*np.mean(v**2)-mu*mu)


@lru_cache(None)
def powers(width,pulse,h,x,y):
    v,mu,s = unit(width,pulse,h)
    def field(m):
        return (np.concatenate([v if j in m else v*0 for j in range(160)])-mu)/s
    a,b = field(x),field(y)
    assert np.array_equal(np.sort(a),np.sort(b))
    left,right = (abs(np.fft.fft(r))**2 for r in (a,b))
    return max(abs(left-right))/max(left)


class Record(NamedTuple):
    history: np.ndarray
    resolved: bool
    last: float
    edge: float
    unsigned: bool
    samples: int


def reconstruct(r,log,snap,marks):
    i,m = int(r["setting"]),int(r["mask"])
    h,d = MESH[r["mesh"]]
    width,pulse,gamma,A = condition(i)
    n = 112 if m<63 else 160
    assert (int(r["n"]),int(r["width"]),r["pulse"],float(r["gamma"]),float(r["strength"]))==(
        n,width,pulse,gamma,A)
    assert (float(r["h"]),float(r["dt"]))==(h,d)
    v,mu,sigma = unit(width,pulse,h)
    gain = A/sigma
    near(r["mean"],mu)
    near(r["gain"],gain)
    p = len(marks[m])/n
    energy = .5*n*width*gain**2*(p*np.mean((v-mu)**2)+(1-p)*mu**2)
    charge = abs(n*width*(1+d*gamma/2)*gain*(p*v.mean()-mu))
    near(r["energy0"],energy)
    near(r["half0"],energy*(1+d*gamma/2)**2)
    near(r["charge0"],charge)
    assert float(r["work"])>=0 and float(r["late_edge"])>=0
    residual = float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"])
    assert abs(residual)<=float(r["error"])+1e-9
    ticks = round((120 if m<63 else 320)/d)
    ev = np.array(ints(log["values"]),dtype=int).reshape(-1,5)
    assert np.all((ev[:,0]>0)&(ev[:,0]<=ticks)) and np.all(np.diff(ev[:,0])>0)
    assert np.all(ev[:,1:]>=0) and len(ev)<=int(r["count"])
    signed = ev[:,1]-ev[:,2]
    assert np.array_equal(signed,ev[:,3]-ev[:,4])
    assert int(r["last_tick"])==int(ev[:,0].max(initial=0))
    hist = np.zeros(ticks+1,int)
    hist[ev[:,0]] = signed
    np.cumsum(hist,out=hist)
    assert abs(hist).max()<32000 and hist[-1]==int(r["turns"])
    ok = (int(r["bad"])==int(r["mismatch"])==0 and int(r["angle"])==hist[-1] and
          float(r["error"])<1e-6 and abs(float(r["max_charge"])-float(r["charge0"]))<1e-6)
    assert int(ok)==int(r["resolved"])
    samples = int(r["samples"])
    if m>=63:
        left = m if m%2 else m-1
        assert powers(width,pulse,h,marks[left],marks[left+1])<1e-11 and float(r["power"])<1e-11
        z = np.array(ints(snap["phase"]))*1e-8
        assert samples in (1,2,4,8) and len(z)==n*samples
        if float(r["margin"])>1e-4:
            value = -np.rint(np.diff(np.r_[z,z[0]])/(2*pi)).sum()
            assert value==int(r["sparse"])==hist[-1]
        else:
            assert samples==8
            samples = 0
    else:
        assert samples==0 and snap is None
    return Record(hist.astype(np.int16),ok,d*int(r["last_tick"]),float(r["late_edge"]),
                  not np.array_equal(ev[:,1],ev[:,3]),samples)


def schedule():
    for i in range(16):
        for m in range(63):
            yield i,m,"fine"
    for i,j,mesh,k in product(range(48),range(6),MESH,range(2)):
        yield i,63+2*j+k,mesh
    for i in range(16,48):
        for m in range(63):
            yield i,m,"fine"


def records(marks):
    saved = {}
    terminal = data("snapshot")
    streams = zip(schedule(),data("trials"),data("changes"),strict=True)
    for index,(key,r,log) in enumerate(streams):
        assert index==int(r["id"])==int(log["id"])
        assert key==(int(r["setting"]),int(r["mask"]),r["mesh"])
        snap = next(terminal) if key[1]>=63 else None
        assert snap is None or int(snap["id"])==index
        saved[key] = reconstruct(r,log,snap,marks)
    assert next(terminal,None) is None and len(saved)==5328
    return saved


def predictions(rows,saved):
    forecast = {(int(r["setting"]),int(r["mask"])):r for r in data("forecasts")}
    assert len(forecast)==576
    values = {}
    for i in range(48):
        width,pulse,_,_ = condition(i)
        B = 16*width
        for m in range(63,75):
            q,a = int(rows[m]["q"]),int(rows[m]["spacing"])
            first,second = (a-7)*B//2,33*B//2
            one,two = (ints(rows[m][k]) for k in ("singles","adjacent"))
            source = [saved[i,j,"fine"] for j in one+two]
            valid = all(s.resolved for s in source)
            ref = np.stack([s.history for s in source]).astype(int)
            U = ref[:8].sum(axis=0)
            V = (ref[8:]-ref[:8]).sum(axis=0)
            actual = saved[i,m,"fine"].history
            assert np.array_equal(U[:first+1],actual[:first+1]),(i,m,"one")
            assert np.array_equal(V[:second+1],actual[:second+1]),(i,m,"two")
            if pulse=="even":
                for j in one:
                    if len(ints(rows[j]["marks"]))<3:
                        assert not saved[i,j,"fine"].history.any()
                assert np.all(U%2==0)
                if q==3 or rows[m]["side"]=="Y":
                    assert not U.any()
                if q==4:
                    assert np.array_equal(U,-values[i,m-8][0])
            values[i,m] = U,V,valid
            u,v,ok = values[i%16,m]
            row = forecast[i,m]
            assert int(row["anchor"])==i%16
            assert tuple(int(row[k]) for k in ("one","two","step1","step2","hold1","hold2","resolved"))==(
                u[-1],v[-1],first,second,u[first],v[second],ok)
    return values


def discrepancy(a,b):
    x = np.flatnonzero(a!=b[:len(a)])
    if len(x):
        return int(x[0]),int(a[x[0]]-b[x[0]])
    return None


def outcome(i,m,rows,saved,values):
    width,pulse,_,_ = condition(i)
    a = int(rows[m]["spacing"])
    masks = (m,m+1)
    answers = {}
    for mesh,(h,d) in MESH.items():
        r,s = (saved[i,z,mesh] for z in masks)
        last = round(5*width/(2*h))
        assert np.array_equal(r.history[:last+1],s.history[:last+1])
        answers[mesh] = tuple(int(x.history[-1]) for x in (r,s))
    def stable(case):
        runs = [saved[case,z,mesh] for z in masks for mesh in MESH]
        return all(r.resolved and r.last<=120 and r.edge>=.7 for r in runs) and all(
            len({saved[case,z,mesh].history[-1] for mesh in MESH})==1 for z in masks)
    source = i%16
    est = {"origin":tuple(int(saved[source,z,"fine"].history[-1]) for z in masks),"zero":(0,0)}
    timing = {}
    valid = {k:True for k in METHODS}
    valid["origin"] = stable(source)
    for key,j,column in (("one",source,0),("two",source,1),("replay1",i,0),("replay2",i,1)):
        signals = [values[j,z][column] for z in masks]
        valid[key] = all(values[j,z][2] for z in masks)
        est[key] = tuple(int(v[-1]) for v in signals)
        actual = [saved[i,z,"fine"].history for z in masks]
        timing[key] = tuple(discrepancy(x,y) for x,y in zip(signals,actual))
        timing[key+"gap"] = discrepancy(signals[0]-signals[1],actual[0]-actual[1])
    for key,k in (("hold1",a-7),("hold2",33)):
        est[key] = tuple(int(saved[i,z,"fine"].history[k*8*width]) for z in masks)
    assert (est["one"][0]-est["one"][1])%2==0
    assert (est["replay1"][0]-est["replay1"][1])%2==0
    return dict(stable=stable(i),truth=answers["fine"],answers=answers,estimate=est,
                valid=valid,timing=timing,spacing=a)


def gap(z):
    return z[0]-z[1]


def combine(i,q,left,right):
    # left is uniform, right is alternating.
    width,pulse,gamma,strength = condition(i)
    for key in ("one","replay1"):
        assert left["estimate"][key]==right["estimate"][key]
    return dict(case=i,width=width,pulse=pulse,gamma=gamma,strength=strength,q=q,
                stable=left["stable"] and right["stable"],pairs=(left,right),
                truth=gap(right["truth"])-gap(left["truth"]),
                estimate={k:gap(right["estimate"][k])-gap(left["estimate"][k]) for k in METHODS},
                valid={k:left["valid"][k] and right["valid"][k] for k in METHODS})


def score(group,key,baseline="zero",pair=False):
    counts = Counter()
    extract = gap if pair else lambda x:x
    for row in group:
        counts["N"] += 1
        if not row["stable"]:
            continue
        counts["stable"] += 1
        x = extract(row["truth"])
        counts["nonzero"] += x!=0
        counts["odd"] += abs(x)%2
        if not row["valid"][key]:
            continue
        y = extract(row["estimate"][key])
        counts["correct"] += x==y
        counts["nonzero_hit"] += x!=0 and x==y
        counts["odd_hit"] += x%2!=0 and x==y
        counts["wrong_sign"] += x*y<0
        counts["high"] += y>x
        counts["low"] += y<x
        if pair:
            counts["endpoints"] += row["truth"]==row["estimate"][key]
        if row["valid"][baseline]:
            b = extract(row["estimate"][baseline])
            counts["changed"] += b!=x
            counts["fixed"] += b!=x and x==y
            counts["spoiled"] += b==x and y!=x
    return counts


def summary(groups,saved):
    for title,part in (("anchor",groups[:48]),("strength",groups[48:96]),
                       ("damping",groups[96:]),("both",groups[48:])):
        print(title)
        for method in METHODS:
            print(method,dict(score(part,method,"hold2")))
        for k in range(2):
            pairs = [r["pairs"][k] for r in part]
            for method in METHODS:
                base = "hold1" if method in ("one","replay1") else "hold2"
                print("spacing",(20,13)[k],method,dict(score(pairs,method,base,True)))
    for row in groups:
        for pair in row["pairs"]:
            print("First errors",row["case"],row["q"],pair["spacing"],pair["timing"])
    print("Unsigned differences",sum(r.unsigned for r in saved.values()))
    print("Samples",Counter(r.samples for (i,m,t),r in saved.items() if m>=63))


def verify(details=False):
    csv.field_size_limit(8_000_000)
    rows,marks = geometry()
    saved = records(marks)
    values = predictions(rows,saved)
    groups = []
    for i,q in product(range(48),(2,3,4)):
        m = 63+4*(q-2)
        pairs = [outcome(i,k,rows,saved,values) for k in (m,m+2)]
        groups.append(combine(i,q,*pairs))
    if details:
        summary(groups,saved)
    t = score(groups[48:],"two")
    print("110  Checked 5,328 runs, all protected histories and 576 forecasts.",
          f"Spacing effects correct in {t['correct']}/96 transfer cases.")
    return groups


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    verify("--details" in sys.argv)
