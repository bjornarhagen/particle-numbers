"""Audit the 92 tables independently of the solver and the forecasting code."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
from functools import lru_cache
from itertools import combinations, product
from math import atan2, comb, isclose, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
CLOCK = np.arange(0.,192.25,.25)
PAIRS = range(4,11)
TARGETS = (7,8,9)
MODELS = ("integrated","half_rate","frozen","zero","empirical","tangent")
READINGS = ("slip",".005",".002",".01","dip25","dip10")


def rows(name):
    path = HERE/(name+".csv")
    if name=="trials86" and not path.exists():
        path = HERE.parent/"86-cones"/"trials.csv"
    with path.open() as f:
        yield from csv.DictReader(f)


def numeric(r):
    return {k:(v if k in ("kind","stage") else float(v) if v else None) for k,v in r.items()}


def same(x,y,tol=1e-9):
    if x is None or y is None:
        assert x is None and y is None,(x,y)
    else:
        assert isclose(x,y,rel_tol=2e-11,abs_tol=tol),(x,y)


def frozen(k):
    """Larger root of the quadratic. Take the second row for the eigenvector."""
    a2 = 1-3*k*k
    b = 1+k*k
    spatial = 1.5*a2*a2/(np.hypot(b,np.sqrt(3.)*a2)+b)
    ratio = 0 if k==0 else (spatial-.5*a2+4*k*k)/(np.sqrt(2*a2)*k)
    return spatial,ratio


def rate(k,gamma):
    a2 = 1-3*k*k
    b = 1+k*k
    mu = 1.5*a2*a2/(np.hypot(b,np.sqrt(3.)*a2)+b)
    return mu/(np.sqrt(mu+gamma**2/4)+gamma/2)


def static(details=False):
    """Direct real discretization without using the two-dimensional invariant space."""
    for k in (-.5,-.35,0.,.2,.44):
        a = sqrt(1-3*k*k)
        expected,p = frozen(k)
        for h in (.2,.1):
            x = h*np.arange(-round(24/h)+1,round(24/h))
            t = np.tanh(a*x/sqrt(2))
            u = np.exp(1j*k*x)*(a*t-1j*sqrt(2)*k)
            v = np.exp(1j*k*x)*(p*t+1j)/np.cosh(a*x/sqrt(2))
            n = len(x)
            M = np.diag(1-abs(u.repeat(2))**2-2*u.view(float)**2-2/h**2)
            for j in (-2,2):
                M += np.diag(np.full(2*n-2,1/h**2),k=j)
            M[::2,1::2] -= np.diag(2*u.real*u.imag)
            M[1::2,::2] -= np.diag(2*u.real*u.imag)
            eigen,modes = np.linalg.eigh(M)
            err = abs(eigen[-1]-expected)
            alignment = abs(v.view(float)@modes[:,-1])/np.linalg.norm(v)
            if h==.1:
                assert err<.001 and alignment>.999
            if details:
                print("Static",k,h,"error",err,"cosine",alignment)


@lru_cache(None)
def input_speed(h,shift,length):
    y = np.arange(-length/2,length/2,h)+shift*h
    # Direct map on the extended ring. Sample a point on the old plateau
    # whenever the new position lies in one of the inserted intervals.
    mapped = np.sign(y)*(abs(y)-np.clip(abs(y)-90,0,(length-256)/2))
    def launch(x):
        def step(center,width,n):
            p = np.clip((x-center)/width+.5,0.,1.)
            return sum(comb(n,j)*p**j*(1-p)**(n-j) for j in range((n+1)//2,n+1))
        return (step(0,4,5)-step(138,144,5),
                .55*step(-7,4,7)+.45*step(7,4,7)-step(128,136,7))
    ref,raw = launch(np.arange(-32,224,h)+shift*h)
    return (launch((mapped+160)%256-32)[1]-raw.mean())*np.sqrt(np.var(ref)/np.var(raw))


@lru_cache(None)
def perturbation(h,shift,seed):
    phases = np.random.default_rng(seed).random(12)*2*pi
    y = np.arange(-128,128,h)+shift*h
    return np.sin(2*pi*np.outer(y,np.arange(1,13))/256+phases).sum(axis=1)/sqrt(6)


def ledger(r):
    h,shift,length = r["h"],r["shift"],r["length"]
    s = r["strength"]*input_speed(h,shift,length)
    if r["seed"]:
        shape = perturbation(h,shift,int(r["seed"]))
        same(r["input_error"],abs(r["eps"])*abs(shape).max(),1e-15)
        s += r["eps"]*shape
    elif r["stage"]=="arithmetic":
        assert r["input_error"]<1e-13
    else:
        assert r["input_error"]==0
    half = 1+.5*r["gamma"]*h*r["ratio"]
    energy = .5*h*np.sum(s**2)
    same(r["energy0"],energy)
    same(r["charge0"],half*h*abs(s.sum()))
    same(r["half0"],energy*half**2)
    assert r["work"]>=0
    assert abs(r["half"]+r["work"]-r["defect"]-r["half0"])<=r["error"]+2e-10


def chord(z,w):
    # High-precision witness for the 1e-8 segment-ambiguity decision.
    with localcontext() as ctx:
        ctx.prec = 70
        x,y,u,v = map(Decimal.from_float,(z.real,z.imag,w.real,w.imag))
        dot = x*u+y*v
        ends = min(x*x+y*y,u*u+v*v)
        if dot>=ends:
            return float(ends.sqrt())
        return float(abs(x*v-y*u)/((x-u)**2+(y-v)**2).sqrt())


def angle(points):
    edges = [a.conjugate()*b for a,b in zip(points,points[1:]+points[:1])]
    total = sum(atan2(z.imag,z.real) for z in edges)/(2*pi)
    same(total,round(total))
    return round(total)


def patch(event):
    z = [complex(event[x+"r"],event[x+"i"]) for x in "abcd"]
    signs = tuple(event[k] for k in ("abc","acd","bcd","bda"))
    bad = min(chord(a,b) for a,b in combinations(z,2))<=1e-8
    assert bad==event["ambiguous"]
    times = [None,None]
    if not bad:
        for j,name in enumerate(("abc","acd","bcd","bda")):
            points = [z["abcd".index(i)] for i in name]
            assert angle(points)==signs[j]
            if signs[j]==1:
                M = np.array([[v.real for v in points],[v.imag for v in points],[1,1,1]])
                weights = np.linalg.solve(M,[0,0,1])
                assert min(weights)>0
                times[j//2] = event["tick"]-1+sum(w for w,i in zip(weights,name) if i in "bc")
        assert any(signs) and sum(signs[:2])==sum(signs[2:])==angle(z)
    return signs,times


def audit_events(r,patches):
    h,d = r["h"],r["ratio"]*r["h"]
    n = round(r["length"]/h)
    changes = []
    remote = []
    counts = Counter()
    seen = set()
    for e in patches:
        j,tick = e["j"],e["tick"]
        assert 0<=j<n and 1<=tick<=round(r["end"]/d)
        assert (j,tick) not in seen
        seen.add((j,tick))
        signs,times = patch(e)
        t = tick*d
        y = (j+r["shift"])*h-r["length"]/2
        inside = y>=-12 and y+h<=12
        changes.append((t,inside,sum(signs[:2])))
        if inside and tick<=round(192/d):
            remote.append(times)
            for j,value in enumerate(signs):
                counts[j//2,value] += 1
    assert r["last"]==max((e["tick"] for e in patches),default=0)
    assert r["ambiguous"]==sum(e["ambiguous"] for e in patches)
    if not r["ambiguous"] and not r["mismatch"]:
        assert sum(w for t,_,w in changes if t<=192)==r["turns192"]
        assert sum(w for _,_,w in changes)==r["turns_end"]
    ok = (r["ambiguous"]==r["mismatch"]==0 and r["error"]<=1e-6 and
          abs(r["max_charge"]-r["charge0"])<=1e-6)
    assert ok==r["resolved"]
    values = tuple(counts[m,s] for m,s in product((0,1),(1,-1)))
    assert values==tuple(r[k] for k in ("pos","neg","bdpos","bdneg"))
    if ok and values==(1,0,1,0):
        assert len(remote)==1
        same(r["t_ac"],remote[0][0]*d)
        same(r["t_bd"],remote[0][1]*d)
        same(r["observed"],np.mean(remote[0])*d)
        assert abs(r["t_ac"]-r["t_bd"])<=d
    else:
        assert r["observed"] is None
    return changes


def mesh_keys():
    main = list(product((.08,),(1/32,1/64,1/128),(.4,.8),(.375,.875)))
    transfer = list(product((.12,),(1/32,1/64,1/128),(.4,.8),(.375,)))
    return set(main+transfer+[(.08,1/256,.8,.375)])


def tables():
    groups = defaultdict(list)
    events = defaultdict(list)
    for row in rows("events"):
        events[int(row["id"])].append(numeric(row))
    for row in rows("trials"):
        r = numeric(row)
        mesh = int(r["mesh"])
        assert r["id"]==100*mesh+len(groups[mesh])
        ledger(r)
        r["changes"] = audit_events(r,events.pop(r["id"],[]))
        groups[mesh].append(r)
    assert not events and set(groups)==set(range(19))
    return groups


def side(r):
    return int(r["pos"]>r["neg"]) if r["resolved"] else None


def searches(groups):
    endpoints = {(r["stage"],float(r["h"]),float(r["ratio"]),float(r["shift"])):float(r["strength"])
                 for r in rows("trials86") if r["stage"] in ("low","high") and int(r["resolved"])}
    results = {}
    todo = mesh_keys()
    for mesh,history in groups.items():
        key, = {tuple(r[k] for k in ("gamma","h","ratio","shift")) for r in history}
        todo.remove(key)
        gamma,h,ratio,shift = key
        control = h<=1/64 and h!=1/256 and ratio==.8 and shift==.375
        extended = control and h==1/128
        low,high = ([endpoints[s,h,ratio,shift] for s in ("low","high")]
                    if gamma==.08 else (5.15,5.95))
        levels = 20 if gamma==.08 else 38
        stream = iter(history)
        a,b = next(stream),next(stream)
        assert a["stage"]=="low" and a["strength"]==low
        assert b["stage"]=="high" and b["strength"]==high
        if (side(a),side(b))!=(0,1):
            assert next(stream,None) is None
            continue
        for j in range(1,levels+1):
            r = next(stream)
            assert r["stage"]=="bisect" and r["iteration"]==j
            assert r["strength"]==(low+high)/2
            if side(r) is None:
                break
            if side(r):
                high = r["strength"]
            else:
                low = r["strength"]
        if side(r) is None:
            assert next(stream,None) is None
            continue
        assert 2.89e-12<high-low<2.93e-12
        center = next(stream)
        midpoint = (low+high)/2
        assert center["stage"]=="center" and center["strength"]==midpoint
        pairs = {}
        for j,sign in product(PAIRS,(-1,1)):
            q = next(stream)
            assert q["stage"]=="pair" and q["delta"]==sign*10.**(-j)
            assert q["strength"]==midpoint+q["delta"]
            pairs[sign*j] = q
        challenges = list(stream)
        expected = set()
        if control:
            box = [0]+[sign*10.**(-j) for j,sign in product((6,8,10),(-1,1))]
            expected.update(("box",d,0,0) for d in box)
            if extended:
                expected.update(("arithmetic",d,0,0) for d in (-1e-10,0,1e-10))
            expected.update(product(("noise",),(-1e-8,0,1e-8),(9201,9202),(-1e-8,1e-8)))
        for u in challenges:
            expected.remove((u["stage"],u["delta"],u["seed"],u["eps"]))
            assert u["strength"]==midpoint+u["delta"]
            if u["stage"] in ("box","arithmetic"):
                assert 0<=u["pre_max"]<=u["max_change"]
                if u["first_change"] is None:
                    assert u["max_change"]==0
                else:
                    assert u["max_change"]>0 and (u["first_change"]>88)==(u["pre_max"]==0)
            if u["stage"]=="box":
                assert u["pre_max"]==0
        assert not expected
        for u in history:
            assert u["end"]==(384 if extended and u["stage"] in ("pair","center") else 192)
            assert u["length"]==(512 if u["stage"]=="box" else 256)
        results[mesh] = dict(key=key,center=center,width=high-low,pairs=pairs,controls=challenges)
    assert not todo
    return results


def traces(results):
    by_id = {g["center"]["id"]:g for g in results.values()}
    records = defaultdict(list)
    for row in rows("trace"):
        records[int(row["id"])].append(row)
    assert records.keys()==by_id.keys()
    for i,table in records.items():
        trial = by_id[i]
        gamma = trial["key"][0]
        columns = {}
        for key in table[0]:
            if key in ("distance","discrepancy","dip"):
                arr = np.vstack([np.fromstring(r[key],sep=" ") for r in table])
                assert arr.shape==(len(CLOCK),7)
                assert np.all(arr[int(key=="discrepancy"):]>=0)
                columns[key] = arr
            elif key!="id":
                columns[key] = np.array([float(r[key]) if r[key] else np.nan for r in table])
        assert np.array_equal(columns["time"],CLOCK)
        norm = columns["norm"]
        assert norm[0]==0 and np.all(norm[1:]>0)
        expected = .5*np.diff(np.stack((np.log(norm[1:-8]),np.log(norm[9:]))),axis=0)[0]
        assert np.allclose(columns["growth"][5:-4],expected,rtol=1e-10,atol=1e-10)
        assert np.allclose(rate(columns["k"],gamma),columns["rate"],rtol=1e-10,atol=1e-10,
                           equal_nan=True)
        trial["trace"] = columns
        anchor = trial["pairs"][6]["observed"]
        for r in trial["controls"]:
            if r["stage"]=="noise":
                estimate = decision = None
                if anchor is not None and anchor>=4:
                    shape = columns["shape"+str(int(r["seed"])-9200)]
                    proj = shape[round(4*(anchor-4))]
                    if np.isfinite(proj):
                        estimate = r["delta"]+proj*r["eps"]
                        if abs(estimate)>100*trial["width"]:
                            decision = int(estimate>0)
                same(estimate,r["projection"],1e-18)
                assert decision==r["predicted"]


def rms(z):
    return np.linalg.norm(z)/sqrt(len(z))


def verify_profile(g,t,channels):
    gamma,h,_,shift = g["key"]
    y = np.linspace(-6.5,6.5,105)+shift*h
    local = abs(y)<=6
    data = g["trace"]
    i = round(4*t)
    u,v,w = [channels[k] for k in ("u","ut","va")]
    va = w[local]
    same(rms(va),data["norm"][i])
    same(rms(v[local])/rms(u[local]),data["speed"][i])
    if t==0:
        assert np.array_equal(u,np.ones_like(u)) and not np.any(w)
        initial = input_speed(h,shift,256)*g["center"]["strength"]
        sampled = initial[np.rint((y+128)/h-shift).astype(int)]
        assert np.max(abs(v-1j*sampled))<1e-10
        return
    for j in (1,2):
        name = f"v{j}"
        if name in channels:
            pj = np.vdot(va,channels[name][local]).real/np.vdot(va,va).real
            same(pj,data[f"shape{j}"][i])
    if not np.isfinite(data["k"][i]):
        return
    # Recover the quadratic vertex and phase from three saved samples.
    j = np.argmin(np.where(abs(y)<=4,abs(u),np.inf))
    z = u[j-1:j+2]
    points = [-.125,0.,.125]
    poly = np.polyfit(points,abs(z)**2,2)
    if poly[0]<1e-6:
        # Text rounding is significant for nearly flat minima.
        return
    offset = -poly[1]/(2*poly[0])
    center = y[j]+offset
    same(center,data["c"][i],2e-5)
    k = -sqrt(max(0.,np.polyval(poly,offset)/2))
    same(k,data["k"][i],1e-7)
    phi = np.angle(-1j*np.polyval(np.polyfit(points,z,2),offset))
    same(abs(np.exp(1j*phi)-np.exp(1j*data["phi"][i])),0,2e-5)
    x = y[local]-center
    a = sqrt(1-3*k*k)
    carrier = np.exp(1j*(phi+k*x))
    s = 1/np.cosh(a*x/sqrt(2))
    p = np.tanh(a*x/sqrt(2))
    profile = carrier*(a*p-1j*sqrt(2)*k)
    zp = 1j*k*profile+carrier*a*a*s*s/sqrt(2)
    mode = carrier*s*(frozen(k)[1]*p+1j)
    zero = 1j*np.exp(1j*phi)/np.cosh(x/sqrt(2))
    current = (u.conj()*np.gradient(u,.125)).imag[local]
    same(rms(current-k*(1-k*k)),data["current"][i],2e-6)
    same(rms(profile-u[local])/rms(u[local]),data["field"][i],5e-5)
    for label,vector in (("mode",mode),("phase",1j*profile),("translation",zp),("zero",zero)):
        cosine = abs(np.vdot(va,vector).real)/np.linalg.norm(va)/np.linalg.norm(vector)
        same(cosine,data[label][i],5e-5)


def profiles(results):
    records = defaultdict(dict)
    for row in rows("profiles"):
        t,i,k = float(row["time"]),int(row["id"]),row["channel"]
        data = np.fromstring(row["values"],sep=" ").view(complex)
        assert data.shape==(105,) and np.isfinite(data).all()
        assert k not in records[i,t]
        records[i,t][k] = data
    for g in results.values():
        for t in range(0,193,4):
            channels = records.pop((g["center"]["id"],t))
            expected = {"u","ut","va"} | ({"v1","v2"} if g["controls"] else set())
            assert channels.keys()==expected
            verify_profile(g,t,channels)
    assert not records


def reading(g,j,kind):
    if not all(g["pairs"][k]["resolved"] for k in (j,-j)):
        return None
    if kind=="slip":
        return g["pairs"][j]["observed"]
    if kind in ("dip25","dip10"):
        x = float(kind[-2:])/100-g["trace"]["dip"][:,j-4]
    else:
        x = g["trace"]["distance"][:,j-4]-float(kind)
    hits = np.flatnonzero(x>=0)
    if len(hits):
        i = hits[0]
        if not i:
            return CLOCK[0]
        return np.interp(0,x[i-1:i+1],CLOCK[i-1:i+1])
    return None


def integral(t0,y,amount,step=.25,logarithmic=False):
    if t0 is None:
        return None
    t = t0
    x = np.interp(t,CLOCK[::round(4*step)],y[::round(4*step)])
    old = 0.
    for k in range(int(t/step)+1,round(192/step)+1):
        time = k*step
        value = y[round(time*4)]
        if not np.isfinite(x+value):
            return None
        gain = log(value/x) if logarithmic else .5*(value+x)*(time-t)
        if old+gain>=amount:
            return t+(time-t)*(amount-old)/gain
        x,t,old = value,time,old+gain
    return None


def forecasts(results):
    expected = {}
    for g in results.values():
        g["forecasts"] = {}
        for kind,j in product(READINGS,(7,8,9,10)):
            expected[g["pairs"][j]["id"],kind] = (g,j)
    for row in rows("forecasts"):
        r = numeric(row)
        kind = r["kind"]
        g,j = expected.pop((r["id"],kind))
        assert r["exponent"]==j and r["anchor_id"]==g["pairs"][6]["id"]
        anchor = reading(g,6,kind)
        same(reading(g,j,kind),r["observed"],1e-7)
        same(anchor,r["anchor"],1e-7)
        if anchor is None:
            assert all(r[k] is None for k in MODELS)
        else:
            amount = log(10**(j-6))
            tr = g["trace"]
            rate0 = np.interp(anchor,CLOCK,tr["rate"])
            same(integral(anchor,tr["rate"],amount),r["integrated"],1e-6)
            same(integral(anchor,tr["rate"],amount,.5),r["half_rate"],1e-6)
            same(integral(anchor,tr["norm"],amount,logarithmic=True),r["tangent"],1e-6)
            same(anchor+amount/rate0 if rate0>0 else None,r["frozen"],1e-6)
            same(anchor+amount/rate(0.,g["key"][0]),r["zero"],1e-6)
            t5 = reading(g,5,kind)
            same((j-5)*anchor-(j-6)*t5 if t5 is not None else None,r["empirical"],1e-6)
        g["forecasts"][kind,j] = r
    assert not expected


def score(g):
    q = g["pairs"]
    t6 = q[6]["observed"]
    tr = g["trace"]
    tests = {}
    def correct(j):
        good = lambda z,zp: z["resolved"] and z["pos"]==zp and z["neg"]==0
        return good(q[j],1) and good(q[-j],0) and q[j]["observed"] is not None
    tests["sides"] = all(correct(j) for j in (6,*TARGETS)) and g["center"]["resolved"]
    for kind in READINGS:
        items = [g["forecasts"][kind,j] for j in TARGETS]
        tests[kind] = all(r["observed"] is not None and r["integrated"] is not None and
                          abs(r["observed"]-r["integrated"])<=1.5 for r in items)
    tests["primary"] = tests["sides"] and tests["slip"]
    tests["stress"] = correct(10)
    measurements = g["measurements"] = {}
    for j in TARGETS:
        t = reading(g,j,".005")
        size = tr["norm"]*10.**(-j)
        sample = (size>=1e-6)&(size<=1e-3)&(CLOCK<=(t or 0.))
        err = np.mean(tr["discrepancy"][sample,j-4]) if sample.any() else np.inf
        measurements[f"fd{j}"] = err
        tests[f"fd{j}"] = err<=.03
    if t6 is None or t6<8 or t6>184:
        tests.update({k:False for k in ("field","current","speed","mode","fixed","growth")})
    else:
        window = abs(CLOCK-t6)<=8
        assert window.sum()>=64
        for k in ("field","current","speed","mode","phase","translation","zero"):
            measurements[k] = np.mean(tr[k][window])
        measurements["drift"] = np.ptp(tr["k"][window])
        measurements["growth"] = np.mean(abs(tr["growth"][window]/tr["rate"][window]-1))
        for k,limit in (("field",.05),("current",.05),("speed",.03),("growth",.1)):
            tests[k] = measurements[k]<=limit
        tests["mode"] = measurements["mode"]>=.95
        tests["fixed"] = measurements["drift"]<=.01
    g["tests"] = tests


def details_for(gamma,series):
    print("Damping",gamma,"meshes",len(series))
    passed = Counter(k for g in series for k,v in g["tests"].items() if v)
    print("Passed",dict(passed))
    for kind in READINGS:
        samples = [g["forecasts"][kind,j] for g in series for j in TARGETS]
        for model in MODELS:
            error = [r[model]-r["observed"] for r in samples
                     if r[model] is not None and r["observed"] is not None]
            if error:
                print(kind,model,len(error),"mean and worst absolute",np.mean(np.abs(error)),
                      np.max(np.abs(error)))
        for j in TARGETS:
            actual = [r["observed"] for r in samples if r["exponent"]==j and r["observed"] is not None]
            if actual:
                print(kind,j,"range",min(actual),max(actual),"spread",np.ptp(actual))
    for g in series:
        values = {k:round(v,6) for k,v in g["measurements"].items()}
        print("Mesh",g["key"],g["center"]["strength"],values)
        for r in g["controls"]:
            print("Challenge",int(r["id"]),r["stage"],r["delta"],r["seed"],r["eps"],
                  r["projection"],r["predicted"],side(r),r["observed"],r["first_change"])


def review(details=False):
    static(details)
    groups = tables()
    results = searches(groups)
    traces(results)
    profiles(results)
    forecasts(results)
    for g in results.values():
        score(g)
    for gamma in (.08,.12):
        series = [g for g in results.values() if g["key"][0]==gamma]
        if details:
            details_for(gamma,series)
    total = sum(map(len,groups.values()))
    passes = sum(g["tests"]["primary"] for g in results.values())
    print("92   Verified",total,"launch records.",passes,"of 19 meshes pass all primary timings.")
    return groups,results


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
