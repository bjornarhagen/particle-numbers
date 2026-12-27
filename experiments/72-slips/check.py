"""Reconstruct both triangulations, local event counts and independent restart energies."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from math import pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
LIMIT = min(256*(1-.9**2)**2/4, sqrt(2)*(.9-.9**3/3))
STRENGTHS = (.6,1.2,1.8,2.4,3.,3.6,4.2,4.8,5.4,6.,7.2,8.4)


def rows(table):
    with (HERE/(table+".csv")).open() as f:
        yield from csv.DictReader(f)


def closest(u, v):
    z = v-u
    p = np.clip(-(u.conjugate()*z).real/np.maximum(1e-300,abs(z)**2),0,1)
    return abs(u+p*z)


def turns(u):
    phase = np.angle(np.roll(u,-1)*np.conj(u)).sum()/(2*pi)
    assert abs(phase-round(phase)) < 1e-9
    return round(phase)


def event(row, h):
    z = np.array([complex(float(row[c+"r"]),float(row[c+"i"])) for c in "abcd"])
    assert np.isfinite(z).all()
    low = min(closest(x,y) for x,y in combinations(z,2))
    assert int(row["ambiguous"]) == (low <= 1e-8)
    tri = tuple(int(row[k]) for k in ("abc","acd","bcd","bda"))
    if low > 1e-8:
        assert any(tri)
        assert tri == tuple(turns(z[idx]) for idx in ([0,1,2],[0,2,3],[1,2,3],[1,3,0]))
        assert sum(tri[:2]) == sum(tri[2:]) == turns(z)
    j = int(row["j"])
    assert 0 <= j < 256/h
    x = (j+.375)*h-32
    return int(row["tick"]), x, tri[:2], tri[2:], low


def check_initial(a):
    h,d = a["h"],a["dt"]
    x = (np.arange(round(256/h))+.375)*h-32
    if a["kind"]=="mirror":
        x = (32-x)%256-32
    s,t = np.clip((x+2)/4,0,1), np.clip((x-66)/144,0,1)
    g = 6*(s**5-t**5)-15*(s**4-t**4)+10*(s**3-t**3)
    energy = .5*256*np.var(g)*a["strength"]**2
    assert abs(energy-a["energy0"]) < 1e-9
    assert abs(energy*(1+.5*d*a["gamma"])**2-a["half0"]) < 1e-9
    assert abs(a["half"]+a["work"]-a["defect"]-a["half0"]) <= a["error"]+1e-10
    assert 0 <= a["error"] < 1e-7 and 0 <= a["max_charge"] < 1e-7


def restart(a, channels):
    h,d = a["h"],a["dt"]
    assert channels.keys() == {"ur","ui","vr","vi"}
    u,v = (channels[k+"r"]+1j*channels[k+"i"] for k in ("u","v"))
    assert u.shape == v.shape == (round(256/h),)
    assert np.isfinite(u+v).all()
    assert turns(u) == a["turns"]
    du = np.roll(u,-1)-u
    vn = np.roll(v,-1)
    kin = h/6*sum(abs(v)**2+(v.conj()*vn).real+abs(vn)**2)
    grad = .5*np.sum(abs(du)**2)/h
    p,q,r = 1-abs(u)**2,-2*(u.conj()*du).real,-abs(du)**2
    pot = h/4*np.sum(p*p+p*q+(q*q+2*p*r)/3+q*r/2+r*r/5)
    assert abs(kin+grad+pot-a["energy"]) < 1e-10
    # Reconstruct the preceding layer from the centered velocity.
    accel = (du-np.roll(du,1))/h**2+p*u-a["gamma"]*v
    old = u-d*v+.5*d*d*accel
    ledger = h*np.sum(.5*abs((u-old)/d)**2+.25*p*(1-abs(old)**2)
                      +.5*(du.conj()*(np.roll(old,-1)-old)).real/h**2)
    assert abs(ledger-a["half"]) < 1e-9
    return min(closest(u,np.roll(u,-1)))


def dips(values, on, off):
    start, stop = [], []
    for tick,value in enumerate(values):
        if len(start)==len(stop):
            if value<=on:
                start.append(tick)
        elif value>=off:
            stop.append(tick)
    return start, stop


def classify(a, trace, events, channels):
    check_initial(a)
    edge = restart(a, channels)
    h,d = a["h"],a["dt"]
    early,end = round(120/d),round(640/d)
    ticks,dip,chord,winding = trace.T
    assert np.array_equal(ticks,np.r_[0:early+1,early+round(4/d):end+1:round(4/d)])
    assert dip[0]==chord[0]==1 and winding[0]==0 and winding[-1]==a["turns"]
    assert abs(edge-chord[-1]) < 1e-9
    assert min(chord)>=0 and max(chord-dip)<=1e-9
    assert 0 <= a["late_min"] <= min(dip[early:])+1e-9
    assert 0 <= a["late_edge"] <= min(chord[early:])+1e-9
    assert len(set((e[0],e[1]) for e in events)) == len(events)
    assert all(0<e[0]<=end for e in events)
    bad = sum(e[-1]<=1e-8 for e in events)
    counts = []
    for side in (2,3):
        shifts = np.zeros(end+1,dtype=int)
        signs = Counter()
        for e in events:
            shifts[e[0]] += sum(e[side])
            signs.update(e[side])
        if not bad:
            assert np.array_equal(np.cumsum(shifts)[ticks.astype(int)],winding)
        counts.append((signs[1],signs[-1]))
    signal = dip[:early+1]
    start,stop = dips(signal,.25,.55)
    n = len(start)
    ndips = [len(dips(signal,on,off)[0]) for on,off in ((.15,.4),(.35,.65))]
    gaps = [i-j for i,j in zip(start[1:],stop)]
    sign = 1 if a["kind"] in ("mirror","reverse") else -1
    single = len(events)==n==len(stop) and all(
        i<=tick<=j and -12<=x<=12-h and
        all(sum(tri)==sign and sum(map(abs,tri))==1 for tri in (ac,bd))
        for i,j,(tick,x,ac,bd,_) in zip(start,stop,events))
    late = (a["late_min"]>.35 and a["late_edge"]>=.7 and
            all(e[0]<=early for e in events) and np.all(winding[early:]==a["turns"]))
    failures = dict(few=n<3, thresholds=ndips!=[n,n], recovery=len(stop)!=n,
                    separation=any(g*d<.5 for g in gaps), correspondence=not single,
                    late=not late, ambiguous=bad>0)
    times = d*np.array(start)
    clock_error = None
    if n>=9:
        period = (times[4]-times[0])/4
        clock_error = max(abs(times[5:9]-times[4]-np.arange(1,5)*period))/period
    return dict(**a, dips=n, alt=ndips, times=times, counts=counts, bad=bad, late=late,
                failed=[key for key,fail in failures.items() if fail], clock_error=clock_error,
                clock=clock_error is not None and clock_error<.1,
                certified=a["energy"]<LIMIT-1e-6)


def results():
    with (HERE/"history.csv").open() as f:
        data = np.loadtxt(f,delimiter=",",skiprows=1)
    trials = list(rows("trials"))
    assert len(trials)==78 and np.isfinite(data).all() and set(data[:,0])==set(range(78))
    channels,patches = defaultdict(dict),defaultdict(list)
    for row in rows("final"):
        sample = channels[int(row["id"])]
        assert row["channel"] not in sample
        sample[row["channel"]] = np.array(list(map(float,row["values"].split())))
    assert channels.keys()==set(range(78))
    for e in rows("events"):
        i = int(e["id"])
        assert 0<=i<78
        patches[i].append(event(e,float(trials[i]["h"])))
    records = {}
    for i,row in enumerate(trials):
        assert int(row["id"])==i
        kind = row.pop("kind")
        a = {k:float(v) for k,v in row.items()}
        assert all(np.isfinite(v) for v in a.values())
        key = a["gamma"],a["strength"],kind,a["h"]
        assert key not in records and a["dt"]==(.025 if kind=="short" else .4*a["h"])
        a["kind"] = kind
        records[key] = classify(a,data[data[:,0]==i,1:],patches[i],channels[i])
    return records


def evaluate(records, details=False):
    groups = {}
    for gamma in (.08,.16):
        for strength in STRENGTHS:
            base = gamma,strength
            tests = [records[(*base,"main",h)] for h in (.25,.125)]
            clock = all(r["clock"] for r in tests)
            controls = []
            if strength in (2.4,4.8,7.2):
                tests += [records[(*base,"fine",.0625)],records[(*base,"short",.125)]]
                controls = [records[(*base,k,.125)] for k in ("reverse","mirror","symmetric")]
            n = tests[0]["dips"]
            stable = all(not r["failed"] and r["dips"]==n for r in tests)
            original = tests[0]["turns"]
            directed = not controls or [r["turns"] for r in controls]==[-original,-original,0]
            groups[base] = stable,directed,all(r["certified"] for r in tests),clock
            if details:
                print(gamma,strength,"estimate",round(strength/(2*pi*gamma)),
                      "stable, directed, certified, clock",groups[base])
                for r in tests+controls:
                    print("%2d %9s  W%3d"%(r["id"],r["kind"],r["turns"]),
                          *r["counts"],r["dips"],r["alt"],round(r["energy"],5),
                          r["failed"],"clock",r["clock_error"])
    return groups


def conclusions(records,groups):
    assert all(not stable and directed and not clock
               for stable,directed,_,clock in groups.values())
    expected = { .08:(0,0,-1,-2,-3,-4,-5,-5,-4,-5,-4,-5),
                 .16:(0,0,-1,-1,-2,-2,-3,-3,-3,-4,-4,-5) }
    certified = Counter()
    for (gamma,strength,kind,h),r in records.items():
        w = expected[gamma][STRENGTHS.index(strength)]
        assert r["turns"]=={"reverse":-w,"mirror":-w,"symmetric":0}.get(kind,w)
        assert not r["bad"] and r["late"]
        if r["certified"]:
            certified[abs(r["turns"])] += 1
        if kind=="main":
            assert abs(w)<round(strength/(2*pi*gamma))
    assert certified=={0:14,1:10,2:10,3:12}
    assert sum(r["counts"][0]!=r["counts"][1] for r in records.values())==9
    example = records[.16,4.8,"main",.125]
    assert np.allclose(example["times"],[2.20,5.05,8.85])
    assert example["counts"]==[(2,5),(2,5)]
    symmetric = records[.16,4.8,"symmetric",.125]
    assert symmetric["dips"]==3 and symmetric["counts"]==[(9,9),(9,9)]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    records = results()
    groups = evaluate(records,"--details" in sys.argv)
    conclusions(records,groups)
    print("72   Verified 78 launches, both diagonals and final fields.",
          sum(a and b for a,b,_,_ in groups.values()),"directed tallies,",
          sum(d for *_,d in groups.values()),"regular clocks,",
          sum(r["certified"] for r in records.values()),"snapshots below energy bound.")
