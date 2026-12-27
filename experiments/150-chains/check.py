"""Check the open-sector and energy bounds. Add --replay to audit the two new launches."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
source = HERE.parent/"146-rebound"/"check.py"
if not source.is_file():
    source = HERE/"check146.py"
spec = importlib.util.spec_from_file_location("check146",source)
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
lib.HERE = lib.wave.HERE = HERE
table = lib.table
h,d,gamma,Z = lib.wave.H,lib.wave.D,lib.wave.G,lib.wave.Z
e = F(1,Z)
STARTS = {"A":(40,(0,13,26)),"B":(41,(0,13,27)), "g13":(13,(0,)), "g14":(14,(0,))}


def comparison():
    lib.transfer_bound()
    left = 128*(-2*13+6)+127
    right = 128*2*13
    distance = min(448-left,right-448)
    assert distance==2880
    assert F(1289,711)**3000*F(2,2**distance)<F(1,2**300)
    assert F(63,16)**2>15 and F(63,16)+F(1,2**300)<4
    assert e/2+F(1,2**80)+F(1,2**300)<F(7,10)*e
    assert 2*F(7,10)**2<1
    assert e+F(1,2**80)+F(1,2**300)<2*e


def squared(a):
    return a[0]**2+a[1]**2


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def plus(a,b):
    return a[0]+b[0],a[1]+b[1]


def chord(p,q):
    delta = diff(q,p)
    n = squared(delta)
    t = -(p[0]*delta[0]+p[1]*delta[1])
    if t<=0:
        return F(squared(p))
    if t>=n:
        return F(squared(q))
    return squared(p)-F(t*t,n)


def energy(row,u,v):
    # Independent midpoint identity from 115, now on an open piece.
    dt = list(map(diff,u,v))
    twice = list(map(plus,u,v))
    K = sum(map(squared,dt[:-1]))
    G = sum(squared(diff(q,p)) for p,q in zip(twice,twice[1:]))
    J = sum(squared(diff(q,p)) for p,q in zip(dt,dt[1:]))
    P = sum((Z**2-x*z-y*w)**2+(x*w-y*z)**2
            for (x,y),(z,w) in zip(u[:-1],v[:-1],strict=True))
    center = h*((2-d*d)*K/(d*d)+F(P,Z*Z))/(4*Z*Z)+F(G-J,8*Z*Z)/h
    assert center==F(row["center"])
    caps = (max(map(squared,u+v)),max(map(squared,dt)),
            max(squared(diff(b,a)) for layer in (u,v) for a,b in zip(layer,layer[1:])))
    units = [int(row[k+"_units"]) for k in "ADX"]
    for val,sq in zip(units,caps,strict=True):
        assert val>=0 and val*val>=sq and (val==0 or (val-1)**2<sq)
    A,D,X = [v*e for v in units]
    delta = (A+e)**2-A*A
    error = (len(u)-1)*h*((D*2*e+2*e*e)/d**2 + (X*2*e+2*e*e)/h**2
                            +delta*(2+2*A*A+delta)/4)
    assert error==F(row["error"])
    low = min(chord(p,q) for p,q in zip(u,u[1:]))
    r = int(row["low_units"])
    assert r>=0 and r*r<=low<(r+1)**2
    return center,error,(r-1)*e


def piece(rows,n,start,width):
    left = start*128+448
    right = left+width*128
    events = {}
    for (t,j),pair in rows.items():
        if j<left:
            j += n*128
        if left<=j<right:
            events[t,j-left] = pair
    return events


def matches(actual,predicted,g,shift):
    hits = 0
    for (t,j),pair in predicted.items():
        got = actual.get((t,(j+shift)%(g*128)),(0,0))
        hits += min(pair[0],got[0])+min(pair[1],got[1])
    return hits


def count(row,actual,predicted,g,ref):
    p,n = (sum(pair[k] for pair in actual.values()) for k in (0,1))
    shared = matches(actual,predicted,g,0)
    shifted = matches(actual,predicted,g,128)
    missing = sum(map(sum,predicted.values()))-shared
    extra = p+n-shared
    signed = Counter()
    for (t,j),(x,y) in actual.items():
        signed[t] += x-y
    errors = total = 0
    for i,u in enumerate(ref):
        total += signed[i]
        errors += total!=u-int(g==13 and i>=1593)
    cols = "positive negative missing extra shifted_hits wrong_ticks final"
    assert [int(row[k]) for k in cols.split()]==[p,n,missing,extra,shifted,errors,total]
    return total


def labels(start,n,starts):
    gaps = [j-i for i,j in zip(starts,starts[1:]+(n,),strict=True)]
    i = starts.index(start)
    return gaps[i-1],gaps[i],gaps[(i+1)%len(gaps)]


def segments(events,details):
    base = lib.archived("124-triples",27,"026")[0]
    caps = [int(row["peak_cap"]) for row in table("trials")]
    for g in (13,14):
        name = f"g{g}"
        _,events[name],cap = lib.archived("139-contact",g,name)
        caps.append(cap)
    assert len(caps)==4
    transferable = max(caps)<=15*65536
    rows = list(table("sectors"))
    assert len(rows)==8
    entries = {(row["case"],int(row["start"])):row for row in rows}
    energies = {}
    for case,(n,starts) in STARTS.items():
        source = None if len(starts)==3 else "139-contact"
        layers = [q for q in table("states",source) if q["case"]==case]
        states = {q["side"]:list(zip(map(int,q["real"].split()),map(int,q["imag"].split()),
                                      strict=True)) for q in layers}
        assert len(layers)==2 and all(len(u)==n*128 for u in states.values())
        total = 0
        for start in starts:
            q = entries[case,start]
            key = labels(start,n,starts)
            assert tuple(int(q[k]) for k in "agb")==key
            g = key[1]
            ref = piece(events[f"g{g}"],g,0,g)
            actual = piece(events[case],n,start,g)
            w = count(q,actual,ref,g,base)
            transferable &= w==int(g==14)
            def select(layer):
                i = start*128+448
                return (states[layer]*2)[i:i+g*128+1]
            u,v = select("current"),select("old")
            assert len(u)==len(v)==g*128+1
            energies[key] = energy(q,u,v)
            total += energies[key][0]
        trial, = [r for r in table("trials",source) if r["case"]==case]
        assert total==F(trial["energy"])
    assert len(energies)==8
    if details:
        print("sector totals",{k:sum(int(q[k]) for q in rows) for k in
              ("positive","negative","missing","extra","shifted_hits","wrong_ticks")})
        for word in ("SSLL","SLSL"):
            values = [energies[triple] for triple in triples(word)]
            center = sum(v[0] for v in values)
            error = sum(v[1] for v in values)
            print(word,float(center-error),float(center+error))
    return energies,transferable


def triples(word):
    a = tuple(13+(c=="L") for c in word)
    return zip((a[-1],)+a[:-1],a,a[1:]+(a[0],),strict=True)


def by_runs(weights):
    @lru_cache(None)
    def run(g,n,r):
        other = 27-g
        # r runs of g, n positions in all, s singleton runs.
        values = []
        for s in range(r+1):
            if not (n==r==s or (s<r and n>=s+2*(r-s))):
                continue
            values.append(s*weights[other,g,other]+(n-2*r+s)*weights[g,g,g]
                          +(r-s)*(weights[other,g,g]+weights[g,g,other]))
        return max(values)
    def best(k,m):
        if m in (0,k):
            return k*weights[(13+int(m==k),)*3]
        return max(run(13,k-m,r)+run(14,m,r) for r in range(1,min(k-m,m)+1))
    return best


def check_boundaries(entries,details):
    weights = {key:center+error for key,(center,error,low) in entries.items()}
    radius = min(F(1,2),min(low for center,error,low in entries.values()))
    best = by_runs(weights)
    rows = iter(table("bounds"))
    failures = []
    counts = Counter()
    for k in range(1,33):
        for m in range(k+1):
            row = next(rows)
            assert (int(row["k"]),int(row["m"]))==(k,m)
            word = row["word"]
            assert word.count("L")==m and word.count("S")==k-m and len(word)==k
            peak = best(k,m)
            assert peak==sum(weights[key] for key in triples(word))==F(row["H"])
            assert F(row["lower"])==radius
            numeric = {**row,**{c:F(row[c]) for c in ("H","lower","S1")}}
            proof = lib.wave.proof.audit(numeric,8*(13*k+m),h,d,gamma,m,peak,radius)
            counts[proof] += 1
            if not any(proof):
                failures.append((k,m))
    assert next(rows,None) is None
    if details:
        print("direct, midpoint",dict(counts),"first misses",failures[:8])


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    lib.shape.check_pi()
    comparison()
    rings = {name:(n,tuple(i+j for i in starts for j in (0,2,6)))
             for name,(n,starts) in STARTS.items() if len(starts)>1}
    _,events = lib.trajectories("150",rings,replay,details)
    if len(events)!=len(rings):
        assert not list(table("sectors")) and not list(table("bounds"))
        print("150 incomplete trajectories")
        return
    entries,ok = segments(events,details)
    if ok:
        check_boundaries(entries,details)
        print("150 verified 8 open sectors and 560 worst-order energy tests",
              "with new replays" if replay else "conditional on recorded trajectories")
    else:
        assert not list(table("bounds"))
        print("150 transfer or terminal formula unavailable")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
