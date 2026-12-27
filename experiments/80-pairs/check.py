"""Check the ordering rules, time series and pulse symmetries."""
from collections import defaultdict
import csv
from itertools import combinations, product
from math import pi, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def word(index):
    return "".join("p" if index>>j&1 else "m" for j in range(6))


def other_pairings():
    # Encode each historical trigram as three bits, bottom line first.
    upper, lower = (7,4,2,1,0,3,5,6), (7,0,4,3,2,5,1,6)
    order = [word(8*u+l) for u in upper for l in sorted(lower, key=lambda x:x!=u)]
    base = [word(n) for n in range(64)]
    assert len(set(order))==len(set(base))==64

    def swap(w):
        return "".join({"mmp":"mpp","mpp":"mmp"}.get(t,t) for t in (w[:3],w[3:]))

    def grouped(words):
        return {tuple(sorted(pair)) for pair in zip(words[::2],words[1::2],strict=True)}

    def paired(transform):
        return {tuple(sorted((w,transform(w)))) for w in base}

    pairs = dict(received=paired(lambda w:w[::-1] if w[::-1]!=w else flip(w)),mawangdui=grouped(order),
                 swapped=grouped(list(map(swap,order))),complement=paired(flip),
                 reverse_complement=paired(lambda w:flip(w[::-1]) if flip(w[::-1])!=w else flip(w)))
    assert len(pairs["received"]) == 32
    assert all(len(x)==32 for x in pairs.values())
    return order,pairs


def flip(w):
    return "".join("mp"[c=="m"] for c in w)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(a,b,tol=1e-8):
    assert abs(float(a)-b)<tol,(a,b)


def audit(order):
    with (HERE/"series.csv").open() as f:
        assert next(f).strip()=="id,time,q12"
        signals = np.loadtxt(f,delimiter=",").reshape(256,1601,3)
    assert np.isfinite(signals).all()
    assert np.all(signals[:,:,0]==np.arange(256)[:,None])
    assert np.all(signals[:,:,1]==np.arange(0,16001,10))
    rules = read(HERE.parent/"69-memory"/"words.csv")
    refs = {float(r["h"]):r for r in rules if r["word"]=="p"}
    calibration = {}
    with (HERE.parent/"69-memory"/"history.csv").open() as f:
        rows = csv.DictReader(f)
        for row in rows:
            i = int(row["id"])
            if i>1:
                break
            t = int(row["time"])
            if 4000<=t<10000:
                calibration.setdefault(i,[]).append(float(row["q12"]))
    delay = round((sqrt(2)-1)*2*pi/float(refs[.25]["sigma"]),1)
    measured = {}
    for i,(r,signal) in enumerate(zip(read(HERE/"diagrams.csv"),signals,strict=True)):
        h,push = float(r["h"]),float(r["push"])
        w = r["word"]
        sigma = float(refs[h]["sigma"])
        assert int(r["id"])==i and order[int(r["manuscript"])-1]==w
        assert float(r["dt"])==.4*h and float(r["delay"])==delay
        assert float(r["sigma"])==sigma and 0<sigma<float(r["gap"])
        q,d = float(r["q0"]),float(r["balance"])
        assert abs(float(r["qfinal"])+float(r["absorbed"])-q)<d+1e-12
        assert d<1e-7*q and 0<=float(r["jump"])<1e-7*q

        def coefficient(start,y):
            angles = sigma*np.arange(start,start+6000,10)
            A = np.column_stack((np.cos(angles),np.sin(angles)))
            A-=A.mean(axis=0)
            a,b = np.linalg.solve(A.T@A,A.T@(y-y.mean()))
            return complex(a,-b)

        c = coefficient(4000,np.array(calibration[int(h==.125)]))
        close(r["ref_re"],c.real,1e-12)
        close(r["ref_im"],c.imag,1e-12)
        y = signal[1000:1600,2]
        scale = c*(push/.0001)
        z = coefficient(10000,y)/scale
        size = sqrt(2)*np.linalg.norm(y-y.mean())/(sqrt(len(y))*abs(scale))
        expected = 0j
        for sign in w:
            expected = np.exp(1j*sigma*delay)*expected+(1 if sign=="p" else -1)
        for col,val in zip(("re","im","rms","expected_re","expected_im"),
                           (z.real,z.imag,size,expected.real,expected.imag),strict=True):
            close(r[col],val)
        measured[w,h,push] = z,size
    assert set(measured)==set(product(order,(.25,.125),(.0001,.01)))
    return measured


def spectrum(w):
    s = np.array([1 if c=="p" else -1 for c in w])
    return tuple(np.correlate(s,s,"full").tolist())


def compare(values,pairs):
    names = sorted(set(w for w,h,p in values))
    index = {w:i for i,w in enumerate(names)}
    spectra = np.array([[spectrum(a)==spectrum(b) for b in names] for a in names])
    matches = np.zeros((64,64,2,2,2),bool)
    expected = set(product(combinations(names,2),(.25,.125),(.0001,.01)))
    for r in read(HERE/"comparisons.csv"):
        a,b = r["a"],r["b"]
        i,j = index[a],index[b]
        h,p = float(r["h"]),float(r["push"])
        expected.remove(((a,b),h,p))
        for key,group in pairs.items():
            if key!="swapped":
                assert ((a,b) in group)==bool(int(r[key]))
        assert int(r["same_spectrum"])==spectra[i,j]
        (x,s),(y,t) = values[a,h,p],values[b,h,p]
        size = abs(abs(x)-abs(y))
        close(r["magnitude_gap"],size)
        close(r["complex_gap"],abs(x-y))
        close(r["rms_gap"],abs(s-t))
        g,u = int(h==.125),int(p==.01)
        matches[i,j,g,u] = matches[j,i,g,u] = (size<.05,abs(s-t)<.05)
    assert not expected
    return names,spectra,matches


def verify_draws(names,spectra,matches):
    table = {(r["test"],r["category"],int(r["count"])):int(r["frequency"])
             for r in read(HERE/"controls.csv")}
    for n in (5,6,7):
        labels = ["".join(a) for a in product("mp",repeat=n)]
        keys = [spectrum(a) for a in labels]
        assert table.pop(("length","all_equal",n))==sum(a==b for a,b in combinations(keys,2))
        assert table.pop(("length","rule_equal",n))==len(labels)//2
        assert all(spectrum(w)==spectrum(w[::-1] if w!=w[::-1] else flip(w)) for w in labels)
    for seed,label in enumerate(("random","absolute_sum","symmetry"),8001):
        groups = defaultdict(list)
        for i,w in enumerate(names):
            key = (0 if label=="random" else abs(2*w.count("p")-6) if label=="absolute_sum"
                   else min(w,w[::-1],flip(w),flip(w[::-1])))
            groups[key].append(i)
        rng = np.random.default_rng(seed)
        chunks = []
        for group in groups.values():
            chunk = np.tile(group,(10000,1))
            for row in chunk:
                rng.shuffle(row)
            chunks.append(chunk)
        arr = np.hstack(chunks)
        i,j = arr[:,::2],arr[:,1::2]
        exact = spectra[i,j].sum(axis=1)
        repeat = (matches[i,j,0,0,0]&matches[i,j,1,0,0]).sum(axis=1)
        best = np.maximum.reduce([matches[i,j,x,y,z].sum(axis=1) for x,y,z in product(range(2),repeat=3)])
        for metric,x in (("spectrum",exact),("weak_both",repeat),("best",best)):
            frequencies = [table.pop((label,metric,k)) for k in range(33)]
            assert np.array_equal(np.bincount(x,minlength=33),frequencies)
    assert not table


def outcomes(data,group):
    results = []
    for p in (.0001,.01):
        hits = misses = separate = raw = 0
        for a,b in group:
            tests = []
            for h in (.25,.125):
                (x,r),(y,s) = data[a,h,p],data[b,h,p]
                tests.append([abs(abs(x)-abs(y))<.05,abs(x-y)>.2,abs(r-s)<.05])
            u,v,w = np.asarray(tests).all(axis=0)
            hits+=int(u)
            misses+=int(not any(row[0] for row in tests))
            separate+=int(u and v)
            raw+=int(w)
        results.append((hits,misses,separate,raw))
    return results


def check():
    order,pairs = other_pairings()
    values = audit(order)
    verify_draws(*compare(values,pairs))
    result = {k:outcomes(values,group) for k,group in pairs.items()}
    assert result["received"]==[(32,0,30,32),(16,15,16,19)]
    assert result["mawangdui"]==[(5,27,5,2),(2,30,2,2)]
    assert result["swapped"]==[(4,28,4,2),(3,29,3,3)]
    assert result["complement"]==[(32,0,30,32),(6,25,6,7)]
    assert result["reverse_complement"]==[(32,0,30,32),(4,27,4,6)]
    equal = {(a,b) for a,b in combinations(sorted(order),2) if spectrum(a)==spectrum(b)}
    assert equal==pairs["received"]|pairs["complement"]|pairs["reverse_complement"]
    assert len(equal)==80 and equal.isdisjoint(pairs["mawangdui"])
    assert outcomes(values,equal)==[(80,0,78,80),(20,59,20,24)]
    print("80   Verified 256 histories, two pairing constructions and 30,000 shuffles."
          " All 32 received pairs matched at weak strength, 16 at strong on both grids.")


if __name__=="__main__":
    check()
