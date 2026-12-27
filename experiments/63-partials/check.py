"""Cross-check the string motion, all original frequency pairs and both scan controls."""
from collections import defaultdict
import csv
from itertools import combinations, product
import math
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
TARGETS={"octave":(2,1,12),"fifth":(3,2,7),"third":(5,4,4)}


def rows(name,source=None):
    path=HERE/name
    if source and not path.is_file():
        path=HERE.parent/source/name
    with path.open() as f:
        for r in csv.DictReader(f):
            yield {k:v if k in ("source","interval","tuning","nearest","control")
                   else float(v) if v else None for k,v in r.items()}


def close(a,b):
    assert math.isclose(a,b,abs_tol=1e-9,rel_tol=1e-10),(a,b)


def strings():
    expected=set(product(TARGETS,("simple","equal"),((1,0),(12,0),(12,.0004))))
    largest=0
    for r in rows("beats.csv"):
        count,B=r["count"],r["B"]
        expected.remove((r["interval"],r["tuning"],(count,B)))
        p,q,n=TARGETS[r["interval"]]
        assert (p,q,n)==(r["p"],r["q"],r["steps"]) and r["lower"]==220
        close(r["upper"],220*(p/q if r["tuning"]=="simple" else 2**(n/12)))
        for which,j in (("lower",p),("upper",q)):
            height=0
            if j<=count:
                # Independent quadrature of a unit tent with peak at .11.
                x=np.arange(100001)/100000
                tent=np.minimum(x/.11,(1-x)/.89)
                height=abs(2*np.sum(tent*np.sin(np.pi*j*x))/100000*math.sin(math.pi*j/8))
                rate=r[which]*math.sqrt((j*j+B*j**4)/(1+B))
                close(rate,r[which+"_partial"])
            else:
                assert r[which+"_partial"] is None
            close(r[which+"_amplitude"],height)
        if count==1:
            assert r["predicted"] is r["measured"] is None
            continue
        beat=abs(r["lower_partial"]-r["upper_partial"])
        close(beat,r["predicted"])
        largest=max(largest,abs(beat-r["measured"]))
        assert (beat==0)==(B==0 and (r["tuning"]=="simple" or p==2))
        assert (beat==0)==(r["measured"]==0)
    assert not expected and largest<.01
    return largest


def comparisons():
    data=defaultdict(dict)
    for r in rows("modes.csv","37-spectrum"):
        if r["frequency"]:
            data["mode",r["h"],r["width"],r["dt"]][r["w"]]=r["frequency"]
    primary=data["mode",1/32,128,.0125]
    assert len(primary)==9
    for r in rows("trials.csv","38-ringing"):
        if r["w"] in primary and r["kick"]==.0002:
            data["trace",r["h"],r["width"],r["dt"]][r["w"]]=r["frequency12"]
    expected={(key,pair) for key,x in data.items() for pair in combinations(sorted(x),2)}
    found=[]
    for r in rows("comparisons.csv"):
        key=tuple(r[k] for k in ("source","h","width","dt"))
        u,v=r["w_lower"],r["w_upper"]
        expected.remove((key,tuple(sorted((u,v)))))
        low,high=data[key][u],data[key][v]
        assert low<high and (low,high)==(r["lower"],r["upper"])
        close(high/low,r["ratio"])
        close(r["cents"],1200*math.log(high/low,2))
        offsets={name:1200*math.log2(q*high/(p*low)) for name,(p,q,_) in TARGETS.items()}
        name=min(offsets,key=lambda k:abs(offsets[k]))
        assert r["nearest"]==name
        close(r["delta"],offsets[name])
        p,q,_=TARGETS[name]
        mismatch=abs(p*low-q*high)
        close(r["mismatch"],mismatch)
        assert r["match"]==(abs(offsets[name])<=5)
        if r["match"]:
            found.append(r)
        if key[0]=="trace":
            close(r["cycles"],mismatch*16000/math.tau)
            if (u,v)==(.984,.978):
                assert key[1:]==(.25,320,.1) and -7.19<r["delta"]<-7.18 and r["cycles"]<.47
        else:
            assert r["cycles"] is None
    assert not expected and len(found)==7
    assert all((r["source"],r["w_lower"],r["w_upper"],r["nearest"])==
               ("mode",.984,.978,"fifth") for r in found)
    return primary


def controls(primary):
    w=np.array(sorted(primary))
    f=np.array([primary[x] for x in w])
    rng=np.random.Generator(np.random.PCG64(63))
    u=rng.random((10000,9))
    lo=w-np.r_[0,np.diff(w)]/2
    hi=w+np.r_[np.diff(w),0]/2
    positions=lo+(hi-lo)*u
    i=np.clip(np.searchsorted(w,positions)-1,0,7)
    weight=(positions-w[i])/(w[i+1]-w[i])
    samples=f[i]*(f[i+1]/f[i])**weight
    shifts=(np.arange(10000)-4999.5)/50
    checks={}
    for name,freq,move in (("jitter",samples,0.),("shift",f[None,:],shifts)):
        best=np.full(10000,np.inf)
        counts=np.zeros(10000)
        for j,k in combinations(range(9),2):
            error=np.minimum.reduce([abs(1200*np.log2(q*freq[:,j]/(p*freq[:,k]))-move)
                                     for p,q,_ in TARGETS.values()])
            best=np.minimum(best,error)
            counts+=error<=5
        for j in range(10000):
            checks[name,j]=counts[j],best[j]
    hits=defaultdict(int)
    for r in rows("nulls.csv"):
        name,j=r["control"],r["index"]
        count,closest=checks.pop((name,j))
        if name=="shift":
            close(r["shift"],shifts[int(j)])
        else:
            assert r["shift"] is None
        assert count==r["matches"]
        close(closest,r["closest"])
        hits[name]+=int(count>=1)
    assert not checks
    assert hits=={"jitter":4320,"shift":4844}
    return hits


def check():
    error=strings()
    hits=controls(comparisons())
    print(f"63   Verified all 18 string controls (max beat error {error:.5f} Hz) and the cloud scan."
          f" At least one match in {hits['jitter']} jitters and {hits['shift']} shifts out of 10000.")


if __name__=="__main__":
    check()
