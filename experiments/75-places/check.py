"""Check finite expansions, geometry and forecasts without importing the driver."""
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import product
from math import dist, e, factorial, prod, remainder, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def close(a,b,tol=1e-8):
    assert abs(float(a)-b)<tol,(a,b)


def value(rule,digits):
    if rule=="phi":
        # Horner evaluation in the exact basis (1,phi). Multiplication
        # by 1/phi sends (a,b) to (b-a,a).
        a,b = 0,0
        for d in digits[::-1]:
            a += int(d)
            a,b = b-a,a
        if "1" in digits:
            assert b!=0
        return a+b*(1+sqrt(5))/2
    x = Fraction(0)
    for d,base in zip(digits.split()[::-1],rule.split()[::-1],strict=True):
        assert 0<=int(d)<int(base)
        x = (int(d)+x)/int(base)
    return x


def books():
    plans = {("factorial",factorial(n)):" ".join(map(str,range(2,n+1))) for n in range(2,9)}
    for n in (7,10):
        plans["binary",2**n]=" ".join(["2"]*n)
    for n,rule in ((21,"3 7"),(144,"2 3 4 6"),(987,"3 7 47")):
        plans["mixed",n]=rule
        plans["phi",n]="phi"
    lists = {}
    for r in read(HERE/"codebooks.csv"):
        n,d = int(r["capacity"]),int(r["places"])
        key = (r["family"],n)
        rule = plans.pop(key)
        assert rule==r["bases"]
        if rule=="phi":
            labels = ["".join(x) for x in product("01",repeat=d) if "11" not in "".join(x)]
            x = sorted(value(rule,s) for s in labels)
            assert len(x)==n and x[0]==0 and x[-1]<1
            f,g = 0,1
            for _ in range(d):
                f,g = g,f+g
            phi = (1+sqrt(5))/2
            gaps = [phi**(-d-1)]*f+[phi**(-d)]*g
            assert f+g==n
            assert np.max(abs(np.sort(np.diff(x+[1.]))-gaps))<1e-11
        else:
            assert prod(map(int,rule.split()))==n and d==len(rule.split())
            x = [j/n for j in range(n)]
            gaps = [1/n]*n
        close(r["min_gap"],min(gaps)*360)
        close(r["max_gap"],max(gaps)*360)
        close(r["rms_uniform"],360*sqrt(sum(g**3 for g in gaps)/12))
        # Count regular test points directly inside the two halves of each gap.
        points = (np.arange(65536)+.5)/65536
        a = np.array(x+[1])
        near = np.searchsorted((a[1:]+a[:-1])/2,points)
        close(r["rms_midpoints"],360*np.linalg.norm(points-a[near])/256)
        lists[key] = rule,d,x
    assert not plans
    return lists


def decode(r,lists):
    rule,d,x = lists[r["family"],int(r["capacity"])]
    assert d==int(r["places"])
    label = r["digits"]
    if rule=="phi":
        assert set(label)<={"0","1"} and "11" not in label and len(label)==d
    return value(rule,label),x


def nearest(x,target):
    discrepancy = [abs(remainder(v-target,1)) for v in x]
    best = min(discrepancy)
    return next(u for u,d in zip(x,discrepancy) if d<=best+1e-13)


def errors(step,directions):
    return [360*abs(remainder(float(x)-i*float(step),1)) for i,x in enumerate(directions,1)]


def rms(err):
    return dist(err,[0.]*144)/12


def examples(lists):
    targets = {"e":e-2,"silver":sqrt(2)-1,"golden":(3-sqrt(5))/2,"decimal_angle":55/144}
    wanted = {(family,n,target) for family,n in lists for target in targets
              if family in ("mixed","phi") or (family=="factorial" and target=="e")}
    for r in read(HERE/"examples.csv"):
        name,n,key = r["family"],int(r["capacity"]),r["target"]
        wanted.remove((name,n,key))
        x,angles = decode(r,lists)
        close(r["step"],float(x))
        a = targets[key]
        if name=="factorial":
            assert r["rule"]=="prefix" and set(r["digits"].split())=={"1"}
            assert x==sum(Fraction(1,factorial(i)) for i in range(2,int(r["places"])+2))
        else:
            assert r["rule"]=="nearest"
            close(x,nearest(angles,a))
        if name=="phi":
            assert x>0 and not r["period"] and not r["target_miss_at_period"]
        else:
            assert int(r["period"])==x.denominator
            close(r["target_miss_at_period"],360*abs(remainder(x.denominator*a,1)))
        err = errors(x,[i*a for i in range(1,145)])
        close(r["error_step"],err[0])
        close(r["error144"],err[-1])
        close(r["rms"],rms(err))
    assert not wanted


def predictions(lists):
    source = HERE.parent/"61-golden"
    peaks = defaultdict(list)
    for r in read(source/"peaks.csv"):
        if r["stride"]=="2" and r["window"]=="80":
            peaks[int(r["id"])].append(Fraction(r["turns"]))
    trials = {int(r["id"]):r for r in read(source/"trials.csv")}
    wanted = {(name,n,i) for name,n in lists if name!="factorial" for i in range(10)}
    saved = {}
    for r in read(HERE/"predictions.csv"):
        i = int(r["id"])
        key = (r["family"],int(r["capacity"]),i)
        wanted.remove(key)
        label,angles = decode(r,lists)
        tr = trials[i]
        assert r["w"]==tr["w"] and r["h"]==tr["h"]
        s = peaks[i][-181:]
        steps = [a-b for a,b in zip(s[1:],s)]
        train = float(sum(steps[:36])/36%1)
        model = (float(tr["carrier"])/float(tr["sigma"]))%1
        close(r["training"],train)
        close(r["model"],model)
        close(r["value"],float(label))
        close(label,nearest(angles,train))
        close(r["fit_error"],360*abs(remainder(train-label,1)))
        future = [float(a-s[36]) for a in s[37:]]
        twin = [j*train for j in range(1,145)]
        for field,y,pred in (("rms_twin",twin,label),("rms_cloud",future,label),
                             ("rms_mean",future,train),("rms_model",future,model)):
            close(r[field],rms(errors(pred,y)))
        saved[key] = r
    assert not wanted
    for n,totals in ((21,[6,5]),(144,[3,5]),(987,[4,4])):
        for metric,total in zip(("rms_cloud","rms_twin"),totals,strict=True):
            wins = [i for i in range(10) if float(saved["phi",n,i][metric])+1e-8
                    <float(saved["mixed",n,i][metric])]
            assert len(wins)==total
            if n==144 and metric=="rms_cloud":
                assert wins==[0,2,7]


def check():
    lists = books()
    examples(lists)
    predictions(lists)
    print("75   Checked 15 sets of angles and 80 forecasts. At 144 values, phi won 3/10 cloud comparisons.")


if __name__=="__main__":
    check()
