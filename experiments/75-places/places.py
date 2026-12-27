"""Finite place rules on a circle. Run python run.py 75."""
from collections import defaultdict
import csv
from fractions import Fraction
from itertools import product
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PHI = (1+math.sqrt(5))/2
SIZES = {6:(3,7),10:(2,3,4,6),14:(3,7,47)}
TARGETS = {"golden":2-PHI,"decimal_angle":55/144,"e":math.e-2,"silver":math.sqrt(2)-1}


def books():
    for depth in range(1,8):
        yield "factorial",depth,tuple(range(2,depth+2))
    for depth,bases in SIZES.items():
        yield "phi",depth,None
        yield "mixed",len(bases),bases
    for depth in (7,10):
        yield "binary",depth,(2,)*depth


def build(depth,bases):
    if bases is None:
        # Sort by value explicitly. No adjacent ones at any place.
        def words(prefix):
            if len(prefix)==depth:
                yield prefix
            else:
                yield from words(prefix+"0")
                if not prefix.endswith("1"):
                    yield from words(prefix+"1")
        rows = [(math.fsum(PHI**(-j) for j,d in enumerate(word,1) if d=="1"),word)
                for word in words("")]
        return sorted(rows)
    den = math.prod(bases)
    weights = [den//math.prod(bases[:j+1]) for j in range(depth)]
    rows = []
    for digits in product(*(range(b) for b in bases)):
        numerator = sum(k*w for k,w in zip(digits,weights,strict=True))
        assert numerator==len(rows)
        rows.append((numerator/den," ".join(map(str,digits))))
    return rows


def distance(x):
    return abs(x-np.rint(x))*360


def rms(x):
    return float(np.sqrt(np.mean(x*x)))


def geometry(name,depth,bases,rows):
    angles = np.array([x for x,_ in rows]+[1.])
    gaps = np.diff(angles)
    assert angles[0]==0 and min(gaps)>0
    integrated = 360*math.sqrt(math.fsum(gaps**3)/12)
    points = (np.arange(65536)+.5)/65536
    j = np.searchsorted(angles,points)
    check = rms(360*np.minimum(points-angles[j-1],angles[j]-points))
    rule = "phi" if bases is None else " ".join(map(str,bases))
    return (name,depth,len(rows),rule,360*min(gaps),360*max(gaps),integrated,check)


def choose(step,rows):
    errors = distance(np.array([x for x,_ in rows])-step)
    return rows[int(np.flatnonzero(errors<=min(errors)+360e-13)[0])]


def synthetic(step,label):
    return distance((step-label)*np.arange(1,145))


def examples(name,depth,rows):
    for target,x in TARGETS.items():
        if name=="binary" or (name=="factorial" and target!="e"):
            continue
        if name=="factorial":
            rule = "prefix"
            exact = sum(Fraction(1,math.factorial(j)) for j in range(2,depth+2))
            step,word = rows[int(exact*len(rows))]
            assert word.split()==["1"]*depth
            period = exact.denominator
        else:
            rule = "nearest"
            step,word = choose(x,rows)
            period = None if name=="phi" and step else Fraction(round(step*len(rows)),len(rows)).denominator
        err = synthetic(x,step)
        # Avoid numerical residuals from two ways to write the same exact angle.
        if name=="phi" and target=="golden":
            assert word=="01"+"0"*(depth-2) and abs(step-x)<1e-15
            err[:] = 0
        miss = None if period is None else distance(period*x)
        yield (target,name,depth,len(rows),rule,word,step,period,miss,err[0],err[-1],rms(err))


def sources():
    turns = defaultdict(list)
    with (HERE/"peaks.csv").open() as f:
        for r in csv.DictReader(f):
            if r["stride"]=="2" and r["window"]=="80":
                turns[int(r["id"])].append(Fraction(r["turns"]))
    with (HERE/"trials.csv").open() as f:
        for r in csv.DictReader(f):
            case = int(r["id"])
            if case<10:
                series = turns[case][-181:]
                assert len(series)==181
                step = float(((series[36]-series[0])/36)%1)
                model = float((Fraction(r["carrier"])/Fraction(r["sigma"]))%1)
                later = np.array([float((x-series[36])%1) for x in series[37:]])
                yield case,r["w"],r["h"],step,model,later


def predictions(name,depth,rows,records):
    for case,w,h,step,model,later in records:
        value,word = choose(step,rows)
        def risk(x):
            return rms(distance(later-np.arange(1,145)*x))
        yield (case,w,h,name,depth,len(rows),word,value,step,model,distance(step-value),
               rms(synthetic(step,value)),risk(value),risk(step),risk(model))


def write(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        table = csv.writer(f,lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def main():
    records = list(sources())
    designs,constants,tests = [],[],[]
    for name,depth,bases in books():
        rows = build(depth,bases)
        designs.append(geometry(name,depth,bases,rows))
        constants.extend(examples(name,depth,rows))
        if name!="factorial":
            tests.extend(predictions(name,depth,rows,records))
    write("codebooks","family places capacity bases min_gap max_gap rms_uniform rms_midpoints",designs)
    write("examples","target family places capacity rule digits step period target_miss_at_period "
          "error_step error144 rms",constants)
    write("predictions","id w h family places capacity digits value training model fit_error "
          "rms_twin rms_cloud rms_mean rms_model",tests)


if __name__=="__main__":
    main()
