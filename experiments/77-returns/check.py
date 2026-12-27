"""Verify forecasts with direct modular scans over exact decimal input angles."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import isclose, pi
from pathlib import Path
import sys

from returns import chain


HERE = Path(__file__).resolve().parent
DETECTORS = ((2,80),(2,48),(8,80))
METHODS = ("full","short","linear","golden")


def rows(name):
    f = HERE/name
    if not f.exists() and name in ("peaks.csv","trials.csv"):
        f = HERE.parent/"61-golden"/name
    with f.open() as stream:
        yield from csv.DictReader(stream)


def key(row):
    return tuple(int(row[k]) for k in ("id","stride","window"))


def check(row,**values):
    for k,v in values.items():
        if v is None:
            assert row[k]==""
        else:
            assert isclose(float(row[k]),float(v),rel_tol=1e-11,abs_tol=1e-12),(k,v,row[k])


def closest(x):
    a,b = x.as_integer_ratio()
    return F(min(a%b,(-a)%b),b)


def scan(step):
    # Native integer remainders avoid rounding a near tie in the modular distance.
    a,b = step.as_integer_ratio()
    prior = min(a%b,(-a)%b)
    records = []
    for j in range(2,129):
        value = min((a*j)%b,(-a*j)%b)
        if value<prior:
            records.append(j)
            prior = value
    return records


def synthetic():
    for denominator in range(1,129):
        for numerator in range(denominator):
            step = F(numerator,denominator)
            assert scan(step)==chain(step)
    assert chain(F(55,144))==[2,3,5,8,13,21,34,55]
    assert chain(F("0.38196601125010515"))==[2,3,5,8,13,21,34,55,89]


def audit(k,trial,series,lags,models):
    values = series[-161:]
    assert len(values)==161 and len(lags)==128 and set(models)==set(METHODS)
    t = [F(r["time"]) for r in values]
    f = [F(r["turns"]) for r in values]
    unresolved = sum(not (250<=t[i]-t[i-1]<=700 and F(values[i]["dip"])>=F("0.0000002"))
                     for i in range(1,161))
    assert t[0]>20000
    base = (f[32]-f[0])/32
    epsilon = abs(f[32]+f[0]-2*f[16])/16
    times = {j:t[32+j]-t[32] for j in range(1,129)}
    shifts = {j:f[32+j]-f[32] for j in range(1,129)}
    distances = {j:closest(delta) for j,delta in shifts.items()}
    actual = [j for j in range(2,129) if distances[j]<min(distances[i] for i in range(1,j))]
    sigma = F(trial["sigma"])
    settings = {"full":(base,(t[32]-t[0])/32),
                "short":((f[32]-f[24])/8,(t[32]-t[24])/8),
                "linear":(F(trial["carrier"])/sigma,F(str(2*pi))/sigma),
                "golden":(F("0.38196601125010515"),(t[32]-t[0])/32)}
    for name,(step,period) in settings.items():
        predicted = scan(step)
        assert chain(step)==predicted
        level = {j:closest(step*j) for j in range(1,129)}
        hits = len(set(predicted)&set(actual))
        n = len(predicted)
        row = models[name]
        check(row,step=step,period=period,epsilon=epsilon,bad=unresolved,first=t[0],origin=t[32],
              hits=hits,extra=n-hits,missed=len(actual)-hits,
              mae_time=sum(abs(j*period-times[j]) for j in predicted)/n if n else None,
              mae_distance=sum(abs(level[j]-distances[j]) for j in predicted)/n if n else None)
        assert list(map(int,row["observed"].split()))==actual
        assert list(map(int,row["predicted"].split()))==predicted
        assert list(map(int,row["gaps"].split()))==[a-b for a,b in zip(predicted,[1]+predicted)]
        bounded = True
        for j,lag in enumerate(lags,1):
            check(lag,**{name+"_distance":level[j],name+"_record":j in predicted})
            if name!="full":
                continue
            delta = shifts[j]-j*step
            bounded &= abs(delta)<=j*epsilon
            assert abs(level[j]-distances[j])<=abs(delta)
            gap = min(level[i] for i in range(1,j))-level[j] if j>1 else None
            separated = abs(gap)>2*j*epsilon if j>1 else None
            if bounded and separated:
                assert (j in actual)==(j in predicted)
            check(lag,lag=j,elapsed=times[j],shift=shifts[j],distance=distances[j],
                  record=j in actual,gap=gap,drift=delta,premise=bounded,separated=separated)
    return models,lags


def tables():
    peaks,lags,models = defaultdict(list),defaultdict(list),defaultdict(dict)
    for row in rows("peaks.csv"):
        if int(row["id"])<18:
            peaks[key(row)].append(row)
    for row in rows("lags.csv"):
        lags[key(row)].append(row)
    for row in rows("forecasts.csv"):
        group = models[key(row)]
        assert row["model"] not in group
        group[row["model"]] = row
    trials = {int(r["id"]):r for r in rows("trials.csv")}
    assert models.keys()==peaks.keys()==lags.keys()=={(i,*d) for i in range(18) for d in DETECTORS}
    return {k:audit(k,trials[k[0]],peaks[k],lags[k],models[k]) for k in models}


def summarize(data,details=False):
    for d in DETECTORS:
        for ids in (range(10),range(10,18)):
            selected = [data[i,*d] for i in ids]
            assert all(int(m["full"]["bad"])==0 for m,_ in selected)
            for method in METHODS:
                h,e,m = (sum(int(model[method][k]) for model,_ in selected)
                         for k in ("hits","extra","missed"))
                errors = [sum(float(model[method][k] or 0)*(int(model[method]["hits"])+
                             int(model[method]["extra"])) for model,_ in selected)/(h+e)
                          for k in ("mae_distance","mae_time")]
                assert not (h/(h+e)>=.8 and h/(h+m)>=.8 and errors[0]<.01 and errors[1]<.1)
                if d==(2,80) and ids.start==0:
                    assert (h,e,m)=={"full":(17,19,27),"short":(17,24,27),
                                     "linear":(22,13,22),"golden":(13,77,31)}[method]
                if details:
                    print(d,ids,method,h,e,m,*errors)
            if details:
                for lo,hi in ((2,32),(33,128)):
                    print(lo,hi,Counter((r["full_record"],r["record"]) for _,lags in selected
                                    for r in lags if lo<=int(r["lag"])<=hi))
                counts = Counter()
                for model,lags in selected:
                    eps = float(model["full"]["epsilon"])
                    for r in lags[1:]:
                        budget = int(r["lag"])*eps
                        counts["distance"] += abs(float(r["distance"])-float(r["full_distance"]))<=budget
                        counts["drift"] += abs(float(r["drift"]))<=budget
                        counts["premise"] += int(r["premise"])
                        counts["separated"] += int(r["separated"])
                        counts["both"] += int(r["premise"])*int(r["separated"])
                        if r["record"]!=r["full_record"]:
                            counts["failed separated" if int(r["separated"]) else "failed close"] += 1
                print(counts)
    print("77   Verified 54 peak series and 216 forecasts. Primary return hits 17 of 36 predictions,",
          "44 observed records. No model met all criteria.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    synthetic()
    summarize(tables(),"--details" in sys.argv)
