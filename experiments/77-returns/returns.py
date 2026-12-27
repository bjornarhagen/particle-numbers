"""Predict successive close returns from a chain of scales. Run python run.py 77."""
from collections import defaultdict
from contextlib import ExitStack
import csv
from fractions import Fraction as F
from math import pi
from pathlib import Path


HERE = Path(__file__).resolve().parent
MODELS = ("full","short","linear","golden")
KEY = "id stride window"
FORECASTS = (KEY+" model first origin bad epsilon step period predicted observed gaps "
             "hits extra missed mae_distance mae_time")
LAGS = (KEY+" lag elapsed shift distance record gap drift premise separated "+
        " ".join(f"{m}_distance {m}_record" for m in MODELS))


def source(name):
    with (HERE/name).open() as f:
        yield from csv.DictReader(f)


def chain(x, stop=128):
    """Convergent denominators, excluding the automatic record at lag 1."""
    x %= 1
    old,q = 0,1
    out = []
    while x:
        a,x = divmod(1/x,1)
        old,q = q,a*q+old
        if q>stop:
            break
        if q>1:
            out.append(q)
    return out


def distance(x):
    return abs(x-round(x))


def train(trial, history):
    assert len(history)==33
    def mean(key,start,stop):
        return (F(history[stop][key])-F(history[start][key]))/(stop-start)
    epsilon = abs(mean("turns",0,16)-mean("turns",16,32))
    period = mean("time",0,32)
    sigma = F(trial["sigma"])
    settings = [(mean("turns",0,32),period),
                (mean("turns",24,32),mean("time",24,32)),
                (F(trial["carrier"])/sigma,F(str(2*pi))/sigma),
                (F("0.38196601125010515"),period)]
    forecasts = []
    for step,period in settings:
        levels = {j:distance(j*step) for j in range(1,129)}
        forecasts.append((step,period,chain(step),levels))
    return epsilon,forecasts


def score(key, trial, series, forecasts, lags):
    peaks = series[-161:]
    assert len(peaks)==161 and float(peaks[0]["time"])>20000
    epsilon,models = train(trial,peaks[:33])
    bad = sum(not 250<=float(b["time"])-float(a["time"])<=700 or float(b["dip"])<2e-7
              for a,b in zip(peaks,peaks[1:]))
    step = models[0][0]
    observed = []
    times = {}
    distances = {}
    origin = peaks[32]
    premise = True
    for j,peak in enumerate(peaks[33:],1):
        times[j] = F(peak["time"])-F(origin["time"])
        shift = F(peak["turns"])-F(origin["turns"])
        drift = shift-j*step
        premise &= abs(drift)<=j*epsilon
        dj = distances[j] = distance(shift)
        if j>1 and dj<best:
            observed.append(j)
        best = min(best,dj) if j>1 else dj
        d = models[0][3][j]
        gap = prior-d if j>1 else None
        prior = min(prior,d) if j>1 else d
        separated = int(abs(gap)>2*j*epsilon) if j>1 else None
        scores = [v for _,_,records,levels in models for v in (float(levels[j]),int(j in records))]
        lags.writerow((*key,j,float(times[j]),float(shift),float(dj),int(j in observed),
                       float(gap) if j>1 else None,float(drift),int(premise),separated,*scores))
    def line(items):
        return " ".join(map(str,items))
    for name,(step,period,predicted,levels) in zip(MODELS,models,strict=True):
        hits = len(set(observed)&set(predicted))
        def mae(errors):
            return float(sum(errors)/len(predicted)) if predicted else None
        gaps = [b-a for a,b in zip([1]+predicted,predicted)]
        forecasts.writerow((*key,name,peaks[0]["time"],origin["time"],bad,float(epsilon),
                            float(step),float(period),line(predicted),line(observed),line(gaps),
                            hits,len(predicted)-hits,len(observed)-hits,
                            mae(abs(levels[j]-distances[j]) for j in predicted),
                            mae(abs(j*period-times[j]) for j in predicted)))


def main():
    inputs = {int(r["id"]):r for r in source("trials.csv")}
    records = defaultdict(list)
    for row in source("peaks.csv"):
        key = tuple(int(row[k]) for k in KEY.split())
        if key[0]<18:
            records[key].append(row)
    assert len(records)==54
    with ExitStack() as stack:
        def writer(name, header):
            file = stack.enter_context((HERE/name).open("w",newline=""))
            out = csv.writer(file,lineterminator="\n")
            out.writerow(header.split())
            return out
        forecasts = writer("forecasts.csv",FORECASTS)
        lags = writer("lags.csv",LAGS)
        for key,series in sorted(records.items()):
            score(key,inputs[key[0]],series,forecasts,lags)
    print("Scored",len(records),"saved peak series")


if __name__=="__main__":
    main()
