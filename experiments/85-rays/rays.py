"""Separate returns from repeated directions. Run python run.py 85."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import combinations
from math import comb, pi
import os
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
N = 144
LAGS = np.arange(1, N+1)
TOL = (1/8, 1/16, 1/4)
ORIGINS = 16
PRIME = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,
         97,101,103,107,109,113,127,131,137,139}
GAPS = (6, 30, 1)
KEY = "sample model h stride window dim tolerance"
METRICS = "primitive observed raw integer first close"
LAG = KEY+" n prime directions denominator trials "+METRICS
CONTRAST = (KEY+" origin gap pairs "+" ".join(name+suffix for name in METRICS.split()
                                              for suffix in ("_prime","_other")))
CONTROL = "draw maximum main_raw main_excess fine_raw fine_excess"


def generate(stack):
    import golden
    import radial

    step = radial.compile_radial()
    radial.controls(step)
    jobs = [(h, .4*h, 448, (98225+50*j)/100000) for h in (.25, .125) for j in range(8)]
    lookup = [golden.preparation(job) for job in jobs]

    def measure(i):
        return golden.trial(step, (i, *jobs[i], .0002, 0., 110000), lookup[i])

    trials = table(stack, "trials", golden.TRIAL)
    peaks = table(stack, "peaks", golden.PEAKS)
    records, results = [], []
    with ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        for row, _, events in pool.map(measure, range(len(jobs))):
            trials.writerow(row)
            peaks.writerows(events)
            records.append(dict(zip(golden.TRIAL.split(), row, strict=True)))
            results.extend(dict(zip(golden.PEAKS.split(), e, strict=True)) for e in events)
    return records, results


def table(stack, name, header):
    file = stack.enter_context((HERE/(name+".csv")).open("w", newline=""))
    out = csv.writer(file, lineterminator="\n")
    out.writerow(header.split())
    return out


def advances(records, peaks, ids, stride, window):
    index = defaultdict(list)
    for p in peaks:
        if int(p["stride"]) == stride and int(p["window"]) == window and float(p["time"]) >= 20000:
            index[int(p["id"])].append(p)
    data = []
    for i in ids:
        row = records[i]
        if not (float(row["minimum"]) > .05 and 0 < float(row["minstep"]) <= float(row["maxstep"]) < .9*pi
                and float(row["error"]) < 1e-7*float(row["q"])):
            return None
        use = index[i][:N+ORIGINS]
        if len(use) != N+ORIGINS or min(float(p["dip"]) for p in use[1:]) < 2e-7:
            return None
        intervals = np.diff([float(p["time"]) for p in use])
        if intervals.min() < 250 or intervals.max() > 700:
            return None
        u = np.array([float(p["turns"]) for p in use])
        data.append(u[np.arange(ORIGINS)[:,None]+LAGS]-u[:ORIGINS,None])
    return np.array(data)


def directions():
    """Number of directions new at each denominator on a periodic unit grid."""
    grid = np.zeros((3,N), int)
    for j,n in enumerate(LAGS):
        old = grid[:, :j][:, n % LAGS[:j] == 0]
        grid[:,j] = np.array([n, n*n, n**3])-old.sum(axis=1)
    return grid


def count(data):
    """Compare each lag with every earlier one, from the same origin only."""
    m = np.floor(data+.5).astype(np.int64)
    residual = abs(data-m)
    i,j = np.tril_indices(N, -1)
    # The pair (i,j) denotes a later and earlier observed lag, zero based.
    scaled = m.transpose(2,0,1)[i]*LAGS[j,None,None]
    integer = scaled % LAGS[i,None,None] == 0
    hit = scaled == m.transpose(2,0,1)[j]*LAGS[i,None,None]
    begin = np.flatnonzero(j == 0)

    def first(mask):
        answer = np.ones(data.shape[1:], bool)
        answer[:,1:] = ~np.logical_or.reduceat(mask, begin, axis=0).T
        return answer

    for dim in (1,2,3):
        totals = np.zeros((len(TOL),6,*data.shape[1:]), int)
        for axes in combinations(range(len(data)), dim):
            lower = integer[:,axes[0]]
            earlier = hit[:,axes[0]]
            distance = residual[axes[0]]
            for axis in axes[1:]:
                lower = lower & integer[:,axis]
                earlier = earlier & hit[:,axis]
                distance = np.maximum(distance, residual[axis])
            primitive = first(lower)
            unseen = first(earlier)
            for tol, stats in zip(TOL, totals, strict=True):
                close = distance <= tol
                fresh = first(earlier & close[:,j].T)
                stats += np.array([primitive, unseen, close, close & primitive,
                                   close & unseen, close & fresh])
        for tol, values in zip(TOL, totals, strict=True):
            yield dim, tol, comb(len(data),dim), values


def matches():
    """All matched pairs, retaining repeated lags with their multiplicities."""
    indices = []
    for gap in GAPS:
        pairs = [(p-1,c-1) for p in sorted(PRIME) if p >= 31 for c in (p-gap,p+gap)
                 if 31 <= c <= N and c not in PRIME]
        indices.append(np.array(pairs).T)
    return indices


def contrasts(out, key, rates, individual):
    for origin in range(-1, rates.shape[1] if individual else 0):
        column = rates.mean(axis=1) if origin < 0 else rates[:,origin]
        for gap, (prime, other) in zip(GAPS, matches(), strict=True):
            pair = np.column_stack((column[:,prime].mean(axis=1),column[:,other].mean(axis=1)))
            out.writerow((*key,origin,gap,len(prime),*pair.flat))


def controls(out, measured):
    # A common shuffle of lag weights retains dependencies across every panel.
    weights = np.zeros((len(GAPS),N))
    for row, (p,c) in zip(weights,matches(),strict=True):
        np.add.at(row,p,1/len(p))
        np.subtract.at(row,c,1/len(c))
    matrix, selected = [], []
    for h in (.25,.125):
        for dim in (1,2,3):
            for tol in TOL:
                raw = measured[h,dim,tol,"field"]
                clock = measured[h,dim,tol,"clock"]
                for block in (raw, raw-clock):
                    if dim == 1 and tol == 1/8:
                        selected.append(len(matrix))
                    matrix.append(block.mean(axis=0))
                    matrix.extend(block)
    values = np.ascontiguousarray(np.array(matrix).T)
    rng = np.random.default_rng(8501)
    groups = [np.arange(first+offset,min(first+30,N),6)
              for first in range(30,N,30) for offset in range(6)]
    for start in range(0,4097,128):
        batch = np.empty((min(128,4097-start),len(GAPS),N))
        for index,row in enumerate(batch, start):
            row[:] = weights
            if index:
                for group in groups:
                    row[:,group] = weights[:,rng.permutation(group)]
        effects = (batch.reshape(-1,N)@values).reshape(len(batch),len(GAPS),-1)
        for index, result in enumerate(effects,start):
            out.writerow((index, abs(result).max(), *result[0,selected]))


def analyze(stack, groups):
    lags = table(stack, "lags", LAG)
    scores = table(stack, "contrasts", CONTRAST)
    shuffles = table(stack, "controls", CONTROL)
    grid = directions()
    for dim in (1,2,3):
        share = grid[dim-1]/LAGS**dim
        for tol in TOL:
            p = np.full(N,(2*tol)**dim)
            rates = np.stack((share,share,p,p*share,p*share,p*share))[:,None,:]
            contrasts(scores, ("uniform","clock",0,0,0,dim,tol), rates, False)
    measured = {}
    for name, records, peaks in groups:
        for h in (.25,.125):
            ids = [i for i,r in enumerate(records) if float(r["h"]) == h]
            alpha = np.array([float(records[i]["carrier"])/float(records[i]["sigma"]) for i in ids])
            for stride, window in ((0,0),(2,80),(2,48),(8,80)):
                primary = (stride,window) == (2,80)
                model = "field" if stride else "clock"
                data = (advances(records,peaks,ids,stride,window) if stride
                        else alpha[:,None,None]*LAGS)
                if data is None:
                    print("Unresolved",name,h,stride,window,flush=True)
                    continue
                for dim,tol,n,counts in count(data):
                    key = name,model,h,stride,window,dim,tol
                    if not stride:
                        assert np.array_equal(counts[3],counts[5])
                    if name == "new" and (primary or not stride):
                        measured[h,dim,tol,model] = counts[2]/n
                    contrasts(scores,key,counts/n,primary)
                    for j,vals in enumerate(counts.sum(axis=1).T):
                        lag = j+1
                        lags.writerow((*key,lag,int(lag in PRIME),grid[dim-1,j],lag**dim,
                                       n*data.shape[1],*vals))
    if len(measured) == 36:
        controls(shuffles, measured)


def main():
    with (HERE/"trials61.csv").open() as file:
        prior = list(csv.DictReader(file))[:10]
    with (HERE/"peaks61.csv").open() as file:
        old = [p for p in csv.DictReader(file) if int(p["id"]) < 10]
    with ExitStack() as stack:
        records, peaks = generate(stack)
        analyze(stack,[("old",prior,old),("new",records,peaks)])


if __name__ == "__main__":
    main()
