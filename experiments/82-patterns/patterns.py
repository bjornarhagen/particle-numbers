"""Compare adjacent breathing directions with regular cycles and weighted sums."""
from collections import defaultdict
import csv
from itertools import permutations
from math import gcd, pi, sin, cos
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SIZES = (4,5,6,7)
WEIGHTS = (4,6,10,12,16,2)


def read():
    turns = defaultdict(list)
    with (HERE/"peaks.csv").open() as f:
        for r in csv.DictReader(f):
            if r["stride"]=="2" and r["window"]=="80":
                turns[int(r["id"])].append(float(r["turns"])%1)
    with (HERE/"trials.csv").open() as f:
        models = {int(r["id"]):float(r["carrier"])/float(r["sigma"])%1 for r in csv.DictReader(f)}
    angles = np.array([turns[i][-145:] for i in range(10)])
    assert angles.shape==(10,145)
    return angles,np.array([models[i] for i in range(10)])


def steps(n):
    return [k for k in range(1,n) if gcd(k,n)==1]


def miss(a):
    return abs(a-np.rint(a))


def measure(turns,n):
    deltas = np.diff(turns,axis=-1)
    choices = np.array(steps(n))
    errors = np.stack([miss(deltas-k/n).max(axis=-1) for k in choices],axis=-1)
    best = choices[errors.argmin(axis=-1)]
    step = n*errors.min(axis=-1)
    close = n*miss(turns[...,-1]-turns[...,0])
    points = np.sort(turns[...,:n]%1,axis=-1)
    side = 2*abs(np.sin(pi*(np.roll(points,-1,axis=-1)-points)))
    skip = 2*abs(np.sin(pi*(np.roll(points,-2,axis=-1)-points)))
    length = abs(side/(2*sin(pi/n))-1).max(axis=-1)
    with np.errstate(divide="ignore",invalid="ignore"):
        ratio = abs(skip/side/(2*cos(pi/n))-1).max(axis=-1)
    score = np.maximum.reduce((step,close,length,ratio))
    assert np.isfinite(score).all()
    return np.stack((best,step,close,length,ratio,score),axis=-1)


def shapes(angles,models):
    with (HERE/"shapes.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow("source id n start k step closure side ratio score".split())
        for n in SIZES:
            for src,data in (("cloud",np.lib.stride_tricks.sliding_window_view(angles,n+1,axis=1)),
                             ("model",models[:,None,None]*np.arange(n+1))):
                for i,records in enumerate(measure(data,n)):
                    for j,row in enumerate(records):
                        w.writerow((src,i,n,j,int(row[0]),*row[1:]))


def controls(angles):
    with (HERE/"controls.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow("kind n k draw best passes".split())
        for n in SIZES:
            for k in steps(n):
                path = np.arange(n+1)*k/n
                for kind in ("ideal","distorted"):
                    if kind=="distorted":
                        path[1] += .1/n
                    score = measure(path,n)[-1]
                    w.writerow((kind,n,k,None,score,int(score<=.05)))
        rng = np.random.Generator(np.random.PCG64(8201))
        changes = np.diff(angles,axis=1)
        for first in range(0,2000,20):
            idx = np.stack([rng.permutation(144) for _ in range(20)])
            shuffled = np.cumsum(changes[:,idx],axis=-1)
            origin = np.zeros((10,len(idx),1))
            positions = np.concatenate((origin,shuffled),axis=-1)+angles[:,None,:1]
            for n in SIZES:
                data = np.lib.stride_tricks.sliding_window_view(positions,n+1,axis=-1)
                score = measure(data,n)[...,-1]
                for j in range(len(idx)):
                    arr = score[:,j,:]
                    w.writerow(("shuffle",n,None,first+j,arr.min(),np.sum(arr<=.05)))


def orbit(word):
    return min(a[j:]+a[:j] for a in (word,word[::-1]) for j in range(6))


def petals(angles):
    windows = np.lib.stride_tricks.sliding_window_view(angles,6,axis=-1)
    vectors = np.exp(2j*pi*windows)
    # The real Gram matrix gives the mean squared length for any weights.
    gram = (vectors.conj().transpose(0,2,1)@vectors).real/windows.shape[1]
    with (HERE/"petals.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["weights","group","pooled",*("case"+str(i) for i in range(10))])
        for word in [*permutations(WEIGHTS),(1,)*6]:
            a = np.array(word)/sum(word)
            squares = a@gram@a
            w.writerow((" ".join(map(str,word))," ".join(map(str,orbit(word))),
                        np.sqrt(squares.mean()),*np.sqrt(squares)))


if __name__=="__main__":
    angles,models = read()
    shapes(angles,models)
    petals(angles)
    controls(angles)
