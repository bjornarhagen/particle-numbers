"""Independently reconstruct ray visits, matched contrasts and all relabelings."""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import sys

import numpy as np

from rays import count


HERE = Path(__file__).resolve().parent
PAST = HERE.parent/"61-golden"
N = np.arange(1,145)
TOLERANCES = (1/8,1/16,1/4)
STATS = "primitive observed raw integer first close".split()
GAPS = (6,30,1)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def eligibility():
    # Each residue gets a bit mask of the earlier grids containing it.
    # Intersect these masks for all tuples, merging equal masks as we go.
    masks = []
    new = np.zeros((3,144),int)
    for i in range(1,145):
        bits = [sum(1 << k for k in range(1,i) if k*r % i == 0) for r in range(i)]
        masks.append(np.array(bits,dtype=object))
        sizes = Counter(bits)
        partial = {(1<<i)-2:1}
        for j in range(3):
            histogram = Counter()
            for left,weight in partial.items():
                for right,n in sizes.items():
                    histogram[left & right] += weight*n
            assert sum(histogram.values()) == i**(j+1)
            new[j,i-1] = histogram[0]
            partial = histogram
    # A prime label can also be checked by drawing the short multiplication table.
    composite = {a*b for a in range(2,73) for b in range(2,145//a+1)}
    assert all((new[0,n-1] == n-1) == (n not in composite) for n in range(2,145))
    return masks, new, composite


def classify(advance, masks):
    integer = np.rint(advance).astype(int)
    assert np.max(abs(advance-integer)) < .5
    delta = abs(advance-integer)
    available = np.stack([masks[j][integer[:,:,j] % (j+1)] for j in range(144)], axis=-1)
    # Unequal coordinate fractions with denominators <=144 differ by
    # at least 1/144². Seven decimal places keep those directions distinct.
    _, code = np.unique(np.round(integer/N,7),return_inverse=True)
    code = code.reshape(integer.shape)
    radix = int(code.max())+1
    assert radix**3 < 2**63

    def first(labels, selected):
        # Sort within each track by direction, then by eligibility. Stable
        # sorting puts the earliest eligible measurement first in each group.
        order = np.lexsort((~selected,labels),axis=-1)
        ordered = np.take_along_axis(labels,order,axis=-1)
        change = np.diff(ordered,axis=-1,prepend=-1) != 0
        mask = np.empty_like(change)
        np.put_along_axis(mask,order,change,axis=-1)
        return mask & selected

    for d in (1,2,3):
        indices = np.array(list(combinations(range(len(advance)), d))).T
        possible = available[indices[0]]
        distance = delta[indices[0]]
        labels = code[indices[0]]
        for index in indices[1:]:
            possible = possible & available[index]
            labels = labels*radix+code[index]
            distance = np.maximum(distance,delta[index])
        primitive = possible == 0
        unseen = first(labels,np.ones_like(labels,bool))
        for t in TOLERANCES:
            hits = distance <= t
            close = first(labels,hits)
            numbers = np.array([primitive,unseen,hits,primitive & hits,unseen & hits,close]).sum(axis=1)
            assert (numbers[0] <= numbers[1]).all()
            assert ((numbers[3] <= numbers[4]) & (numbers[4] <= numbers[5]) &
                    (numbers[5] <= numbers[2])).all()
            yield d,t,len(indices[0]),numbers


def synthetic(masks):
    data = np.broadcast_to(55.*N,(3,2,144)).copy()
    data[:,0,:2] += .22  # same ray observed but outside the close threshold
    data[:,1,:2] += 1.   # earlier lattice points never observed
    direct = list(count(data))
    for (d,t,n,a),(_,_,_,b) in zip(direct,classify(data,masks),strict=True):
        assert np.array_equal(a,b)
        if t == 1/8:
            assert (a[3,:,2] == 0).all() and (a[5,:,2] == n).all()
            assert a[4,0,2] == 0 and a[4,1,2] == n and (a[5,:,3] == 0).all()


def inputs():
    for source,base in (("old",PAST),("new",HERE)):
        trials = read(base/"trials.csv")
        if source == "old":
            trials = trials[:10]
        else:
            assert len(trials) == 16
        peaks = defaultdict(list)
        for r in read(base/"peaks.csv"):
            peaks[int(r["id"]),int(r["stride"]),int(r["window"])].append(r)
        for h in (.25,.125):
            ids = [int(r["id"]) for r in trials if float(r["h"]) == h]
            want = range(98200,98601,100) if source=="old" else range(98225,98600,50)
            assert [float(trials[i]["w"]) for i in ids] == [q/1e5 for q in want]
            for i in ids:
                r = trials[i]
                assert float(r["push"]) == .0002 and int(r["end"]) == 110000
                assert float(r["dt"]) == .4*h and int(r["radius"]) == 448
                assert 0 < float(r["minstep"]) <= float(r["maxstep"]) < .9*np.pi
                assert float(r["minimum"]) > .05 and float(r["error"]) < 1e-7*float(r["q"])
                assert abs(float(r["remaining"])+float(r["absorbed"])-float(r["launch"])) < 1e-7
            ratios = np.array([float(trials[i]["carrier"])/float(trials[i]["sigma"]) for i in ids])
            yield (source,"clock",h,0,0),ratios[:,None,None]*N
            for stride,half,label in ((2,80,"dense"),(2,48,"short"),(8,80,"sparse")):
                tracks = []
                for i in ids:
                    rows = peaks[i,stride,half]
                    assert len(rows) == int(trials[i][label])
                    times = np.array([float(p["time"]) for p in rows])
                    j = np.searchsorted(times,20000)
                    assert np.all(np.diff(times)>0)
                    selected = rows[j:j+160]
                    assert len(selected) == 160
                    assert min(float(p["dip"]) for p in selected[1:]) >= 2e-7
                    gaps = np.diff(times[j:j+160])
                    assert gaps.min() >= 250 and gaps.max() <= 700
                    u = np.array([float(p["turns"]) for p in selected])
                    tracks.append([u[k+1:k+145]-u[k] for k in range(16)])
                yield (source,"field",h,stride,half),np.array(tracks)


def panel(r):
    return (r["sample"],r["model"],float(r["h"]),int(r["stride"]),int(r["window"]),
            int(r["dim"]),float(r["tolerance"]))


def replay(data, weights):
    saved = np.loadtxt(HERE/"controls.csv",delimiter=",",skiprows=1)
    assert saved.shape == (4097,6) and np.array_equal(saved[:,0], np.arange(4097))
    rng = np.random.Generator(np.random.PCG64(8501))
    design = np.tile(weights,(4097,1,1))
    for row in design[1:]:
        for a in range(30,144,30):
            for start in range(a,a+6):
                idx = np.arange(start,min(144,a+30),6)
                idx_copy = idx.copy()
                rng.shuffle(idx_copy)
                row[:,idx] = weights[:,idx_copy]
    maximum = np.zeros(len(saved))
    shift = 2
    for h in (.25,.125):
        for d in (1,2,3):
            for t in TOLERANCES:
                raw = data["new","field",h,2,80,d,t][2]
                expected = data["new","clock",h,0,0,d,t][2]
                for comparison in (raw,raw-expected):
                    tests = design.reshape(-1,144)@comparison.T
                    tests = tests.reshape(len(saved),3,16)
                    maximum = np.maximum(maximum,abs(tests).max(axis=(1,2)))
                    if d == 1 and t == 1/8:
                        assert max(abs(saved[:,shift]-tests[:,0].mean(axis=1))) < 1e-12
                        shift += 1
    # A pooled absolute contrast cannot exceed the largest single-origin one.
    assert max(abs(maximum-saved[:,1])) < 1e-12
    if "--details" in sys.argv:
        for i in range(2,6):
            threshold = abs(saved[0,i])-1e-12
            print("Contrast",saved[0,i],"single and joint tails",
                  sum(abs(saved[1:,i])>=threshold),sum(maximum[1:]>=threshold))


def check():
    masks, grid, composite = eligibility()
    synthetic(masks)
    data = {}
    lags = defaultdict(list)
    for r in read(HERE/"lags.csv"):
        lags[panel(r)].append(r)
    for key, array in inputs():
        for d,t,size,observed in classify(array,masks):
            case = (*key,d,t)
            rows = lags.pop(case)
            assert [int(r["n"]) for r in rows] == list(N)
            assert all(int(r["prime"]) == (n>1 and n not in composite) for n,r in enumerate(rows,1))
            assert [int(r["directions"]) for r in rows] == list(grid[d-1])
            assert [int(r["denominator"]) for r in rows] == list(N**d)
            assert all(int(r["trials"]) == size*array.shape[1] for r in rows)
            assert np.array_equal(observed.sum(axis=1),[[int(r[k]) for r in rows] for k in STATS])
            if key[1] == "clock":
                assert np.array_equal(observed[3],observed[5])
            data[case] = observed/size
    assert not lags
    for d in (1,2,3):
        for t in TOLERANCES:
            a = grid[d-1]/N**d
            p = np.full(144,(2*t)**d)
            data["uniform","clock",0,0,0,d,t] = np.array([a,a,p,a*p,a*p,a*p])[:,None]
    weights = np.zeros((3,144))
    pairs = {}
    for i,gap in enumerate(GAPS):
        pairs[gap] = [(p-1,c-1) for p in range(31,145) if p not in composite
                      for c in range(31,145) if c in composite and abs(p-c)==gap]
        for p,c in pairs[gap]:
            weights[i,p] += 1
            weights[i,c] -= 1
        weights[i] /= len(pairs[gap])
    todo = {(key,o,gap) for key in data for gap in GAPS
            for o in range(-1,16 if key[3:5]==(2,80) else 0)}
    for row in read(HERE/"contrasts.csv"):
        case = panel(row)
        o,gap = int(row["origin"]),int(row["gap"])
        todo.remove((case,o,gap))
        values = data[case]
        y = values.mean(axis=1) if o == -1 else values[:,o]
        assert int(row["pairs"]) == len(pairs[gap])
        answer = y[:,np.array(pairs[gap])].mean(axis=1)
        recorded = np.array([[float(row[k+s]) for s in ("_prime","_other")] for k in STATS])
        assert abs(answer-recorded).max() < 1e-12
        if "--details" in sys.argv and o == -1 and gap == 6 and case[-1] == 1/8 and case[3:5] in ((2,80),(0,0)):
            print(case,"prime minus composite",np.round(answer[:,0]-answer[:,1],5))
    assert not todo
    replay(data,weights)
    print("85   Verified directions through lag 144, 16 new and 10 earlier trajectories, 4096 shuffles")


if __name__ == "__main__":
    check()
