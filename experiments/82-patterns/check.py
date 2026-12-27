"""Rebuild polygon tests, shuffle tails and all 720 weighted sums."""
from collections import defaultdict
import csv
from itertools import permutations
from math import gcd, pi, sin, cos
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NS = (4,5,6,7)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def assess(x):
    """Closure from phase differences, distances between unit complex numbers."""
    n = x.shape[1]-1
    d = np.diff(x,axis=1)
    choices = np.array([j for j in range(1,n) if gcd(j,n)==1])
    misses = np.stack([abs((d-j/n+.5)%1-.5).max(axis=1)*n for j in choices])
    k = choices[misses.argmin(axis=0)]
    step = misses.min(axis=0)
    back = n*abs((x[:,-1]-x[:,0]+.5)%1-.5)
    points = np.exp(2j*pi*np.sort(x[:,:n]%1,axis=1))
    side = abs(points[:,(np.arange(n)+1)%n]-points)
    diag = abs(points[:,(np.arange(n)+2)%n]-points)
    width = abs(side/(2*sin(pi/n))-1).max(axis=1)
    ratio = abs(diag/(side*2*cos(pi/n))-1).max(axis=1)
    errors = np.column_stack((step,back,width,ratio))
    return np.column_stack((k,errors,errors.max(axis=1)))


def load():
    source = HERE.parent/"61-golden"
    observations = defaultdict(list)
    for r in read(source/"peaks.csv"):
        observations[int(r["id"]),int(r["stride"]),int(r["window"])].append(
            (float(r["time"]),float(r["turns"])%1))
    models = {int(r["id"]):float(r["carrier"])/float(r["sigma"]) for r in read(source/"trials.csv")}
    angles = np.array([[p for t,p in observations[i,2,80][-145:]] for i in range(10)])
    # After scoring, challenge the one candidate using the nearest peaks
    # of both alternative detectors instead of assuming matching row numbers.
    anchor = observations[7,2,80][-145+33][0]
    for key,hit in (((7,2,80),True),((7,8,80),True),((7,2,48),False)):
        t,p = np.array(observations[key]).T
        i = int(abs(t-anchor).argmin())
        assert abs(t[i]-anchor)<.01 and (assess(p[i:i+6][None,:])[0,-1]<=.05)==hit
    return angles,models


def shapes(angles,models):
    found = []
    rows = defaultdict(list)
    for r in read(HERE/"shapes.csv"):
        rows[r["source"],int(r["id"]),int(r["n"])].append(r)
    for n in NS:
        for i in range(10):
            paths = angles[i,np.arange(145-n)[:,None]+np.arange(n+1)]
            synthetic = np.arange(n+1)[None,:]*(models[i]%1)
            for name,x in (("cloud",paths),("model",synthetic)):
                group = rows.pop((name,i,n))
                assert [int(r["start"]) for r in group]==list(range(len(x)))
                saved = np.array([[float(r[k]) for k in ("k","step","closure","side","ratio","score")]
                                  for r in group])
                calc = assess(x)
                np.testing.assert_allclose(calc,saved,atol=1e-9,rtol=1e-8)
                for index in np.flatnonzero(calc[:,-1]<=.05):
                    found.append((name,i,n,index,calc[index,-1]))
    assert not rows and len(found)==1 and found[0][:-1]==("cloud",7,5,33)
    return found[0][-1]


def controls(angles,limit):
    scores = np.full((2000,4),np.nan)
    totals = np.zeros((2000,4),int)
    examples = {(n,k,t) for n in NS for k in range(1,n) if gcd(n,k)==1
                for t in ("ideal","distorted")}
    for r in read(HERE/"controls.csv"):
        kind,n = r["kind"],int(r["n"])
        if kind=="shuffle":
            j = (int(r["draw"]),n-4)
            assert np.isnan(scores[j])
            scores[j],totals[j] = float(r["best"]),int(r["passes"])
        else:
            k = int(r["k"])
            examples.remove((n,k,kind))
            x = np.arange(n+1)*k/n
            x[1]+=.1/n if kind=="distorted" else 0
            result = assess(x[None,:])[0,-1]
            assert abs(result-float(r["best"]))<1e-10
            assert (result<=.05)==(int(r["passes"])==1)==(kind=="ideal")
    assert not examples and np.isfinite(scores).all()
    rng = np.random.default_rng(8201)
    shuffled = np.stack([rng.permutation(144) for _ in range(len(scores))])
    d = np.diff(angles,axis=1)%1
    for n in NS:
        # An eligible polygon must have every step close to an allowed
        # direction. Recheck every candidate and a full sample of non-hits.
        ok = np.zeros_like(d,dtype=bool)
        for k in range(1,n):
            if gcd(k,n)==1:
                ok |= abs(d-k/n)<=.050001/n
        selected = ok[:,shuffled]
        keep = selected[:,:,:145-n].copy()
        for off in range(1,n):
            keep &= selected[:,:,off:off+145-n]
        keep[:,::251,:] = True
        case,trial,start = np.nonzero(keep)
        increments = d[case[:,None],shuffled[trial[:,None],start[:,None]+np.arange(n)]]
        x = np.column_stack((np.zeros(len(case)),np.cumsum(increments,axis=1)))
        calc = assess(x)[:,-1]
        counts = np.bincount(trial[calc<=.05],minlength=2000)
        assert np.array_equal(counts,totals[:,n-4])
        low = np.full(2000,np.inf)
        np.minimum.at(low,trial,calc)
        test = (counts>0)|(np.arange(2000)%251==0)
        np.testing.assert_allclose(low[test],scores[test,n-4],rtol=1e-8,atol=1e-9)
        assert np.array_equal(low<=limit,scores[:,n-4]<=limit)
    assert sum(scores[:,1]<=limit)==127 and sum(scores.min(axis=1)<=limit)==629


def petals(angles):
    actual = (4,6,10,12,16,2)
    uniform = (1,)*6
    wanted = set(permutations(actual))|{uniform}
    results,groups = {},defaultdict(list)
    x = np.exp(2j*pi*angles)
    for r in read(HERE/"petals.csv"):
        word = tuple(map(int,r["weights"].split()))
        wanted.remove(word)
        direct = sum(a*x[:,k:k+140] for k,a in enumerate(word))/sum(word)
        by_profile = np.sqrt((abs(direct)**2).mean(axis=1))
        error = abs(by_profile-[float(r["case"+str(i)]) for i in range(10)])
        assert max(error)<1e-12
        pooled = np.linalg.norm(direct)/np.sqrt(direct.size)
        assert abs(pooled-float(r["pooled"]))<1e-12
        results[word] = pooled
        if word==uniform:
            continue
        group = tuple(map(int,r["group"].split()))
        assert group[0]==2 and group[1]<group[-1]
        assert any(word==v[j:]+v[:j] for v in (group,group[::-1]) for j in range(6))
        groups[group].append(pooled)
    assert not wanted and len(groups)==60 and all(len(v)==12 for v in groups.values())
    assert results.pop(uniform)<min(results.values())
    assert sum(q<=results[actual]+1e-12 for q in results.values())==272
    best = min(groups[(2,4,6,10,12,16)])
    assert sum(min(v)<=best+1e-12 for v in groups.values())==26


def check():
    angles,models = load()
    limit = shapes(angles,models)
    controls(angles,limit)
    petals(angles)
    print("82   Verified one fivefold hit in 1,400 windows, all 2,000 shuffle tails"
          " and rank 272/720 for the six weights.")


if __name__=="__main__":
    check()
