"""Rebuild the channels with Bernoulli recurrences and align physical subsets by gaps."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from math import comb
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
SIZES = [*range(3,18,2),31,33,63,65,127,129,137]
MEASUREMENTS = "rule90 active_or full_or square cube".split()
LAW = "positive tie negative mean variance frozen_two redrawn_two".split()


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def inputs(p):
    fixed = {0,2*p,4*p}
    base = {i for i in range(9*p) if i%p and (i//p%3==0 or (i//p%3==1 and i%p%2))}
    x,y = fixed|base,fixed|{(i+p)%(9*p) for i in base}
    assert len(x)==len(y)==9*(p//2)+3
    # Follow the cone by expanding the exclusive OR backwards from its tip.
    taps = {p}
    for _ in range(p):
        taps = {i-1 for i in taps}^{i+1 for i in taps}
    assert len(taps)==2**p.bit_count() and {0,2*p}<=taps and not any(i%2 for i in taps)
    return x,y,taps


def samples(bits,n,taps,w):
    active,full,prefixes = Counter(),Counter(),Counter()
    for start in range(n):
        positions = tuple((start+i)%n for i in taps if (start+i)%n in bits)
        if positions:
            active[tuple(sorted(positions))] += 1
        word = tuple((start+i)%n in bits for i in range(w))
        prefixes[word[:-1]] += 1
        full[sum(word)] += 1
    return active,full,prefixes


def sizes(active,n):
    counts = Counter({0:n-sum(active.values())})
    for A,c in active.items():
        counts[len(A)] += c
    return counts


def gaps(x,y):
    return {j:x[j]-y[j] for j in x.keys()|y.keys() if x[j]!=y[j]}


def moments(hist,size,f,t):
    total = [F(0)]*4
    for s,count in hist.items():
        parity,any_one,mean,square,cube = (F(0),)*5
        for u in [f]*(size-s)+[t]*s:
            parity = u+(1-2*u)*parity
            any_one += u*(1-any_one)
            cube += u*(3*square+3*mean+1)
            square += u*(2*mean+1)
            mean += u
        for j,c in enumerate((parity,any_one,square,cube)):
            total[j] += c*count
    return total


def verify_means(p,rows,active,full,k,M):
    cases = {("clean",F(0),F(1)),("flip",F(1,4),F(3,4)),
             *(("retain",F(0),F(u)) for u in ("1/4","1/2","3/4","7/8","15/16"))}
    special = {"fixed_count","common_flip","common_erase","display_flip"}
    clean = sum(c for s,c in active.items() if s%2)
    complement = sum(c for s,c in active.items() if (k-s)%2)
    assert clean==complement==0
    for row in rows:
        assert tuple(int(row[j]) for j in ("slots","marks","active","before"))==(9*p,M,k,0)
        label = row["channel"]
        if label in special:
            special.remove(label)
            assert row["f"]==row["t"]==""
            if label=="fixed_count":
                T = M//2
                assert int(row["T"])==T
                # Fix T marked successes first and sample s positions without replacement.
                value = sum(c*F(sum(comb(T,j)*comb(M-T,s-j) for j in range(1,s+1,2)),
                                comb(M,s)) for s,c in active.items())
                assert value>0
            else:
                assert row["T"]==""
                value = clean
            values = [value,None,None,None,None]
        else:
            f,t = F(row["f"]),F(row["t"])
            cases.remove((label,f,t))
            assert row["T"]==""
            parity,local,*_ = moments(active,k,f,t)
            _,whole,square,cube = moments(full,2*p+1,f,t)
            values = [parity,local,whole,square,cube]
            assert square==0 and cube==12*(p//2)*(t-f)**3
            if label=="clean":
                assert (parity,local,whole)==(0,1,0)
            elif label=="flip":
                assert parity==0 and whole>0
            else:
                assert parity>0 and (t!=F(1,2) or parity==F(1,2))
        for name,expected in zip(MEASUREMENTS,values,strict=True):
            for prefix in ("","pred_"):
                cell = row[prefix+name]
                assert (cell=="" if expected is None else F(cell)==expected),(p,name,label)
    assert not cases and not special


def alignments(A,B,n):
    """Fix the first X site. Each viable Y anchor gives one matching rotation."""
    index = defaultdict(list)
    for sites,mult in A.items():
        u = sites[0]
        index[tuple(a-u for a in sites)].append((u,mult))
    overlap = [0]*n
    for sites,mult in B.items():
        for v in sites:
            shape = tuple(sorted((b-v)%n for b in sites))
            for u,weight in index.get(shape,()):
                overlap[(u-v)%n] += mult*weight
    return overlap


def verify_variances(p,rows,A,B,k):
    n = 9*p
    for counts in A,B:
        assert 0<max(counts.values())<=k
    independent = sum(c*c for counts in (A,B) for c in counts.values())
    assert independent<=2*n*k
    common = [independent-2*overlap for overlap in alignments(A,B,n)]
    assert 0<min(common)<=max(common)<=independent
    wanted = dict(enumerate(common))
    wanted[None] = independent
    for row in rows:
        rotation = None if row["rotation"]=="" else int(row["rotation"])
        assert row["coupling"]==("independent" if rotation is None else "shared")
        v = F(wanted.pop(rotation),4)
        assert int(row["variance_x4"])==4*v
        N = int(row["sufficient_repeats"])
        assert v/(v+F(N,4))<=F(1,20)<v/(v+F(N-1,4))
    assert not wanted
    return independent,common


def small_law(x,y,taps,n=27):
    def draws(sites):
        ids = np.arange(2**len(sites),dtype=np.uint32)
        return sum(((ids>>j)&1)<<i for j,i in enumerate(sorted(sites)))

    def population(drawsites,bits):
        source = drawsites & sum(1<<i for i in bits)
        out = np.zeros_like(source)
        for k in taps:
            out ^= ((source>>k)|(source<<(n-k)))&((1<<n)-1)
        return np.unpackbits(out.view(np.uint8).reshape(-1,4),axis=1).sum(axis=1,dtype=int)

    # Each input thinning is a 27-bit word. Apply the linear map as a sum of shifts.
    X,Y = (np.bincount(population(draws(sites),sites),minlength=n+1) for sites in (x,y))
    shared = draws(x|y)
    D = population(shared,x)-population(shared,y)
    return np.correlate(X,Y,"full"),np.bincount(n+D,minlength=2*n+1)


def verify_laws(p,row,x,y,taps,variances):
    if p!=3:
        assert all(not row[prefix+name] for prefix in ("independent_","shared_") for name in LAW)
        return
    for prefix,hist,v in zip(("independent_","shared_"),small_law(x,y,taps),variances,strict=True):
        weights = [F(int(tally),int(hist.sum())) for tally in hist]
        n = 9*p
        assert sum(weights)==1
        mean = sum((j-n)*w for j,w in enumerate(weights))
        variance = sum((j-n-mean)**2*w for j,w in enumerate(weights))
        assert mean==F(1,2) and variance==F(v,4)
        expected = (sum(weights[n+1:]),weights[n],sum(weights[:n]),mean,variance,variance,variance/2)
        assert tuple(F(row[prefix+key]) for key in LAW)==expected


def verify_controls(p,row,x,y,taps,independent,common):
    k = len(taps)
    e = k-2
    low,high = min(common),max(common)
    keys = "e independent_x4 zero_x4 aligned_x4 min_x4 min_rotation max_x4 max_rotation"
    assert tuple(int(row[key]) for key in keys.split())==(
        e,independent,common[0],common[-p],low,common.index(low),high,common.index(high))
    t = F(row["optimum"])
    assert F(1,2)<t<1
    # Bracket a stationary point of the original objective, using exact decimals.
    def slope(u):
        return 4*u*(1-(1-2*u)**e)+4*u*u*e*(1-2*u)**(e-1)
    eps = F(1,10**14)
    assert slope(t-eps)>0>slope(t+eps)
    assert abs(F(row["peak"])-2*t*t*(1-(1-2*t)**e))<eps
    assert e!=2 or t==F(3,4)
    count = int(row["restore_repeats"])
    def probability(N):
        return (1-F(1,2**N))**(len(x)+len(y))
    assert probability(count-1)<F(19,20)<=probability(count)
    verify_laws(p,row,x,y,taps,(independent,common[0]))


def check(details=False):
    channels,variance,controls = (read(name+".csv") for name in ("channels","variance","controls"))
    assert len(channels)==11*len(SIZES) and len(variance)==sum(9*p+1 for p in SIZES)
    for p,row in zip(SIZES,controls,strict=True):
        assert int(row["p"])==p
        n = 9*p
        x,y,taps = inputs(p)
        A,X,U = samples(x,n,taps,2*p+1)
        B,Y,V = samples(y,n,taps,2*p+1)
        assert U==V
        active = gaps(sizes(A,n),sizes(B,n))
        verify_means(p,[r for r in channels if int(r["p"])==p],active,gaps(X,Y),len(taps),len(x))
        variances = verify_variances(p,[r for r in variance if int(r["p"])==p],A,B,len(taps))
        verify_controls(p,row,x,y,taps,*variances)
        if details:
            print("p, optimum, peak, independent repeats, aligned repeats, restore repeats",
                  p,row["optimum"],row["peak"],19*variances[0],19*variances[1][-p],row["restore_repeats"])
    print(f"114  Verified {len(channels)} channel tests, {len(variance):,} variances, "
          f"{len(controls)} control rows and both p=3 laws.")


if __name__=="__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    check("--details" in sys.argv)
