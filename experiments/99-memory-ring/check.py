"""Recompute all readings by marching around the ring with fixed-point arithmetic."""
import csv
from decimal import Decimal, localcontext
from math import gcd
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
DEPTHS = (8,12,16,24,32)
M = 10**48
WITNESSES = {9:("polygon",),12:("deck",),13:("launch89","signed"),16:("mirror",),17:("gold",)}
MAXIMUM = ("1/2","1/e","g")
STATS = ("classes","distinct","singletons","largest")


def gains():
    with localcontext() as ctx:
        ctx.prec = 85
        g = (Decimal(5).sqrt()-1)/2
        d = Decimal(1)/1000
        values = {"1/e":Decimal(-1).exp(),"g":g,"g-0.001":g-d,"g+0.001":g+d}
        for p,q in [(1,2),(1,3),(3,5),(5,8),(2,3)]:
            values[f"{p}/{q}"] = Decimal(p)/q
    return values


def read(name,fields,extra=(),source=False):
    path = HERE/(name+".csv")
    if source and not path.exists():
        path = HERE.parent/"97-bispectrum"/path.name
    rows = {}
    with path.open() as f:
        data = csv.DictReader(f)
        assert data.fieldnames==list(fields+extra)
        for row in data:
            key = tuple(int(row[k]) if k in ("n","taps") or k=="bits" and not source
                        else row[k] for k in fields)
            assert key not in rows
            rows[key] = row
    return rows


def masks(n):
    seen = bytearray(2**n)
    words = []
    for bits in range(1,2**n-1):
        if seen[bits]:
            continue
        word = []
        for _ in range(n):
            seen[bits] = 1
            word.append(bits%2)
            bits = bits//2 + (bits%2)*2**(n-1)
        words.append(word)
    assert len(words)+2==sum(2**gcd(n,j) for j in range(n))//n
    return np.array(words,dtype=np.int32)


def identify(a):
    if a.ndim==2:
        a = np.ascontiguousarray(a).view(np.dtype((np.void,a.shape[1]*a.itemsize))).ravel()
    return np.unique(a,return_inverse=True)[1].ravel()


def agree(x,y):
    """Test equality of partitions, allowing different numeric labels."""
    return len(set(zip(x,y)))==len(set(x))==len(set(y))


def verify_stats(rows,key,labels,selected,reference):
    counts = np.bincount(labels[selected])
    observed = counts.sum(),(counts>0).sum(),(counts==1).sum(),counts.max()
    row = rows.pop(key)
    assert tuple(int(row[k]) for k in STATS)==observed,key
    assert row.get("reference_singletons",row.get("reference_distinct"))==reference,key
    return observed


def filter_moments(x,gain,rho):
    """Start at the last site after one lap, then march one step per site.

    For rational gains the exact integer state fits a signed 64-bit word.
    For irrational gains use the nearest integer to M times the gain.
    The accumulated absolute error in z stays below 100/M.
    """
    size,n = x.shape
    rational = gain[-1].isdigit() and "/" in gain
    if rational:
        a,b = map(int,gain.split("/"))
        weights = [a**k*b**(n-1-k) for k in range(n)]
        unit = sum(weights)
        assert b*unit < 2**63
        weights = np.array(weights,dtype=np.int64)
    else:
        with localcontext() as ctx:
            ctx.prec = 85
            a,b,unit = round(M*rho),M,M
            u = sum(rho**k for k in range(n))
            weights = np.array([round(M*rho**k/u) for k in range(n)],dtype=object)
    y = start = x[:,::-1]@weights
    cube,power = [np.zeros(size,dtype=object) for _ in range(2)]
    best = y
    for column in x.T.astype(weights.dtype):
        if rational:
            y = (a*y+column*((b-a)*unit))//b
        else:
            y = (a*y)//b + column*(b-a)
        z = y.astype(object,copy=False)
        sq = z*z
        cube += sq*z
        power += sq
        best = np.maximum(best,y)
    assert max(abs(y-start)) < (1 if rational else 100)
    r = x.sum(axis=1).astype(object)
    spin = 8*cube-12*unit*power+(6*r-n)*unit**3
    center = n*n*cube-3*n*r*unit*power+2*r**3*unit**3
    return {"cube":(cube,n*unit**3), "power":(power,n*unit**2), "spin":(spin,n*unit**3),
            "center":(center,n**3*unit**3),"peak":(best.astype(object),unit)}


def distinguish(values,den,signed,exact):
    """Group high-precision results, checking the gap at both cutoffs."""
    order = np.argsort(values)
    gaps = np.diff(values[order])
    small = gaps==0 if exact else gaps<=den//10**40
    if not exact:
        assert np.all(small | (gaps>den//10**33))
    keys = np.empty(len(values),dtype=np.int64)
    keys[order] = np.r_[0,np.cumsum(~small)]
    # An exact dyadic boundary belongs to the higher bin. Snap only
    # roundoff-sized discrepancies and ensure no close calls remain.
    step = 2**32
    width = den*(2 if signed else 1)
    y = step*(values+int(signed)*den)
    if not exact:
        dist = np.minimum(y%width,width-y%width)
        assert np.all((dist<=width//10**33) | (dist>width//10**25))
        y += width//10**33
    at32 = np.array(y//width,dtype=np.int64)
    assert min(at32)>=0 and max(at32)<step
    return keys,at32


def windows(x):
    """Add all triples whose *largest* lag is the newest tap."""
    size,n = x.shape
    shifted = [np.roll(x,j,axis=1) for j in range(n)]
    counts = {}
    poly = np.zeros((size,3*n-2),dtype=np.int16)
    for c in range(n):
        # T below uses lagged rather than forward offsets. After translation
        # the two descriptions give the same family of windows.
        for b in range(c+1):
            counts[b,c] = (x*shifted[b]*shifted[c]).sum(axis=1,dtype=np.int16)
        for a in range(c+1):
            for b in range(a,c+1):
                coefficient = 1 if a==c else 3 if a==b or b==c else 6
                poly[:,a+b+c] += counts[b-a,c-a]*coefficient
        result = identify(poly[:,:3*c+1])
        yield c+1,result,poly
    # The caller retains a reference to the final array.


def portrait(x):
    n = x.shape[1]
    shifted = [np.roll(x,-i,axis=1) for i in range(n)]
    lag = [x*y for y in shifted]
    deck = np.column_stack([(lag[a]*shifted[b]).sum(axis=1,dtype=np.uint8)
                            for b in range(2*n//3+1) for a in range(b+1)])
    return identify(deck),identify(np.column_stack([v.sum(axis=1) for v in lag]))


def witness(row,x,keys,values,den,lookup):
    n = x.shape[1]
    printed = []
    counts = []
    indexes = []
    for suffix in ("a","b"):
        marked = list(map(int,row["mask_"+suffix].split()))
        assert len(set(marked))==len(marked) and min(marked)>=0 and max(marked)<n
        w = np.isin(np.arange(n),marked).astype(int)
        i = lookup[min(sum(1<<((j+k)%n) for j in marked) for k in range(n))]
        indexes.append(i)
        printed.append(float(row["value_"+suffix]))
        assert abs(printed[-1]-values[i]/den)<1e-13
        offsets = np.arange(n)
        lifted = w[(offsets[:,None]+offsets)%n]
        counts.append((w*lifted)@lifted.T)
        a,b = int(row["offset1"]),int(row["offset2"])
        assert int(row["count_"+suffix])==counts[-1][a,b]
    assert indexes[0]!=indexes[1]
    assert int(row["tie"])==(keys[indexes[0]]==keys[indexes[1]])
    assert int(row["same_triples"])==np.array_equal(*counts)
    if not np.array_equal(*counts):
        assert row["count_a"]!=row["count_b"]


def check_size(n,table,precision,examples,spatial,ref):
    x = masks(n)
    lookup = {bits:i for i,bits in enumerate(x@(1<<np.arange(n)))}
    groups = {"all":np.ones(len(x),bool),"half":x.sum(axis=1)==n//2}
    deck,pair = portrait(x)
    results = {}
    def exact(taps,channel,gain,keys):
        for group,mask in groups.items():
            width = "pairs" if channel=="power" else str(min(2*n//3,taps-1))
            source = spatial[n,group,width]["distinct"] if channel!="peak" else ""
            stats = verify_stats(table,(n,group,taps,channel,gain),keys,mask,source)
            results[taps,channel,gain,group] = stats
            if source:
                assert stats[1]<=int(source)

    for taps,ids,p in windows(x):
        if taps<n:
            exact(taps,"cube","1/e",ids)
            if n==16:
                with localcontext() as ctx:
                    ctx.prec = 65
                    g = gains()["1/e"]
                    scale = sum(g**i for i in range(taps))**3*n
                    v = p@np.array([round(M*g**i/scale) for i in range(p.shape[1])],dtype=object)
                witness(examples.pop((16,"mirror",taps,"1/e","cube")),x,ids,v,M,lookup)
    partitions = {}
    for gain,rho in gains().items():
        for channel,(values,den) in filter_moments(x,gain,rho).items():
            if channel=="peak" and gain not in MAXIMUM:
                continue
            keys,bins = distinguish(values,den,channel in ("spin","center"),"/" in gain and gain!="1/e")
            partitions[channel,gain] = keys
            exact(n,channel,gain,keys)
            if channel=="power":
                continue
            for name in WITNESSES.get(n,()):
                witness(examples.pop((n,name,n,gain,channel)),x,keys,values,den,lookup)
            for depth in DEPTHS:
                q = identify(bins//(2**(32-depth)))
                for group,mask in groups.items():
                    source = ref[n,group,"shifted",str(depth)]["singletons"]
                    record = verify_stats(precision,(n,group,channel,gain,depth),q,mask,source)
                    assert record[1]<=results[n,channel,gain,group][1]
    assert agree(pair,partitions["power","1/e"])
    assert agree(ids,partitions["cube","1/e"])
    assert len(set(partitions["peak","1/2"]))==len(set(partitions["peak","1/e"]))==len(x)
    if n%2:
        assert agree(ids,partitions["spin","1/e"]) and agree(ids,partitions["center","1/e"])
    if n in (3,5,7,11,13,17,19):
        assert len(set(ids))==len(x)
    if n==16:
        assert results[10,"cube","1/e","all"][1]==len(set(deck))==4110
        assert results[16,"cube","1/e","all"][1]==4106
    return len(x),agree(deck,ids),results


def check(verbose=False):
    table = read("classes",("n","group","taps","channel","gain"),STATS+("reference_distinct",))
    precision = read("precision",("n","group","channel","gain","bits"),STATS+("reference_singletons",))
    examples = read("examples",("n","witness","taps","gain","channel"),
                    tuple("mask_a mask_b value_a value_b tie same_triples offset1 offset2 count_a count_b".split()))
    spatial = read("windows",("n","group","width"),STATS,True)
    ref = read("resolution",("n","group","channel","bits"),STATS,True)
    total = 0
    for n in range(3,20):
        count,match,stats = check_size(n,table,precision,examples,spatial,ref)
        total += count
        if verbose:
            for channel in ("cube","spin","center"):
                print(n,channel,"ties beyond one per output",
                      {g:count-stats[n,channel,g,"all"][1] for g in gains()},"cube vs full deck",match)
    assert not (table or precision or examples) and total==58794
    print(f"99   Checked {total:,} rings, every tested memory length and all nine full-lap gains.")


if __name__=="__main__":
    check("--details" in sys.argv)
