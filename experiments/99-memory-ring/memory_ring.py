"""Measure the normalized mean cube after one-way filtering of each mask."""
import csv
from fractions import Fraction
from functools import lru_cache
from math import factorial, isqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
BITS = (8,12,16,24,32)
RATIONAL = {"1/3":(1,3),"1/2":(1,2),"3/5":(3,5),"5/8":(5,8),"2/3":(2,3)}
GOLD = {"g-0.001":-1, "g":0, "g+0.001":1}
GAINS = ("1/e", *RATIONAL, *GOLD)
PEAK = ("1/e","1/2","g")
SCALE = 10**60
STATS = "classes distinct singletons largest"


def inputs(table):
    f = HERE/(table+".csv")
    return f if f.exists() else HERE.parent/"97-bispectrum"/f.name


def reference():
    spatial,global_read = {},{}
    with inputs("windows").open() as file:
        for r in csv.DictReader(file):
            spatial[int(r["n"]),r["group"],r["width"]] = int(r["distinct"])
    with inputs("resolution").open() as file:
        for r in csv.DictReader(file):
            if r["channel"]=="shifted" and r["bits"]!="exact":
                global_read[int(r["n"]),r["group"],int(r["bits"])] = int(r["singletons"])
    return spatial,global_read


def rings(n):
    m = np.arange(1,2**n-1,dtype=np.int64)
    for k in range(1,n):
        m = m[m<=((m>>k)|((m<<(n-k))&(2**n-1)))]
    return (m[:,None]>>np.arange(n))&1


def canonical(n,marks):
    return min(sum(1<<((i+k)%n) for i in marks) for k in range(n))


def labels(a):
    if a.ndim==2:
        assert a.dtype!=object
        key = np.dtype((np.void,a.shape[1]*a.dtype.itemsize))
        a = np.ascontiguousarray(a).view(key).ravel()
    return np.unique(a,return_inverse=True)[1].ravel()


def summarize(keys,which):
    counts = np.bincount(keys[which])
    return (counts.sum(),np.count_nonzero(counts),np.count_nonzero(counts==1),counts.max())


def polynomials(x):
    """At each new tap add the terms with minimum lag zero.

    Increasing every lag by one multiplies a square by ρ² and a cube
    by ρ³. Translation around the ring leaves the summed count unchanged.
    """
    count,n = x.shape
    shifted = [np.roll(x,j,axis=1) for j in range(n)]
    square = np.empty((count,0),np.int64)
    cube = np.empty((count,0),np.int64)
    pair = np.zeros((count,n),np.int64)
    triples = np.zeros((count,2*n-1),np.int64)
    for b in range(n):
        both = x*shifted[b]
        pair[:,b] = both.sum(axis=1)*(1 if b==0 else 2)
        for a in range(b+1):
            copies = 1 if b==0 else 3 if a==0 or a==b else 6
            triples[:,a+b] += (both*shifted[a]).sum(axis=1)*copies
        square = np.pad(square,((0,0),(min(2,2*b+1),0)))
        cube = np.pad(cube,((0,0),(min(3,3*b+1),0)))
        square[:,:b+1] += pair[:,:b+1]
        cube[:,:2*b+1] += triples[:,:2*b+1]
        yield b+1,cube,square


def channels(x,cube,square):
    n = x.shape[1]
    r = x.sum(axis=1)[:,None]
    u = np.ones(n,np.int64)
    u2 = np.convolve(u,u)
    u3 = np.convolve(u,u2)
    q = np.zeros_like(cube)
    for j in range(n):
        q[:,j:j+square.shape[1]] += square
    assert np.array_equal(cube.sum(axis=1,keepdims=True),n*r**3)
    return {
        "cube": (cube,n*u3),
        "power": (square,n*u2),
        "spin": (8*cube-12*q+(6*r-n)*u3,n*u3),
        "center": (n*n*cube-3*n*r*q+2*r**3*u3,n**3*u3),
    }


@lru_cache(None)
def gain_bounds(gain):
    """Rational enclosure. The alternating series below is for 1/e."""
    if gain in RATIONAL:
        x = Fraction(*RATIONAL[gain])
        return x,x
    if gain in GOLD:
        unit = 10**90
        x = Fraction(isqrt(5*unit**2)-unit,2*unit)+Fraction(GOLD[gain],1000)
        return x,x+Fraction(1,2*unit)
    assert gain=="1/e"
    x = sum(Fraction((-1)**i,factorial(i)) for i in range(70))
    return x,x+Fraction(1,factorial(70))


@lru_cache(None)
def weights(gain):
    lo,hi = gain_bounds(gain)
    out = []
    u = v = Fraction(1)
    for _ in range(55):
        w = int(u*SCALE)
        assert w<=v*SCALE<=w+1
        out.append(w)
        u,v = u*lo,v*hi
    return np.array(out,dtype=object)


@lru_cache(None)
def basis(gain,length):
    """Exact positive common denominator omitted. g² = 1−g."""
    if gain in RATIONAL:
        p,q = RATIONAL[gain]
        return np.array([[p**j*q**(length-1-j)] for j in range(length)],dtype=object)
    # ρ = g + d / m. Keep the rational part and coefficient of g.
    d = GOLD[gain]
    m = 1000 if d else 1
    a,b = 1,0
    out = []
    for j in range(length):
        k = m**(length-1-j)
        out.append((a*k,b*k))
        a,b = d*a+m*b,m*a+(d-m)*b
    return np.array(out,dtype=object)


def exact_labels(coeff,gain):
    if gain=="1/e":
        return labels(coeff)
    values = coeff@basis(gain,coeff.shape[1])
    if values.shape[1]==1:
        return labels(values[:,0])
    # Lossless pairing of the two integers. All second components fit
    # strictly inside half of this stride.
    stride = 2*max(abs(values[:,1]))+1
    return labels(values[:,0]*stride+values[:,1])


def peak(x,gain):
    """Choose the largest local word and prove every near tie exact."""
    n = x.shape[1]
    w = np.array(weights(gain)[:n]//10**47,dtype=np.int64)
    slots = np.arange(n)
    lag = (slots[:,None]-slots)%n
    approx = x@w[lag].T
    chosen = np.argmax(approx,axis=1)
    best = x[np.arange(len(x))[:,None],lag[chosen]]
    i,j = np.where(approx.max(axis=1)[:,None]-approx<=2*n)
    differ = best[i]-x[i[:,None],lag[j]]
    if gain=="g":
        assert not (differ@basis(gain,n)).any()
    else:
        assert not differ.any()
    return best,np.ones(n,np.int64)


def readout(coeff,den,gain,signed):
    w = weights(gain)[:len(den)]
    if gain in RATIONAL:
        w = basis(gain,len(den))[:,0]
    y,d = coeff@w, int(den@w)
    assert d>0 and max(abs(y))<=d
    shift = int(signed)
    bins = 2**max(BITS)
    top,bottom = (y+shift*d)*bins,(1+shift)*d
    q = np.asarray(top//bottom,dtype=np.int64)
    if gain not in RATIONAL:
        # Each scaled power is short by at most one unit. At any bin
        # boundary the coefficient of d has magnitude at most bins.
        distance = np.minimum(top%bottom,bottom-top%bottom)
        bound = int(np.max(abs(coeff).sum(axis=1))+abs(den).sum())*bins
        near = np.where(distance<=bound)[0]
        if len(near):
            boundary = np.array((top[near]+bottom//2)//bottom,dtype=np.int64)
            delta = coeff[near].astype(object)*bins + (shift*bins-(1+shift)*boundary[:,None])*den
            if gain!="1/e":
                delta = delta@basis(gain,len(den))
            assert not delta.any(), "bin needs a narrower enclosure"
            q[near] = boundary
    assert min(q)>=0 and max(q)<=bins
    return np.minimum(q,bins-1),np.array(y/d,dtype=float)


def witnesses(n):
    if n==9:
        yield "polygon",[0,1,4,7],[0,2,5,8]
    if n==12:
        yield "deck",[3,6,7,8,10,11],[3,4,6,7,8,11]
    if n==13:
        yield "launch89",[0,1,3,9],[0,2,5,6]
        yield "signed",list(range(6)),[0,1,2,3,6,7]
    if n==16:
        yield "mirror",*([j for j in range(n) if (mask>>j)&1] for mask in [1139,1649])
    if n==17:
        yield "gold",[3,5,6,7,10,12,13,14,16],[2,4,7,9,10,11,12,14,16]


def compare(example,n,x,taps,gain,records):
    for tag,a,b in witnesses(n):
        ids = x@(1<<np.arange(n))
        i,j = [int(np.flatnonzero(ids==canonical(n,mask))[0]) for mask in (a,b)]
        assert i!=j
        def deck(v):
            overlap = np.array([v*np.roll(v,-d) for d in range(n)])
            return overlap@overlap.T
        left,right = deck(x[i]),deck(x[j])
        same = int(np.array_equal(left,right))
        difference = np.argwhere(left!=right)
        u,v = difference[0] if len(difference) else (1,6)
        for channel,(values,keys) in records.items():
            example.writerow((n,tag,taps,gain,channel," ".join(map(str,a))," ".join(map(str,b)),
                              values[i],values[j],int(keys[i]==keys[j]),same,u,v,left[u,v],right[u,v]))


def study(n,exact,precision,example,spatial,global_read):
    x = rings(n)
    groups = {"all":np.ones(len(x),bool),"half":x.sum(axis=1)==n//2}
    def report(taps,channel,gain,keys):
        for name,which in groups.items():
            stats = summarize(keys,which)
            width = "pairs" if channel=="power" else str(min(taps-1,2*n//3))
            reference_count = spatial[n,name,width] if channel!="peak" else ""
            exact.writerow((n,name,taps,channel,gain,*stats,reference_count))
    for taps,cube,square in polynomials(x):
        if taps==n:
            break
        keys = labels(cube)
        report(taps,"cube","1/e",keys)
        if n==16:
            u = np.ones(taps,np.int64)
            _,values = readout(cube,n*np.convolve(u,np.convolve(u,u)),"1/e",False)
            compare(example,n,x,taps,"1/e",{"cube":(values,keys)})
    all_channels = channels(x,cube,square)
    for gain in GAINS:
        records = {}
        active = all_channels.copy()
        if gain in PEAK:
            active["peak"] = peak(x,gain)
        for channel,(coeff,den) in active.items():
            keys = exact_labels(coeff,gain)
            report(n,channel,gain,keys)
            if channel=="power":
                continue
            q,values = readout(coeff,den,gain,channel in ("spin","center"))
            records[channel] = values,keys
            for bits in BITS:
                bins = labels(q>>(max(BITS)-bits))
                for name,which in groups.items():
                    precision.writerow((n,name,channel,gain,bits,*summarize(bins,which),
                                        global_read[n,name,bits]))
        compare(example,n,x,n,gain,records)
    print("99  ",n,"slots,",len(x),"rotation classes",flush=True)


def output(f,header):
    writer = csv.writer(f,lineterminator="\n")
    writer.writerow(header.split())
    return writer


def main():
    spatial,global_read = reference()
    with (HERE/"classes.csv").open("w",newline="") as a, \
         (HERE/"precision.csv").open("w",newline="") as b, \
         (HERE/"examples.csv").open("w",newline="") as c:
        exact = output(a,"n group taps channel gain "+STATS+" reference_distinct")
        precision = output(b,"n group channel gain bits "+STATS+" reference_singletons")
        example = output(c,"n witness taps gain channel mask_a mask_b value_a value_b tie "
                         "same_triples offset1 offset2 count_a count_b")
        for n in range(3,20):
            study(n,exact,precision,example,spatial,global_read)


if __name__=="__main__":
    main()
