"""Verify the seven-slot mechanism using independent word and propagation methods."""
from collections import Counter, defaultdict
import csv
from itertools import product
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open() as f:
        return list(csv.DictReader(f))


def ints(text):
    return tuple(map(int,text.split()))


def cases():
    yield from (("sparse",3,3,k) for k in (3,5,7,11))
    yield from (("general",p,q,k) for p,q,k in product(range(3,8,2),repeat=3))
    for args in [(9,9,3),(11,5,3),(13,3,5),(15,7,3),(17,3,3)]:
        yield ("general",*args)
    yield ("mirror",3,3,4)


def inputs(family,p,q,ell):
    n = p*q*ell
    if family=="mirror":
        return ((0,2,4,6,9,20,22,33),(0,2,4,7,13,16,18,20)),(),(2,4)
    A = tuple(2*p*j for j in range(q))
    if family=="sparse":
        masks = [tuple(sorted(A+tuple(9*k+j for k in range(ell)))) for j in (1,7)]
        return masks,(),(4,)
    period = [0]*(p*q)
    for block in range(q-2):
        if block%2==0:
            for s in range(1,p):
                period[p*block+s] = 1
    for s in range(1,p,2):
        period[(q-2)*p+s] = 1
    masks = []
    for j in (0,1):
        slots = period*ell
        for i in A:
            slots[i] = 1
        masks.append(tuple(i for i,t in enumerate(slots) if t))
        period = period[-p:]+period[:-p]
    return masks,tuple(i for i in range(p) if i%2),tuple(range(2,2*p,2))


def histogram(points,n,k):
    row = sum(1<<i for i in points)
    doubled = row | (row<<n)
    return Counter((doubled>>i)%2**k for i in range(n))


def cases_table():
    rows = read("words")
    assert len(rows)==37
    for i,(args,row) in enumerate(zip(cases(),rows,strict=True)):
        family,p,q,ell = args
        n = p*q*ell
        assert (family,p,q,ell,n)==(row["family"],*(int(row[c]) for c in ("p","q","ell","n")))
        masks,C,E = inputs(*args)
        assert i==int(row["id"]) and (C,E)==(ints(row["fixed"]),ints(row["middle"]))
        X,Y = masks
        assert (X,Y)==(ints(row["X"]),ints(row["Y"]))
        assert len(X)==len(Y)
        if family=="mirror":
            assert all({(s-j)%n for j in S}==set(S) for s,S in zip((6,20),masks))
        assert Counter((a-b)%n for a in X for b in X)==Counter((a-b)%n for a in Y for b in Y)
        assert not int(row["pair_error"])
        assert int(row["first"])==2*p+1
        for k in range(1,2*p+1):
            assert histogram(X,n,k)==histogram(Y,n,k)
        A = histogram(X,n,2*p+1)
        A.subtract(histogram(Y,n,2*p+1))
        delta = {w:s for w,s in A.items() if s}
        fixed,extra = (sum(1<<j for j in group) for group in (C,E))
        probes = {}
        for w in range(8):
            code = fixed+(w&1)+(extra if w&2 else 0)+((w>>2)<<(2*p))
            probes[code] = 1 if w.bit_count()%2 else -1
        saved = {}
        for pair in row["exceptions"].split():
            value,key = pair.split(":")
            assert len(key)==2*p+1
            saved[int(key[::-1],2)] = int(value)
        assert delta==saved==probes and not int(row["probe_error"])
        assert [int(row[k]) for k in ("at_least_1","at_least_2","at_least_3","parity")]==[1,-2,1,4]
        # The 8 truth values split into two groups of 4 with opposite signs.
        ways = Counter(a.count(1)-b.count(1) for a in product((0,1),repeat=4)
                       for b in product((0,1),repeat=4))
        assert tuple(ways[k] for k in range(-4,5))==ints(row["assignments"])
        assert ways[0]==70 and (20,-2,1)==tuple(int(row[k]) for k in ("monotone","low","high"))
        yield i,family,p,n,masks,C,E,probes


def kernels(p,last):
    for name in ("uniform","half","reverse","motion","matched","no_left","no_middle","no_right"):
        w = [0]*(2*p+1)
        if name=="motion":
            w[p] = 1
            for _ in range(p):
                w = [a+b for a,b in zip([0]+w[:-1],w[1:]+[0])]
        elif name=="uniform":
            w = [1]*len(w)
        elif name in ("half","reverse"):
            w[0] = 1
            for j in range(2*p):
                w[j+1] = 2*w[j]
            if name=="reverse":
                w.reverse()
        else:
            w[0],w[last],w[-1] = map(int,(name!="no_left",name!="no_middle",name!="no_right"))
        yield name,w


def moments(S,n,w,motion,center):
    if motion:
        y = [int(i in S) for i in range(n)]
        for _ in range(len(w)//2):
            y = [y[i-1]+y[(i+1)%n] for i in range(n)]
    else:
        y = [0]*n
        for i in S:
            for j,v in enumerate(w):
                y[i-j] += v
    return [sum(t**k for t in y) for k in range(1,5)]+[sum((2*t-center)**4 for t in y)]


def filters(rows,cases):
    assert len(rows)==8*len(cases)
    by_key = {(int(r["id"]),r["kernel"]):r for r in rows}
    for i,family,p,n,masks,C,E,_ in cases:
        for label,w in kernels(p,max(E)):
            r = by_key[i,label]
            a,b,c,s = w[0],sum(w[j] for j in E),w[-1],sum(w[j] for j in C)
            assert tuple(int(r[k]) for k in "abcs")==(a,b,c,s) and int(r["total"])==sum(w)
            M,N = (moments(S,n,w,label=="motion",2*s+a+b+c) for S in masks)
            gap = [u-v for u,v in zip(M,N)]
            assert gap==[int(r[k]) for k in ("linear","square","cube","quartic","even4")]
            assert gap==[0,0,6*a*b*c,12*a*b*c*(2*s+a+b+c),0]
            assert gap[2:4]==[int(r["predicted_cube"]),int(r["predicted_quartic"])]
            assert float(r["mean_gap"])==gap[2]/(sum(w)**3*n)
            assert 9*gap[2]<=2*sum(w)**3
            if label=="matched":
                assert 9*gap[2]==2*sum(w)**3


def automata(rows,cases,details=False):
    assert len(rows)==256*len(cases)
    table = np.array([[int(k) for k in f"{i:08b}"[::-1]] for i in range(256)],dtype=np.uint8)
    sym = np.all(table==table[:,[0,4,2,6,1,5,3,7]],axis=1)
    rule = np.arange(256)[:,None,None]
    by_key = {(int(r["id"]),int(r["rule"])):r for r in rows}
    summary = defaultdict(set)
    for i,family,p,n,masks,C,E,probe in cases:
        row = np.zeros((256,2,n),np.uint8)
        for k,points in enumerate(masks):
            row[:,k,list(points)] = 1
        smaller = np.array([[(w>>j)&1 for j in range(2*p+1)] for w in probe],np.uint8)[None,:,:]
        counts = np.zeros((2*p+2,256,2),np.int64)
        for t in range(2*p+2):
            counts[t] = row.sum(axis=2)
            if t<2*p+1:
                code = 4*np.roll(row,1,axis=2)+2*row+np.roll(row,-1,axis=2)
                row = table[rule,code]
            if t<p:
                code = 4*smaller[:,:,:-2]+2*smaller[:,:,1:-1]+smaller[:,:,2:]
                smaller = table[rule,code]
        pred = smaller[:,:,0] @ np.array(list(probe.values()),np.int64)
        gaps = counts[:,:,0]-counts[:,:,1]
        assert np.all(gaps[:p]==0) and np.array_equal(gaps[p],pred)
        assert np.max(np.abs(pred))<=4 and pred[90]==(4 if family=="sparse" else 0)
        first = np.where(np.any(gaps!=0,axis=0),np.argmax(gaps!=0,axis=0),-1)
        for k in range(256):
            r = by_key[i,k]
            assert tuple(int(r[f]) for f in ("symmetric","before","prediction","X","Y","first","last"))==(
                int(sym[k]),0,pred[k],*counts[p,k],first[k],gaps[-1,k])
        if details:
            key = (family,p)
            summary[key].add((np.count_nonzero(pred),np.count_nonzero(pred[sym]),
                              np.count_nonzero(first>p),np.count_nonzero(gaps[-1]),
                              np.count_nonzero(np.abs(pred)==4)))
    for k,v in summary.items():
        print("Family and reach",k,"at contact, symmetric, later, last, saturated",sorted(v))


def check(details=False):
    cases = list(cases_table())
    filters(read("filters"),cases)
    automata(read("ca"),cases,details)
    print("104  Verified 37 mask pairs, 296 filter tests and 9,472 local rule comparisons.")


if __name__=="__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    check("--details" in sys.argv)
