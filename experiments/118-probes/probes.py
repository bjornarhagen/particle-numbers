"""Recover whole-ring interactions from differences of readings on matched pairs."""
from collections import Counter
import csv
from itertools import groupby, product
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
L = 11
SIZE = 1<<L
K = 3*max((L+2)//2,L-5)
N = 6*K
PAIRS = "probe w interior X Y marks pair_error word_error"
RESPONSES = "setting measure probe X Y gap recovered coefficient"
SPANS = ("setting measure stencil patch position tick slot merged_tick merged matched "
         "order terms boundary_error half_error mirror_error witness gap sparse reconstructed")
SOURCES = ("signed","unsigned_ac","unsigned_bd")
SMALL = ((0,1,6,10,12,19),(0,6,7,12,16,25))
SHAPES = tuple((w,i) for w in range(2,L) for i in range(1,1<<(w-1)))
CODES = np.array([(1<<w)+(i<<1)+1 for w,i in SHAPES])
REVERSE = [SHAPES.index((w,int(f"{i:0{w-1}b}"[::-1],2))) for w,i in SHAPES]
SPAN = np.array([j.bit_length()-(j&-j).bit_length()+1 if j else 0 for j in range(SIZE)])
ORDER = np.array([j.bit_count() for j in range(SIZE)])


def words(n,points):
    bits = "".join(str(int(j in points)) for j in range(n))
    s = bits*2
    return np.array([int(s[j:j+L],2) for j in range(n)],dtype=np.int32)


def lag_counts(points):
    mask = sum(1<<a for a in points)
    chain = mask | mask<<N
    return [(mask & (chain>>i)).bit_count() for i in range(N)]


def word_test(x,y,w,i):
    delta = Counter(x)
    delta.subtract(y)
    for shift in range(L-w):
        for a,b,c in product(range(2),repeat=3):
            code = ((a<<w)+(b*i<<1)+c)<<shift
            delta[code] -= (-1)**(3-a-b-c)
    return max(map(abs,delta.values()))


def inputs():
    info,pairs = [],[]
    for j,(w,i) in enumerate(SHAPES):
        interior = f"{i:0{w-1}b}"
        I = {d for d,bit in enumerate(interior,1) if bit=="1"}
        A = {0,w,K+w,2*K+w,4*K,5*K}
        fill = [K+d for d in range(1,K-L+w+1) if d!=w][:2*K//3-3-len(I)]
        B = {x+shift for x in I.union(fill) for shift in (0,3*K)}
        X,Y = A|B,A|{(a+K)%N for a in B}
        x,y = words(N,X),words(N,Y)
        errors = [abs(u-v) for u,v in zip(lag_counts(X),lag_counts(Y))]
        locations = [" ".join(map(str,sorted(P))) for P in (X,Y)]
        info.append((j,w,interior,*locations,len(X),max(errors),word_test(x,y,w,i)))
        pairs.append((x,y))
    return info,np.array(pairs)


def coefficients(tables):
    """Boolean inversion along the last axis, then sum translated products."""
    a = np.array(tables,copy=True,order="C")
    for j in range(L):
        parts = a.reshape(-1,2,1<<j)
        parts[:,1] -= parts[:,0]
    merged = np.zeros_like(a)
    merged[...,0] = a[...,0]
    for j in range(L):
        merged[...,1:1<<(L-j):2] += a[...,1<<j::2<<j]
    return a,merged


def width(a):
    return np.max((a!=0)*SPAN,axis=-1)


def recover(gaps):
    # The difference at the empty interior is zero by pair equality.
    output = []
    start = 0
    for w in range(2,L):
        n = 1<<(w-1)
        a = np.zeros(n,dtype=np.int64)
        a[1:] = gaps[start:start+n-1]
        for bit in range(w-1):
            block = a.reshape(-1,2,1<<bit)
            block[:,1] -= block[:,0]
        output.extend(a[1:])
        start += n-1
    return np.array(output)


def synthetic():
    x = np.array(list(product((0,1),repeat=L)),dtype=np.int64)
    a,b = x[:,0]*x[:,10],x[:,1]*x[:,5]*x[:,10]
    yield "constant",np.ones(SIZE,dtype=np.int64)
    yield "singleton",x[:,0]
    yield "pair",a
    yield "odd",a*(x[:,1]-x[:,9])
    yield "even",a*(x[:,1]+x[:,9])
    yield "translated",x[:,2]*x[:,4]*x[:,8]
    yield "and",x.prod(axis=1)
    yield "or",x.max(axis=1)
    yield "parity",x.sum(axis=1)%2
    yield "telescope",x[:,0]*x[:,4]*x[:,9]-b
    yield "cube",(x@(1<<np.arange(L)))**3
    for rule in (90,146):
        state = x
        for _ in range(5):
            nb = 4*state[:,:-2]+2*state[:,1:-1]+state[:,2:]
            state = (rule>>nb)&1
        yield "rule"+str(rule),state[:,0]


def batch(keys,codes,counts):
    # Rows with the same key describe a function on all 2^L inputs.
    permutation = np.argsort(keys)
    keys = keys[permutation]
    groups = np.r_[0,1+np.flatnonzero(np.diff(keys)),len(keys)]
    for j in range(0,len(groups)-1,128):
        end = min(j+128,len(groups)-1)
        where = permutation[groups[j]:groups[end]]
        labels = np.repeat(np.arange(end-j),np.diff(groups[j:end+1]))
        table = np.zeros((end-j,3,SIZE),dtype=np.int32)
        np.add.at(table,(labels,slice(None),codes[where]),counts[where])
        yield table


def maximum(keys,codes,counts):
    raw = np.zeros(3,dtype=int)
    ring = np.zeros(3,dtype=int)
    for table in batch(keys,codes,counts):
        a,c = coefficients(table)
        raw = np.maximum(raw,width(a).max(axis=0))
        ring = np.maximum(ring,width(c).max(axis=0))
    return raw,ring


def wave(stage,rows):
    B = 256 if stage<8 else 128
    log = []
    for row in rows:
        word = int(row["word"],2)
        events = np.fromstring(row["ticks"],sep=" ",dtype=int).reshape(-1,6)
        for t,x,a,b,c,d in events:
            assert a+b==c+d
            log.append((word,t,x,a+b,abs(a)+abs(b),abs(c)+abs(d)))
    if not log:
        for name in SOURCES:
            yield name,np.zeros(SIZE,dtype=int),(0,)*7
        return
    codes,t,x,s,u,v = np.array(log,dtype=int).T
    counts = np.column_stack((s,u,v))
    patch,_ = maximum(B*t+x,codes,counts)
    position,_ = maximum(x,codes,counts)
    tick,overall = maximum(t,codes,counts)
    causal = 1+(x+t-1)//B-(x-t)//B
    stencil = (causal[:,None]*(counts!=0)).max(axis=0)
    table = np.zeros((3,SIZE),dtype=np.int64)
    edge = np.zeros_like(table)
    np.add.at(table.T,codes,counts)
    np.add.at(edge.T,codes[x==0],counts[x==0])
    boundary = np.max(abs(edge[:,1::2]-edge[:,::2]),axis=1)
    # Twice the original response. The boundary on the right shifts to the next slot.
    half = 2*table-edge+edge[:,(np.arange(SIZE)<<1)%SIZE]
    _,error = coefficients(half-2*table)
    for j,name in enumerate(SOURCES):
        yield name,table[j],(stencil[j],patch[j],position[j],tick[j],overall[j],
                             boundary[j],np.max(abs(error[j])))


def detectors():
    for name,table in synthetic():
        yield -1,name,table,("",)*7
    path = HERE/"library.csv"
    if not path.exists():
        path = HERE.parent/"103-neighborhoods"/path.name
    with path.open() as f:
        for stage,rows in groupby(csv.DictReader(f),key=lambda r:int(r["setting"])):
            for name,table,metadata in wave(stage,rows):
                yield stage,name,table,metadata


def sparse_differences(small):
    z = CODES << np.array([L-1-w for w,i in SHAPES])
    x,y = (np.sum((words[:,None]&z)==z,axis=0) for words in small)
    return x-y


def measure(detector,cases,small,features):
    stage,name,table,metadata = detector
    stencil,patch,position,tick,overall,boundary,half = metadata
    a,c = coefficients(table)
    X,Y = table[cases].sum(axis=2).T
    gap = X-Y
    recovered = recover(gap)
    rows = [(stage,name,j,x,y,x-y,h,c[code]) for j,(x,y,h,code) in
            enumerate(zip(X,Y,recovered,CODES,strict=True))]
    # At a maximal nonzero span, retain the earliest nonzero comparison.
    k = int(width(c*(ORDER>=3)))
    witness = next((j for j,(w,_) in enumerate(SHAPES) if w+1==k and gap[j]),"")
    difference = gap[witness] if witness!="" else ""
    mirror = max(abs(gap+gap[REVERSE]))
    sparse = table[small[0]].sum()-table[small[1]].sum()
    summary = (stage,name,stencil,patch,position,tick,width(a),overall,width(c),k,
               max(ORDER*(c!=0)),np.count_nonzero(c[CODES]),boundary,half,mirror,
               witness,difference,sparse,features@recovered)
    return rows,summary


def write(name,header,rows):
    with (HERE/name).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run():
    info,cases = inputs()
    small = [words(27,points) for points in SMALL]
    features = sparse_differences(small)
    responses,spans = [],[]
    for detector in detectors():
        rows,summary = measure(detector,cases,small,features)
        responses.extend(rows)
        spans.append(summary)
    write("pairs.csv",PAIRS,info)
    write("responses.csv",RESPONSES,responses)
    write("spans.csv",SPANS,spans)
    print(f"118  Recorded {len(info):,} pairs, {len(responses):,} comparisons, "
          f"{len(spans)} detectors.")


if __name__=="__main__":
    run()
