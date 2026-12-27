"""Audit the paired readings using finite differences and explicit word counts."""
from collections import Counter, defaultdict
import csv
from itertools import groupby
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
L = 11
SIZE = 1<<L
WAVES = ("signed","unsigned_ac","unsigned_bd")
WIDTHS = range(2,L)
QUERIES = [(w,f"{i:0{w-1}b}") for w in WIDTHS for i in range(1,1<<(w-1))]
SMALL = ({0,1,6,10,12,19},{0,6,7,12,16,25})


def read(name):
    path = HERE/(name+".csv")
    if name=="library" and not path.exists():
        path = HERE.parent/"103-neighborhoods"/path.name
    with path.open() as f:
        yield from csv.DictReader(f)


def codes(bits):
    current = 0
    row = []
    for mark in bits+bits[:L-1]:
        current = (2*current+mark)%SIZE
        row.append(current)
    return row[L-1:]


def lags(bits):
    n = len(bits)
    where = [j for j,b in enumerate(bits) if b]
    return Counter((x-y)%n for x in where for y in where)


def pairs():
    n = 108
    cases = []
    for j,(row,(w,I)) in enumerate(zip(read("pairs"),QUERIES,strict=True)):
        assert (int(row["probe"]),int(row["w"]),row["interior"])==(j,w,I)
        assert int(row["marks"])==24 and row["pair_error"]==row["word_error"]=="0"
        A = {0,w,18+w,36+w,72,90}
        fill = [x for x in range(19,26+w) if x!=18+w][:9-I.count("1")]
        block = set(fill) | {j+1 for j,c in enumerate(I) if c=="1"}
        X,Y = ([int(x in A or (x-shift)%54 in block) for x in range(n)] for shift in (0,18))
        assert sum(X)==sum(Y)==24 and lags(X)==lags(Y)
        for key,mask in zip(("X","Y"),(X,Y)):
            assert [a for a,b in enumerate(mask) if b]==list(map(int,row[key].split()))
        x,y = codes(X),codes(Y)
        for length in range(1,w+2):
            counts = [Counter(u>>(L-length) for u in seq) for seq in (x,y)]
            if length<=w:
                assert counts[0]==counts[1]
            else:
                ends = (1<<w)+1
                assert counts[0][ends]+1==counts[1][ends]
        # All eleven-bit discrepancies must be the translated endpoint contrasts.
        expected = Counter()
        for start in range(L-w):
            for left,right,sign in (("1","1",1),("1","0",-1),("0","1",-1),("0","0",1)):
                for bits,weight in ((I,sign),("0"*(w-1),-sign)):
                    key = "0"*start+left+bits+right+"0"*(L-w-1-start)
                    expected[int(key,2)] += weight
        delta = Counter(x)
        delta.subtract(y)
        assert delta==expected
        cases.append((x,y))
    for length,all_queries,odd in ((11,1013,465),(7,57,21)):
        probe = [s for w,s in QUERIES if w<length]
        assert len(probe)==all_queries and sum(s<s[::-1] for s in probe)==odd
    return np.array(cases)


def control(word):
    x = tuple(map(int,word))
    def triple(i,j,k):
        return x[i]*x[j]*x[k]
    def gate(rule):
        u = x
        for _ in range(5):
            if rule==90:
                u = tuple(a^c for a,c in zip(u,u[2:]))
            else:
                u = tuple((a&c) if b else (a^c) for a,b,c in zip(u,u[1:],u[2:]))
        return u[0]
    return {"constant":1,"singleton":x[0],"pair":x[0]*x[10],
            "odd":triple(0,1,10)-triple(0,9,10),"even":triple(0,1,10)+triple(0,9,10),
            "translated":triple(2,4,8),"and":int(all(x)),"or":int(any(x)),"parity":sum(x)%2,
            "telescope":triple(0,4,9)-triple(1,5,10),"cube":int(word[::-1],2)**3,
            "rule90":gate(90),"rule146":gate(146)}


def derivatives(table):
    # First bit with a nonzero factor. Each difference fixes all earlier bits at zero.
    for r in range(L-1,-1,-1):
        t = 1<<r
        yield r,table[...,t:2*t]-table[...,:t]


def anchored(table):
    """One copy of every translated product, with its first input fixed to one."""
    out = np.zeros((*table.shape[:-1],SIZE//2),dtype=np.int64)
    for r,v in derivatives(table):
        # The r-bit suffix of this derivative becomes the high r bits of the suffix.
        out.reshape(*table.shape[:-1],1<<r,-1)[:] += v[...,None]
    return out


def reach(delta,r):
    """Span of the leftmost-bit interactions, using runs of equal suffix values."""
    result = np.any(delta!=0,axis=(0,-1)).astype(int)
    if r:
        changed = np.any(delta[...,1:]!=delta[...,:-1],axis=0)
        # A span of k would make delta constant on each block of 2^(r+1-k).
        need = np.array([r+2-(j&-j).bit_length() for j in range(1,1<<r)])
        result = np.maximum(result,np.max(changed*need,axis=-1))
    return result


def raw_span(table):
    return np.max([reach(v,r) for r,v in derivatives(table)],axis=0)


def group_spans(groups,whole=False):
    raw = np.zeros(3,dtype=int)
    ring = np.zeros(3,dtype=int)
    chunks = list(groups.values())
    for j in range(0,len(chunks),64):
        group = chunks[j:j+64]
        table = np.zeros((len(group),3,SIZE),dtype=int)
        for k,items in enumerate(group):
            for word,values in items:
                table[k,:,word] += values
        raw = np.maximum(raw,raw_span(table))
        if whole:
            ring = np.maximum(ring,reach(anchored(table),L-1))
    return raw,ring


def waves(stage,rows):
    B = 16*(16 if stage<8 else 8)
    locations,ticks,patches = defaultdict(list),defaultdict(list),defaultdict(list)
    totals = np.zeros((3,SIZE),dtype=int)
    limits = [0,0,0]
    remaining = set(range(SIZE))
    for row in rows:
        word = int(row["word"],2)
        remaining.remove(word)
        seq = tuple(map(int,row["ticks"].split()))
        for i in range(0,len(seq),6):
            tick,x,a,b,c,d = seq[i:i+6]
            assert a+b==c+d and 0<tick<=5*B and 0<=x<B
            values = (a+b,abs(a)+abs(b),abs(c)+abs(d))
            entry = word,values
            locations[x].append(entry)
            ticks[tick].append(entry)
            patches[(x,tick)].append(entry)
            totals[:,word] += values
            span = (tick-x+B-1)//B+(x+tick+B-1)//B
            for j,q in enumerate(values):
                if q:
                    limits[j] = max(limits[j],span)
    assert not remaining
    edge = np.zeros_like(totals)
    for (x,t),items in patches.items():
        if x==0:
            reading = dict(items)
            for word,values in items:
                assert reading[word^1]==values
                edge[:,word] += values
    assert np.array_equal(edge[:,::2],edge[:,1::2])
    split = 2*totals-edge+np.tile(edge[:,::2],(1,2))
    assert np.array_equal(anchored(split),2*anchored(totals))
    local,_ = group_spans(patches)
    position,_ = group_spans(locations)
    tick,merged = group_spans(ticks,True)
    for i,name in enumerate(WAVES):
        info = limits[i],local[i],position[i],tick[i],merged[i],0,0
        yield stage,name,totals[i],info


def detectors():
    values = [control(f"{x:011b}") for x in range(SIZE)]
    for name in values[0]:
        yield -1,name,np.array([r[name] for r in values]),("",)*7
    rows = groupby(read("library"),key=lambda r:int(r["setting"]))
    for expected,(stage,records) in zip(range(16),rows,strict=True):
        assert stage==expected
        yield from waves(stage,records)


def subset_coefficients(f):
    """Evaluate the interior alternating sums explicitly, including the empty input."""
    out = []
    for w,I in QUERIES:
        active = int(I,2)
        value = 0
        s = active
        while True:
            j = s<<(L-w)
            sign = (-1)**((active^s).bit_count())
            value += sign*(f[j+(1<<(L-w-1))]-f[j])
            if s==0:
                break
            s = (s-1)&active
        out.append(int(value))
    return out


def small_counts(bits):
    counts = []
    for _,s in QUERIES:
        positions = [j for j,x in enumerate("1"+s+"1") if x=="1"]
        counts.append(sum(all((i+j)%27 in bits for j in positions) for i in bits))
    return np.array(counts)


def check_table(detector,summary,rows,cases,sparse,features):
    setting,name,table,metadata = detector
    assert (int(summary["setting"]),summary["measure"])==(setting,name)
    keys = "stencil patch position tick merged_tick boundary_error half_error".split()
    assert [summary[k] for k in keys]==list(map(str,metadata))
    slot = int(raw_span(table[None,None,:])[0])
    f = anchored(table)
    merged = int(reach(f[None,None,:],L-1)[0])
    coeff = subset_coefficients(f)
    active = [(w,s) for (w,s),v in zip(QUERIES,coeff) if v]
    matched = max([0]+[w+1 for w,s in active])
    order = max([int(f[0]!=0),2*int(any(f[1<<j]!=f[0] for j in range(L-1)))]
                +[2+s.count("1") for w,s in active])
    assert [int(summary[k]) for k in ("slot","merged","matched","order","terms")]==[
        slot,merged,matched,order,len(active)]
    if setting>=0:
        stencil,patch,position,tick,both,*_ = metadata
        assert matched<=merged<=slot<=min(position,tick)<=patch<=stencil<=11
        assert merged<=both<=tick
    X,Y = table[cases].sum(axis=-1).T
    D = {}
    for j,((w,s),x,y,c) in enumerate(zip(QUERIES,X,Y,coeff,strict=True)):
        row = next(rows)
        assert (int(row["setting"]),row["measure"])==(setting,name)
        assert [int(row[k]) for k in ("probe","X","Y","gap","recovered","coefficient")]==[
            j,x,y,x-y,c,c]
        D[w,s] = x-y
    peak = max(abs(v+D[w,s[::-1]]) for (w,s),v in D.items())
    assert int(summary["mirror_error"])==peak
    if (name=="signed" and setting%8<4) or name=="odd":
        selected = {key:v for key,v in D.items() if key[1]<key[1][::-1]}
        assert len(selected)==465 and peak==0
        assert all(d==selected.get((w,s),-selected.get((w,s[::-1]),0)) for (w,s),d in D.items())
    hits = [(j,D[w,s]) for j,(w,s) in enumerate(QUERIES) if D[w,s]]
    assert max([0]+[QUERIES[j][0]+1 for j,d in hits])==matched
    witness = next(((j,d) for j,d in hits if QUERIES[j][0]+1==matched),("",""))
    assert (summary["witness"],summary["gap"])==tuple(map(str,witness))
    a,b = (table[M].sum() for M in sparse)
    assert int(summary["sparse"])==int(summary["reconstructed"])==a-b==features@coeff
    if name in {"constant","singleton","pair","telescope"}:
        assert matched==0 and not hits
    if name=="telescope":
        assert slot==10 and merged==0
    if name=="and":
        assert hits==[(1012,1)] and order==11 and a-b==0
    return slot,merged,matched


def check(details=False):
    cases = pairs()
    small = [codes([int(i in M) for i in range(27)]) for M in SMALL]
    features = small_counts(SMALL[0])-small_counts(SMALL[1])
    assert all(v==0 for (_,s),v in zip(QUERIES,features) if s.count("1")>4)
    summaries,responses = read("spans"),read("responses")
    count = 0
    for detector,row in zip(detectors(),summaries,strict=True):
        values = check_table(detector,row,responses,cases,small,features)
        count += 1
        if details:
            print(row["setting"],row["measure"],"slot, merged, matched",*values)
    assert next(responses,None) is None and count==61
    print(f"118  Verified {len(cases):,} pairs and {count*len(cases):,} readings on {count} detectors.")


if __name__=="__main__":
    import sys
    if not __debug__:
        raise SystemExit("Run without -O for verification")
    check("--details" in sys.argv)
