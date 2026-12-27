"""Verify study 162 by integer polynomial products and direct bit counts."""
from collections import Counter
import csv
from itertools import combinations
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent


def read(name,header):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==header.split()
        yield from data


def check(data,*expected):
    row = next(data)
    assert row==list(map(str,expected)),(row,expected)


def masks(n,k):
    seen = set()
    for w in combinations(range(n),k):
        mask = sum(1<<u for u in w)
        if mask in seen:
            continue
        yield mask
        for j in range(n):
            seen.add((mask>>j | mask<<(n-j))&((1<<n)-1))
    assert len(seen)==comb(n,k)


def deck(n,points):
    # Direct counts of marked triples in both directions.
    T = Counter(((i-j)%n,(i-k)%n) for i in points for j in points for k in points)
    return tuple(T[i,j] for i in range(n) for j in range(n))


def extract(n,x):
    # Evaluate every register as an integer polynomial in a large base.
    # No carries in its cubic sums. Check the identities coefficientwise
    # before specializing the retention, including the algebraic case.
    K = 2*n//3
    shift = (n*K**3).bit_length()+5
    b = 1<<shift
    taps = [sum(b**((i-j)%n) for j in x) for i in range(n)]
    y = {(0,0):0}
    windows = [[0]*n]
    for l in range(1,K+1):
        row = [v%(b**l) for v in taps]
        windows.append(row)
        squares = [v*v for v in row]
        for j in range(l+1):
            y[l,j] = sum(z*w for z,w in zip(squares,windows[j],strict=True))

    T = deck(n,x)
    known = {}
    def put(p,q,z):
        for i,j in ((p,q),(p-q,-q),(-p,q-p)):
            i,j = i%n,j%n
            known[i,j] = known[j,i] = z
            assert T[i*n+j]==z
    put(0,0,y[1,1])
    for s in range(1,K):
        L = y[s+1,s+1]-(1+b**3)*y[s,s]+b**3*y[s-1,s-1]
        factors,rem = divmod(L,3*b**s)
        assert not rem
        put(s,0,factors%b)
        put(s,s,factors//b**s)
        assert known[s,0]==known[s,s]
        for t in range(1,s):
            a = y[s+1,t+1]-y[s+1,t]-y[s,t+1]+y[s,t]
            c = y[s,t]-y[s,t-1]-y[s-1,t]+y[s-1,t-1]
            val,rem = divmod(a-b**3*c,2*b**(s+t))
            assert not rem and factors//b**t%b==2*val
            put(s,t,val)
    p = n//3
    for lag in ((p-1,p) if n%3==1 else (p,)):
        gaps = [j for j in range(n) if (lag,j) not in known]
        if gaps:
            absent = len(x)*known[lag,0]-sum(known.get((lag,j),0) for j in range(n))
            val,rem = divmod(absent,len(gaps))
            assert not rem
            for j in gaps:
                put(lag,j,val)
    assert len(known)==n*n
    return T,y,shift


def evaluate(v,r,degree,shift):
    digits = []
    while v:
        digits.append(v&((1<<shift)-1))
        v >>= shift
    if r=="1":
        return sum(digits)
    if r=="half":
        return sum(d<<(degree-j) for j,d in enumerate(digits))
    if r=="2":
        return sum(d<<j for j,d in enumerate(digits))
    assert r=="beta"
    a,b,c = 0,0,0
    for d in reversed(digits):
        a,b,c = d+c,a,b-c
    return a,b,c


def compare(rows,name,n,r,sample):
    K = 2*n//3
    catalog,diags,tally = {},set(),Counter()
    signatures = []
    for x in sample:
        T,y,shift = extract(n,x)
        tri = tuple(tuple(evaluate(y[s,t],r,2*s+t-3,shift)
                          for t in range(1,s+1)) for s in range(1,K+1))
        assert catalog.setdefault(tri,T)==T
        tally[T] += 1
        signatures.append(tri)
        diags.add(tuple(row[-1] for row in tri))
    assert len(catalog)==len(tally)
    first = 0
    if name!="all":
        a,b = signatures
        assert len(diags)==1
        first = next((i for i in range(1,K+1) if a[i-1]!=b[i-1]),0)
        if name=="mirror":
            assert first==K
        elif name=="run":
            assert first==7
        elif name=="spread":
            assert first>7
        else:
            assert name=="triple" and not first
    pairs = sum(comb(v,2) for v in tally.values())
    check(rows,name,n,r,K,len(signatures),len(tally),len(diags),pairs,first)


def marks(n,gaps):
    assert sum(gaps)==n
    return [sum(gaps[:i]) for i in range(len(gaps))]


def triples():
    rows = read("triples","case n r K rings signatures diagonals collisions first")
    for n in range(6,14):
        x = [[i for i in range(n) if m>>i&1] for k in range(n+1) for m in masks(n,k)]
        for r in ("1","half","2"):
            compare(rows,"all",n,r,x)
    for n in range(6,61):
        p = n//3
        g = [p-1,p+(n%3==2)]
        g.append(n-sum(g))
        compare(rows,"mirror",n,"1",[marks(n,g),marks(n,g[::-1])])
    for r in ("beta","1"):
        for n,u in ((17,3),(137,43)):
            common = [3]*(u-2)
            compare(rows,"run",n,r,[marks(n,common+tail)
                                     for tail in ([1,2,2,4,1,4],[1,4,1,2,2,4])])
        blocks = [[3]*(k-1)+[1,4] for k in (9,10,11,13)]
        compare(rows,"spread",137,r,[marks(137,sum(v,[])) for v in (blocks,blocks[::-1])])
        for d in (1,2):
            pair = [[d*i for i in w] for w in ((0,1,3,4,5,8),(0,3,4,5,7,8))]
            compare(rows,"triple",12*d,r,pair)
    assert next(rows,None) is None


def raw(m):
    # Count marks directly in each window. Pack sums over t with
    # 16 bits per digit since 27*6**3 fits into a single digit.
    d = m | (m<<27)
    counts = [[(d>>(27+i-s)&((1<<s)-1)).bit_count() for s in range(1,19)]
              for i in range(27)]
    packed = [sum(v<<(16*j) for j,v in enumerate(row)) for row in counts]
    for s in range(1,19):
        vec = sum(p*row[s-1]**2 for p,row in zip(packed,counts,strict=True))
        yield [(vec>>(16*j))&65535 for j in range(s)]


def residues(m,Y):
    C = [(m&(m>>s|m<<(27-s))).bit_count() for s in range(18)]
    assert C[0]==6 and Y[0][0]==6
    diag = [0]+[row[-1] for row in Y]
    parity = [0]*18
    for s,row in enumerate(Y,1):
        if s>1:
            diff = diag[s]-2*diag[s-1]+diag[s-2]
            assert diff==3*(row[0]-Y[s-2][0]-C[s-1])
        assert row[-1]%6==0
        acc = 0
        for j in range(18):
            parity[j] ^= C[abs(j+1-s)]&1
            acc ^= parity[j]
            if j<s:
                assert acc==row[j]%2


def stress():
    for label in ("001101","001011"):
        x = marks(27,[4+int(c) for c in label])
        m = sum(1<<i for i in x)
        y = list(raw(m))
        residues(m,y)
        def value(s,t):
            return y[s-1][t-1]
        def delta(a):
            return a(4,3)-a(4,2)-a(3,3)+a(3,1)+a(2,2)-a(2,1)
        assert delta(value)==2*deck(27,x)[3*27+2]
        def noise6(s,t):
            return 6*value(s,t)+(1 if (s,t) in ((4,3),(3,1),(2,2)) else -1)
        assert delta(noise6)-6*delta(value)==6

        den = 100*18**2*17
        for direction in (1,-1):
            for s,row in enumerate(y,1):
                for t,a in enumerate(row,1):
                    step = 1 if t==1 else 6 if s==t else 2
                    assert 2*abs(direction*99*s*s*t)<step*den
            over = value(18,17)*den + direction*101*18**2*17
            assert abs(over-(value(18,17)+2*direction)*den)<den


def noise():
    stress()
    data = read("noise","places rings signatures collisions largest")
    totals = {k:Counter() for k in (3,4,5)}
    for m in masks(27,6):
        Y = list(raw(m))
        residues(m,Y)
        a = {k:[] for k in totals}
        for s,row in enumerate(Y,1):
            for t,v in enumerate(row,1):
                den = 27*s*s*t
                for k in a:
                    u,w = divmod(v*10**k,den)
                    a[k].append(u+int(w*2>=den))
                # Unique closest raw reading in its residue class.
                step = 1 if t==1 else 6 if s==t else 2
                assert 2*abs(v*100000-a[5][-1]*den)<step*100000
        for k,entries in a.items():
            totals[k][tuple(entries)] += 1
    for k,c in totals.items():
        assert c.total()==10966
        check(data,k,c.total(),len(c),sum(comb(v,2) for v in c.values()),max(c.values()))
    assert next(data,None) is None


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    triples()
    noise()
    print("162 checked all recovery identities, comparison tables and 10,966 rounded signatures")
