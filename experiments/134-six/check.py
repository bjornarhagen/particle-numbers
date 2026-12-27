"""Independent six-mark audit using gap triples and sliding integer memories."""
from collections import Counter, defaultdict
import csv
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name):
    with (HERE/(name+".csv")).open() as source:
        yield from csv.DictReader(source)


def audit_rows():
    def profile(x):
        return sum(x),sum(i*i for i in x)
    matches = defaultdict(set)
    for x in product(range(1,5),repeat=6):
        matches[profile(x)].add(tuple(sorted(x)))
    rows = {tuple(sorted(x)):profile((6,)+x) for x in product(range(2,5),repeat=5)}
    assert len(rows)==21
    kept = {}
    for r in read("overlaps"):
        key = tuple(map(int,r["D_off"]))
        p = int(r["sum"]),int(r["squares"])
        assert p==rows.pop(key)
        found = [tuple(map(int,s)) for s in r["B"].split()]
        assert sorted(matches[p])==found
        if found:
            kept[key] = found
    assert not rows and kept=={
        (2,2,2,3,3):[(1,1,4,4,4,4)],
        (3,3,3,3,3):[(1,4,4,4,4,4)]}


def necklaces(n):
    # Prefixes in lexicographic order with a fixed number of ones.
    word = [0]*(n+1)
    def extend(i,p,remain,x):
        if remain<0 or n+1-i<remain:
            return
        if i==n+1:
            if n%p==0:
                yield x,p
            return
        first = word[i-p]
        for j in range(first,2):
            word[i] = j
            yield from extend(i+1,p if j==first else i,remain-j,2*x+j)
    return extend(1,1,6,0)


def all_starts(x,n):
    shifts = []
    for i in range(n):
        shifts.append(x)
        x = (x>>1)+((x&1)<<(n-1))
    return shifts


def lags(x,n):
    return tuple((x&v).bit_count() for v in all_starts(x,n))


def triples(x,n):
    # Each three-point orbit is indexed by the cyclic list of its directed gaps.
    # An equilateral triple has a fixed common multiplicity factor of three.
    counts = Counter()
    for i,j,k in combinations((a for a in range(n) if x>>a&1),3):
        a,b,c = j-i,k-j,n+i-k
        counts[min((a,b,c),(b,c,a),(c,a,b))] += 1
    return counts


def contrast(x,y,n):
    assert x!=y and y not in all_starts(x,n) and lags(x,n)==lags(y,n)
    counts = triples(x,n)
    counts.subtract(triples(y,n))
    first = min((n+1-max(key) for key,c in counts.items() if c),default=None)
    # Binary search the exact-word histograms, including zero endpoints.
    a,b = all_starts(x,n),all_starts(y,n)
    low,high = 0,n
    while high-low>1:
        m = (low+high)//2
        def bucket(values):
            return sorted(z&((1<<m)-1) for z in values)
        if bucket(a)==bucket(b):
            low = m
        else:
            high = m
    return high,first


def integer_history(x,n):
    # Compute each length independently. Roll a fixed-length window around
    # the ring. Separately build the expected recurrence from intersections.
    rotations = all_starts(x,n)
    seed = [int(x>>i&1) for i in range(n)]
    P = [0]
    scale = 1
    for w in range(n):
        cur = sum(v*7**j for j,v in enumerate(seed[:w+1]))
        raw = 0
        for i in range(n):
            raw += cur**3
            assert cur%7==seed[i]
            cur = cur//7+seed[(i+w+1)%n]*scale
        if w==0:
            assert raw==x.bit_count()
        else:
            pair = x&rotations[w]
            C = pair.bit_count()
            assert 0<=C<=6
            code = sum((pair&rotations[j]).bit_count()*7**j for j in range(1,w))
            endpoint = C*(scale+1)+2*code
            assert raw==344*P[-1]-343*P[-2]+3*scale*endpoint
        P.append(raw)
        scale *= 7
    return P


def audit_size(row,n):
    groups = defaultdict(list)
    total = count = 0
    tested = {}
    for x,p in necklaces(n):
        starts = all_starts(x,n)
        assert min(starts)==x and len(set(starts))==p and x.bit_count()==6
        total += p
        count += 1
        groups[lags(x,n)].append(x)
        if n<=16:
            tested[x] = integer_history(x,n)
    assert total==comb(n,6)
    pairs = same = earlier = mirrors = 0
    max_word = None
    finite,ties = [],[]
    K = 2*n//3
    for group in groups.values():
        for x,y in combinations(sorted(group),2):
            pairs += 1
            w,q = contrast(x,y,n)
            max_word = max(max_word or 0,w)
            if n<=16:
                assert next((i for i in range(n+1) if tested[x][i]!=tested[y][i]),None)==q
            if q is not None:
                assert w<=q<=K
                same += int(q==w)
                earlier += int(q>w)
                finite.append((q,x,y,q-w))
            else:
                z = int(f"{x:0{n}b}"[::-1],2)
                mirrors += int(y in all_starts(z,n))
                ties.append((x,y))
    assert pairs==same+earlier+len(ties)
    if n%12:
        assert not ties
    else:
        d = n//12
        expected = (sum(1<<(j*d) for j in marks) for marks in
                    ((0,1,3,4,5,8),(0,3,4,5,7,8)))
        assert ties==[tuple(expected)] and mirrors==1
    max_cube = delay = left = right = None
    if finite:
        max_cube,left,right,_ = min(finite,key=lambda z:(-z[0],z[1],z[2]))
        delay = max(z[-1] for z in finite)
        if n>16:
            tested = {x:integer_history(x,n) for x in (left,right)}
            assert next(i for i in range(n+1) if tested[left][i]!=tested[right][i])==max_cube
    if n in (15,21,27):
        assert max_cube==K
    tied_masks = " ".join(f"{x}:{y}" for x,y in sorted(ties))
    expected = (n,count,pairs,same,earlier,len(ties),mirrors,tied_masks,
                max_word,max_cube,delay,left,right,len(tested))
    names = "n orbits lag_pairs same earlier ties mirror_ties tied_masks max_word max_cube max_delay X Y decoded"
    for key,v in zip(names.split(),expected,strict=True):
        assert row[key]==("" if v is None else str(v)),(n,key,row[key],v)
    return expected


def audit_control(row,n):
    scale = 1 if n==14 else n//12
    a,b = ((635,889) if n==14 else (315,441))
    def lift(x):
        return int("".join(z+"0"*(scale-1) for z in bin(x)[2:]),2)>>(scale-1)
    x,y = lift(a),lift(b)
    assert (n,x.bit_count(),scale,x,y)==tuple(int(row[k]) for k in ("n","marks","spacing","X","Y"))
    assert contrast(x,y,n)==(4*scale+1,None)
    assert int(row["word"])==4*scale+1 and row["cube"]==""
    for t,key,v in ((x,"quartet_X",0),(y,"quartet_Y",1)):
        bits = sum(1<<(j*scale) for j in (0,1,2,4))
        assert sum(u&bits==bits for u in all_starts(t,n))==int(row[key])==v
    assert int(row["decoded"])==(n<=120)
    if n<=120:
        assert integer_history(x,n)==integer_history(y,n)


def verify(details):
    audit_rows()
    counts = []
    for n,row in zip(range(6,31),read("sizes"),strict=True):
        values = audit_size(row,n)
        counts.append(values)
        if details:
            print("134",*values)
    for n,row in zip((12,24,36,120,1644,14),read("controls"),strict=True):
        audit_control(row,n)
    print("134 verified the two finite proof steps,",sum(v[1] for v in counts),
          "rings,",sum(v[2] for v in counts),"matched pairs and six controls.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable verification.")
    verify("--details" in sys.argv)
