"""Study 178 independently tested by measured coordinates and integer traces."""
from collections import defaultdict
import csv
from itertools import combinations, permutations, product
from pathlib import Path


HERE = Path(__file__).resolve().parent
DIGIT = 18
BASE = 1<<DIGIT


def table(name,header):
    with (HERE/(name+".csv")).open() as stream:
        r = csv.reader(stream)
        assert next(r)==header.split()
        for row in r:
            yield tuple(map(int,row))


def necklaces(n,k):
    if not k:
        yield 0
        return
    seen = set()
    for tail in combinations(range(1,n),k-1):
        pts = (0,*tail)
        mask = 1+sum(1<<z for z in tail)
        if mask in seen:
            continue
        orbit = {sum(1<<((x-u)%n) for x in pts) for u in pts}
        seen.update(orbit)
        yield min(orbit)


def index(s,t):
    return DIGIT*(s*(s-1)//2+t-1)


def packed(n,K,x):
    # Direct window counts and all measured entries, packed in
    # increasing order of t inside increasing s.
    w = x|(x<<n)
    z = [0]*n
    answer = 0
    assert n*K**3<BASE
    for s in range(1,K+1):
        mask = (1<<s)-1
        row = [(w>>(i+n-s)&mask).bit_count() for i in range(n)]
        tot = 0
        for i,c in enumerate(row):
            z[i] += c<<(DIGIT*(s-1))
            tot += c*c*z[i]
        answer |= tot<<index(s,1)
    return answer


def test(n,k):
    K,h = n*2//3,n//3
    coords = [(s,t) for s in range(1,K+1) for t in range(1,s+1)]
    retained = [(s,t) for s,t in coords if t==1 or s==t or s+t<n or (n%3==0 and s+t==n)]
    mask = sum((BASE-1)<<index(s,t) for s,t in retained)
    groups = defaultdict(list)
    tables = {}
    for ring in necklaces(n,k):
        r = packed(n,K,ring)
        key = r&mask
        groups[key].append(ring)
        assert tables.setdefault(key,r)==r
    assert len(groups)==len(set(tables.values()))
    matches = []
    pairs = 0
    for x,a in groups.items():
        y = x+(2<<index(K,h))
        if y not in groups:
            continue
        u,v = tables[x],tables[y]
        # Compare every coordinate to the claimed sharp gap without
        # making an assumption about what happens outside the cutoff.
        numerators = []
        for s,t in coords:
            j = index(s,t)
            diff = abs(((u>>j)&(BASE-1))-((v>>j)&(BASE-1)))
            numerators.append(diff*K*K*h-2*s*s*t)
        if max(numerators)>0:
            continue
        assert max(numerators)==0
        pairs += 1
        for i,j in product(a,groups[y]):
            reflected = {sum(1<<((p-l)%n) for l in range(n) if i>>l&1) for p in range(n)}
            assert j in reflected
            matches.append((n,k,min(i,j),max(i,j),1))
    count = sum(map(len,groups.values()))
    return (n,k,count,len(groups),len(matches),pairs,len(matches)),sorted(matches)


def compare():
    data = table("census","n marks rings tables pairs table_pairs mirrors")
    examples = table("examples","n marks X Y reflected")
    total = found = 0
    for n in range(6,32):
        for k in range(n+1) if n<20 else [6]:
            expected,rows = test(n,k)
            assert next(data)==expected
            total += expected[2]
            for row in rows:
                assert row==next(examples)
                found += 1
    assert next(data,None) is next(examples,None) is None
    return total,found


def traces(n):
    # Sum the t-th powers of all primitive d-th roots by removing
    # contributions of proper divisors from the d-th power grid.
    out = {}
    for d in range(1,n+1):
        if n%d==0:
            out[d] = [(d if t%d==0 else 0)
                      -sum(v[t] for q,v in out.items() if d%q==0) for t in range(n)]
    return out[n]


def roots():
    data = table("roots","n prime tested zeros generator")
    total = 0
    for n in (*range(6,81),137):
        p = all(n%d for d in range(2,n))
        tr = traces(n)
        h = n//3
        x = (0,h-1,2*h-1+(n%3==2))
        missed = set()
        for j,k in product(range(1,n),repeat=2):
            l = (-j-k)%n
            if not l:
                continue
            u = [j*a+k*b+l*c for a,b,c in permutations(x)]
            # Trace of the squared magnitude of the difference between
            # the six-root sum and its conjugate. Proportional to
            # sum of cosines of differences minus cosines of sums.
            w = sum(tr[(r-s)%n]-tr[(r+s)%n] for r in u for s in u)
            assert w>=0
            if not w:
                missed.add((j,k,l))
            if p:
                centered = [3*t-sum(x) for t in x]
                assert sum((3*z)**3 for z in u)%n==(
                    81*j*k*l*centered[0]*centered[1]*centered[2])%n!=0
        if n%8 or not n%3:
            assert not missed
        else:
            assert len(missed)==12
            for t in missed:
                u = sorted(i*8//n for i in t)
                assert all(i*8%n==0 for i in t)
                assert u in ([1,3,4],[4,5,7])
        count = (n-1)*(n-2)
        total += count
        assert next(data)==(n,int(p),count,len(missed),2*int(n==8))
        assert sum(j==1 for j,k,l in missed)==2*int(n==8)
    assert next(data,None) is None
    return total


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    rings,pairs = compare()
    count = roots()
    print("178 checked",rings,"rings,",pairs,"pairs and",count,"frequency triples")
