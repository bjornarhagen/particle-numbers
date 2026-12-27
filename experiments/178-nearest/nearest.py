"""Study 178. Closest table pairs and exact frequency defects."""
from collections import defaultdict
import csv
from functools import lru_cache
from itertools import combinations, permutations, product
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,header,data):
    with (HERE/(name+".csv")).open("w",newline="") as out:
        w = csv.writer(out,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(data)


def witness(n):
    return (0,n//3-1,2*n//3-1)


def masks(n,m):
    if not m:
        yield 0
        return
    limit = (1<<n)-1
    for rest in combinations(range(1,n),m-1):
        x = 1+sum(1<<i for i in rest)
        if all(((x | x<<n)>>i)&limit>=x for i in rest):
            yield x


def mirror(x,n):
    flip = int(f"{x:0{n}b}"[::-1],2)
    return min(((flip | flip<<n)>>i)&((1<<n)-1) for i in range(n))


def deck(x,n):
    lags = [((x<<i)|(x>>(n-i)))&((1<<n)-1) for i in range(n)]
    return bytes((a&b&x).bit_count() for a in lags for b in lags)


def census():
    rows,examples = [],[]
    for n in range(6,32):
        A = sum(1<<j for j in witness(n))
        left,right = deck(A,n),deck(mirror(A,n),n)
        delta = [(i,x-y) for i,(x,y) in enumerate(zip(left,right,strict=True)) if x!=y]
        assert len(delta)==12
        for m in (range(n+1) if n<=19 else (6,)):
            groups = defaultdict(list)
            for x in masks(n,m):
                groups[deck(x,n)].append(x)
            links = []
            count = 0
            for T,first in groups.items():
                if any(T[i]<v for i,v in delta):
                    continue
                alternate = bytearray(T)
                for i,v in delta:
                    alternate[i] -= v
                last = groups.get(bytes(alternate))
                if last:
                    count += 1
                    for x,y in product(first,last):
                        links.append((*sorted((x,y)),int(mirror(x,n)==y)))
            ring_count = sum(map(len,groups.values()))
            rows.append((n,m,ring_count,len(groups),len(links),count,sum(t[2] for t in links)))
            examples.extend((n,m,*r) for r in sorted(links))
    return rows,examples


def divide(x,y):
    # Both monic in increasing degree.
    p = list(x)
    q = []
    while len(p)>=len(y):
        a = p.pop()
        q.append(a)
        for j,v in enumerate(reversed(y[:-1]),1):
            p[-j] -= a*v
    assert not any(p)
    return q[::-1]


@lru_cache(maxsize=None)
def phi(n):
    p = [-1]+[0]*(n-1)+[1]
    for d in range(1,n):
        if not n%d:
            p = divide(p,phi(d))
    assert len(p)-1==sum(gcd(i,n)==1 for i in range(n))
    if n>=3:
        v = abs(sum(z*(-1)**j for j,z in enumerate(p)))
        if n&(n-1):
            assert v%2==1
        else:
            assert v==2
    return p


def residues(n):
    # Remainders of 1,t,...,t^(n-1) at a primitive nth root.
    p = phi(n)
    row = [1]+[0]*(len(p)-2)
    values = []
    for i in range(n):
        values.append(row)
        row = [0]+row
        v = row.pop()
        row = [r-v*c for r,c in zip(row,p[:-1],strict=True)]
    assert row==values[0]
    return [[a-b for a,b in zip(values[j],values[-j],strict=True)] for j in range(n)]


def roots():
    for n in (*range(6,81),137):
        prime = len(phi(n))==n
        powers = residues(n)
        unit = {tuple(u*n//8 for u in perm)
                for pair in ((1,3,4),(7,5,4)) for perm in permutations(pair)
                if n%8==0 and n%3}
        _,a,b = witness(n)
        if prime:
            mean = (a+b)*pow(3,-1,n)%n
            cube = 81*(-mean)*(a-mean)*(b-mean)
        zeros = set()
        for k,l in product(range(1,n),repeat=2):
            m = (-k-l)%n
            if not m:
                continue
            exps = [(a*p+b*q)%n for p,q,_ in permutations((k,l,m))]
            if prime:
                assert sum(z**3 for z in exps)%n==cube*k*l*m%n!=0
            items = [powers[z] for z in exps]
            if all(sum(col)==0 for col in zip(*items,strict=True)):
                zeros.add((k,l,m))
        assert zeros==unit
        yield n,int(prime),(n-1)*(n-2),len(zeros),sum(k==1 for k,l,m in zeros)


def polynomial(terms):
    out = defaultdict(int)
    for t,u,v in terms:
        out[u,v] += t
    return {(a,b):c for (a,b),c in out.items() if c}


def multiply(f,g):
    return polynomial((v*w,i+k,j+l) for (i,j),v in f.items() for (k,l),w in g.items())


def combine(*terms):
    return polynomial((s*v,i,j) for s,f in terms for (i,j),v in f.items())


def conjugate(f):
    return {(-i,-j):v for (i,j),v in f.items()}


def identities():
    # Laurent polynomial identities for x,y,z=(xy)^(-1). Subtract
    # conjugates throughout, so twice i times the imaginary part.
    one = {(0,0):1}
    x,y,z = xyz = [{u:1} for u in ((1,0),(0,1),(-1,-1))]
    S = {u:1 for t in xyz for u in t}
    bar = conjugate(S)
    dS = combine((1,S),(-1,bar))
    for u in ((2,2,2),(-1,-1,-1),(2,-1,-1),(-1,2,-1),(-1,-1,2)):
        P = one
        for v,t in zip(u,xyz,strict=True):
            P = multiply(P,combine((1,one),(v,t)))
        assert combine((1,P),(-1,conjugate(P)))==combine((1 if sum(u)==0 else -2,dS))
    P = one
    V = one
    for t,s in zip(xyz,(y,z,x),strict=True):
        tt = multiply(t,t)
        P = multiply(P,combine((1,one),(-1,tt),(1,multiply(tt,t))))
        V = multiply(V,combine((1,one),(1,multiply(t,conjugate(s)))))
    E = combine((1,multiply(S,bar)),(-3,one))
    assert combine((1,P),(-1,conjugate(P)))==multiply(E,dS)
    assert combine((1,V),(-2,one))==E


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    identities()
    rows,pairs = census()
    save("census","n marks rings tables pairs table_pairs mirrors",rows)
    save("examples","n marks X Y reflected",pairs)
    save("roots","n prime tested zeros generator",roots())
