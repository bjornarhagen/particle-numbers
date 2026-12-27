"""Cross-check 188 by cyclic products of integer polynomials."""
import csv
from collections import Counter
from functools import lru_cache
from itertools import combinations
from math import gcd
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        return [tuple(map(int,r)) for r in data]


def count(w,n):
    return Counter(i%n for i in w)


def construction(h,d):
    j = d
    cells = {0,h-1,2*h-1}
    m = 1
    while j!=h-1:
        cells.update((j,j+h,j+2*h))
        j = (j+d)%h
        m += 1
        assert m<h
    assert (m*d+1)%h==0
    return m,cells


def mask(X):
    return sum(1<<j for j in X)


def canonical(n,X):
    return min(mask({(j-i)%n for j in X}) for i in X)


@lru_cache(None)
def units(n):
    return (1<<(16*n))-1, [1<<(16*i) for i in range(n)]


def packed_rows(X,n,offsets):
    # Multiplication mod B^n−1 computes cyclic convolution. The
    # coefficient in each direction fits in one base-65536 digit.
    mod,base = units(n)
    X = count(X,n)
    A = sum(x*base[i] for i,x in X.items())
    B = sum(x*base[-i] for i,x in X.items())
    assert 4*n*max(X.values(),default=0)**3<65536
    for a in offsets:
        plus = minus = 0
        for i,x in X.items():
            u = x*X[(i+a)%n]
            if u:
                plus += u*base[-i]
                minus += u*base[(i+a)%n]
        yield (A*plus-B*minus)%mod


@lru_cache(None)
def reference(h,n):
    A = (0,h-1,2*h-1)
    offsets = (h%n,*(i for i in range(n) if i!=h%n))
    return offsets,tuple(packed_rows(A,n,offsets))


def matches(X,h,n,sign=1):
    offsets,rows = reference(h,n)
    mod = units(n)[0]
    return all((v-sign*u)%mod==0 for u,v in zip(rows,packed_rows(X,n,offsets),strict=True))


def examples():
    expected = []
    for h in list(range(2,21))+[24,27,36,45,54,81,162,243]:
        n = 3*h
        all_cases = {}
        for d in range(1,h):
            if gcd(d,h)==1:
                m,X = construction(h,d)
                assert m not in all_cases
                all_cases[m] = (d,X)
        for m,(d,X) in sorted(all_cases.items()):
            if h>=162 and m not in (2,5,h-5,h-2):
                continue
            assert matches(X,h,n) and len(X)==3*m
            Y = all_cases[h-m][1]
            assert Y=={n-1-i for i in range(n) if i not in X}
            columns = count(X,h)
            assert {j:u for j,u in columns.items() if u!=3}=={0:1,h-1:2}
            assert n-1 not in X and 0 in X
            pairs = Counter((i-j)%n for i in X for j in X)
            A = {0,h-1,2*h-1}
            pairs.subtract((i-j)%n for i in A for j in A)
            assert all(not x%3 for x in pairs.values())
            expected.append((n,m,d,mask(X),mask(Y)))
    assert read("examples","n m d mask partner")==expected
    return len(expected)


def census():
    expected = []
    for h in range(2,8):
        n = 3*h
        total,found = 2,[]
        trial = ((1-h)%n,h)
        for u in range(1,(1<<n)-1,2):
            double = u|(u<<n)
            if any((double>>j)&((1<<n)-1)<u for j in range(1,n)):
                continue
            total += 1
            X = {i for i in range(n) if u>>i&1}
            def score(sign):
                i,j = trial
                return sum((t+sign*i)%n in X and (t+sign*j)%n in X for t in X)
            orient = score(1)-score(-1)
            if abs(orient)==1 and matches(X,h,n,orient):
                found.append((u,len(X),orient))
        target = []
        for d in range(1,h):
            if gcd(d,h)==1:
                m,X = construction(h,d)
                target.append((canonical(n,X),3*m,1))
                target.append((canonical(n,{-j%n for j in X}),3*m,-1))
        assert found==sorted(target)
        expected.extend((n,total,*entry) for entry in found)
    assert read("census","n classes mask marks sign")==expected
    return sum({n:q for n,q,x,m,d in expected}.values())


def controls():
    expected = []
    for h in range(2,15):
        n = 3*h
        targets = [construction(h,d)[1] for d in range(1,h) if gcd(d,h)==1]
        hits = Counter()
        for size in range(h-1):
            for indices in combinations(range(1,h-1),size):
                X = {j+k*h for j in indices for k in range(3)}|{0,h-1,2*h-1,n-1}
                projection = matches(X-{n-1},h,h)
                for hole in (1,2,3):
                    Y = X-{h*hole-1}
                    hits[hole,0] += 1
                    hits[hole,1] += projection
                    row = next(packed_rows(Y,n,[h]))
                    if row==reference(h,n)[1][0]:
                        hits[hole,2] += 1
                    exact = matches(Y,h,n)
                    hits[hole,3] += exact
                    assert exact==(Y in targets)
                    if X-{n-1} in targets:
                        assert projection and exact==(hole==3)
        for q in (1,2,3):
            expected.append((n,q,*(hits[q,i] for i in range(4))))
    assert any(r[1]==3 and r[4]>r[5] for r in expected)
    assert read("controls","n hole tested projected slice exact")==expected
    return sum(row[2] for row in expected)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    n,m,c = census(),examples(),controls()
    if "--details" in sys.argv:
        print(f"188 checked {n} rotation classes, {m} constructions, {c} challenges")
    print("188 verified")
