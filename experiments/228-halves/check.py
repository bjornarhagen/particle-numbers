"""228. Independent gap counts, exhaustive bit-mask orbits and linear histories."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from itertools import combinations
from math import comb
from pathlib import Path


def verify(name,header,rows):
    path = Path(__file__).with_name(name+".csv")
    with path.open() as f:
        stream = csv.reader(f)
        assert next(stream)==header.split()
        for data,want in zip(stream,rows,strict=True):
            assert data==list(map(str,want)),(name,data,want)


def gap_table(n,positions):
    # The sign of the permutation sorting three distinct gaps distinguishes
    # their cyclic order. Equal gaps are invariant under reversal.
    totals = Counter()
    for i,j,k in combinations(sorted(positions),3):
        a,b,c = j-i,k-j,n+i-k
        sign = (a-b)*(b-c)*(c-a)
        if sign:
            totals[tuple(sorted((a,b,c)))] += 1 if sign>0 else -1
    return tuple(sorted((g,count) for g,count in totals.items() if count))


def frombits(n,v):
    return tuple(i for i in range(n) if (v>>i)&1)


def least(n,positions):
    return min(sum(1<<((j+d)%n) for j in positions) for d in range(n))


def orbits(m):
    seen = bytearray(1<<m)
    book = defaultdict(lambda:defaultdict(list))
    total = Counter()
    for x in range(1<<m):
        if seen[x] or x.bit_count()>(m+1)//2:
            continue
        S = frombits(m,x)
        copies = {sum(1<<((i+j)%m) for i in S) for j in range(m)}
        for v in copies:
            assert not seen[v]
            seen[v] = 1

        key = gap_table(m,S)
        total[len(S)] += len(copies)
        book[len(S)][key].append((S,len(copies)))
    assert all(total[i]==comb(m,i) for i in range((m+1)//2+1))
    return book


def distances(n,S,T):
    h,K = n//3,2*n//3
    biggest = Q(0)
    for s in range(1,K+1):
        def raw(A):
            long = [sum((i-j)%n in A for j in range(s)) for i in range(n)]
            return [sum(long[(j+a)%n]**2 for j in A) for a in range(s)]
        delta = 0
        for t,(x,y) in enumerate(zip(raw(S),raw(T)),1):
            delta += x-y
            biggest = max(biggest,Q(abs(delta),n*s*s*t))
    return biggest,int(biggest==Q(2,n*K*K*h))


def census(n):
    m = n//2
    goal = gap_table(n,(0,1,5))
    book = orbits(m)
    found = set()
    measures = []
    for k in range((m+1)//2):
        u,v = book[k],book[k+1]
        count = lambda group: sum(len(entries) for entries in group.values())
        # Recompute the pre-filter orbit count with period histograms.
        a,b = [Counter(d for row in group.values() for _,d in row) for group in (u,v)]
        raw = sum(d*e//m*a[d]*b[e] for d in a for e in b)
        assert raw*m==comb(m,k)*comb(m,k+1)
        common = pairs = tests = passed = final = 0

        for key,even in u.items():
            rev = tuple((g,-x) for g,x in key)
            if rev not in v:
                continue
            common += 1
            for E,e in even:
                for O,o in v[rev]:
                    pairs += 1
                    diff = [0]*m
                    for i in E:
                        for j in O:
                            diff[(j-i)%m] += 1
                    # Build phase orbits directly by shifts preserving E.
                    covered = set()
                    size = 0
                    for s in range(o):
                        if s in covered:
                            continue
                        covered.update((s+t)%o for t in range(0,m,e))
                        size += 1
                        tests += 1
                        if (diff[-s]-diff[-1-s])!=1:
                            continue
                        # Always copy, including at zero phase. The target
                        # subtraction must leave diff intact for later phases.
                        z = diff[-s:]+diff[:-s]
                        z[0] -= 1
                        z[2] -= 1
                        if z!=z[::-1]:
                            continue
                        passed += 1
                        P = [2*i for i in E]+[2*((j+s)%m)+1 for j in O]
                        if gap_table(n,P)==goal:
                            x = least(n,P)
                            assert x not in found
                            final += 1
                            found.add(x)
                    assert size*m==e*o
        measures.append((n,k,count(u),count(v),len(u),len(v),common,pairs,
                         raw,tests,passed,final))
    return found,measures


def follow(n,found):
    target = gap_table(n,(0,1,5))
    expected = {0,n//3-1,2*n//3-1}
    marks = {least(n,expected),least(n,{-j for j in expected})}
    numbers = set(range(n))
    plus = set()
    pairs = []
    checks = []
    for x in sorted(found):
        P = set(frombits(n,x))
        Q = {(-i)%n for i in P}
        assert gap_table(n,P)==gap_table(n,numbers-Q)==target
        variants = [least(n,A) for A in (P,Q,numbers-P,numbers-Q)]
        assert variants[0]==x
        plus.update((x,variants[-1]))
        pairs.append((n,len(P),*variants,len(set(variants))))
        for tag,S in (("marks",P),("holes",numbers-Q)):
            X = {i for i in numbers if (3*i)%n in S}
            Y = {(-i)%n for i in X}
            d,sharp = distances(n,X,Y)
            if tag=="holes":
                X,Y = numbers-X,numbers-Y
            ok = {least(n,X),least(n,Y)}==marks
            checks.append((n,tag,x,"",d,sharp,int(ok)))
    if n<=16:
        all_masks = [r for r in range(1<<n) if gap_table(n,frombits(n,r))==target]
        assert {least(n,frombits(n,r)) for r in all_masks}==plus
        checks.append((n,"direct","",len(plus),"","",1))
    return pairs,checks


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    buckets,pairs,controls = [],[],[]
    forecasts = []
    for n in (8,10,14,16,20,40):
        answer,rows = census(n)
        a,b = follow(n,answer)
        buckets.extend(rows)
        pairs.extend(a)
        controls.extend(b)
        forecasts.append(answer=={least(n,(0,1,5))})
        if n in (20,40):
            forecasts.append(any(r[8]>r[9] for r in rows))
            forecasts.append(any(r[9]>r[10] for r in rows))
    verify("buckets","n k evens odds even_tables odd_tables shared matched before phases alternating full",buckets)
    verify("pairs","n marks x mirror complement both distinct",pairs)
    verify("controls","n test x direct distance sharp witness",controls)
    assert all(forecasts)
    assert all(r[-1]==4 for r in pairs)
    assert all(r[-1] and (r[1]=="direct" or r[-2]) for r in controls)
    print(f"228 verified {len(buckets)} weight cases and {len(pairs)} oriented witnesses.")
