"""Verify the histogram and paired-memory tests by direct finite registers."""
from collections import Counter
import csv
from itertools import accumulate
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


def read(name,columns):
    with (HERE/(name+".csv")).open() as stream:
        data = csv.reader(stream)
        assert next(data)==columns.split()
        yield from data


def check_row(data,*values):
    row = next(data)
    assert row==list(map(str,values)),(row,values)


def rings(a,b,c):
    d = b+c-a
    for gaps in ((c,a,d,a,b,d),(a,d,c,a,b,d)):
        n = sum(gaps)
        bits = [0]*n
        tags = []
        for index,x in enumerate(accumulate(gaps,initial=0)):
            if x==n:
                break
            bits[x] = 1
            offset = a-b if gaps[index-1] in (a,b) else 0
            tags.extend(range(offset,offset+gaps[index]))
        assert len(tags)==n and min(tags)==a-b and max(tags)==c-1
        yield bits,tags


def registers(a,b,c,limits):
    # Construct remainders of r^j times r^(b-a)*(1-r^c), using the
    # recurrence r^d = r^(b-a) + r^b - 1. Equal remainders imply
    # equality at the root. We do not use the converse.
    d = b+c-a
    # Initial residue of r^(b-a) - r^d is 1-r^b.
    power = [0]*d
    power[0],power[b] = 1,-1
    weights = []
    for _ in range(limits):
        weights.append(tuple(power))
        lead = power.pop()
        power.insert(0,-lead)
        power[b-a] += lead
        power[b] += lead
    return weights


def table(bits,weights,s):
    n = len(bits)
    current = [[0]*len(weights[0]) for _ in bits]
    saved = []
    counts = []
    marks = [j for j,v in enumerate(bits) if v]
    for j,p in enumerate(weights):
        for x in marks:
            i = (x+j)%n
            current[i] = [a+b for a,b in zip(current[i],p,strict=True)]
        if j<s:
            saved.append(list(map(tuple,current)))
        counts.append(Counter(map(tuple,current)))
    return counts,saved


def paired_counts(X,Y,n):
    for mask in (X,Y):
        assert len(mask)==n and sum(mask)==6
    return [sum(mask[j]*mask[j-u] for j in range(n)) for mask in (X,Y) for u in range(n)]


def mixed(bits,s):
    # Packed evaluation. At most n*6^3 triples contribute to any one
    # coefficient for lengths through s<n. Unpack each side separately.
    n = len(bits)
    base = 1<<17
    assert n*216<base
    final = [sum(bits[i-j]*base**j for j in range(s))**2 for i in range(n)]
    packed = 0
    result = []
    for j in range(s-1):
        packed += sum(final[i]*bits[i-j] for i in range(n))*base**j
        value = packed
        parts = []
        for _ in range(3*s):
            value,digit = divmod(value,base)
            parts.append(digit)
        assert not value
        result.append(parts)
    return result


def verify_case(params,history,delays):
    a,b,c = params
    m = b+c
    n,s = 3*m,a+m+1
    (X,U),(Y,V) = rings(a,b,c)
    # The weighted labels directly expose A one step later and B now.
    for bits,tags in ((X,U),(Y,V)):
        for i in range(n):
            assert bits[i]==int(tags[i]==a-b)+int(tags[i-1]==c-1)
            if not bits[i]:
                assert tags[i]==tags[i-1]+1
    weights = registers(a,b,c,2*n+1)
    xrows,oldx = table(X,weights,s)
    yrows,oldy = table(Y,weights,s)
    assert xrows==yrows
    for t in range(1,2*n+2):
        p,q = [Counter(zip(v,v[-(t%n):]+v[:-(t%n)],strict=True)) for v in (U,V)]
        assert p==q
        check_row(history,a,b,c,n,t,len(p),max(p.values()))
    x,y = mixed(X,s),mixed(Y,s)
    scores = Counter()
    for t in range(1,s):
        raw = [u-v for u,v in zip(x[t-1],y[t-1],strict=True)]
        coeff = " ".join(f"{i}:{v}" for i,v in enumerate(raw) if v)
        # Independently reconstruct the extra words from both marked ends.
        values = Counter()
        for bits,sign in ((X,1),(Y,-1)):
            for j in range(n):
                if bits[j] and bits[j-s+1]:
                    values[tuple(k for k in range(1,s-1) if bits[j-k])] += sign
        assert values==Counter({(a,m):1,(b,a+b):-1})
        delta = [0]*len(raw)
        for offsets,sign in values.items():
            for k in offsets:
                if k<t:
                    delta[k+s-1] += 2*sign
        # The full polynomial may have terms from the unequal interiors
        # before substituting the root. These must cancel modulo f.
        diff = [u-v for u,v in zip(raw,delta,strict=True)]
        d = m-a
        for j in range(len(diff)-1,d-1,-1):
            v = diff[j]
            diff[j] -= v
            diff[j-c] += v
            diff[j-(c-a)] += v
            diff[j-d] -= v
        assert not any(diff)
        # With one interior term seen the sign is positive. With two it
        # is the sign of r^a-r^b. With three it is the sign of -r^m.
        terms = sum(k<t for k in (a,b,a+b,m))
        sign = [0,1,1,-1,0][terms]
        if sign==0:
            assert Counter(zip(oldx[-1],oldx[t-1]))==Counter(zip(oldy[-1],oldy[t-1]))
        check_row(delays,a,b,c,n,s,t,sign,coeff)
        scores[sign] += 1
    return X,Y,scores


def half(bits):
    # Unweighted list of binary words, read as half-retention numerators.
    n = len(bits)
    ring = "".join(map(str,bits))*2
    return [[int(ring[j:j+t][::-1],2) for j in range(n)] for t in range(1,n+1)]


def compare(name,params,X,Y,cases):
    n = len(X)
    x,y = half(X),half(Y)
    at = cube = 0
    for t,(u,v) in enumerate(zip(x,y,strict=True),1):
        if not at and sorted(u)!=sorted(v):
            at = t
        if not cube and sum(j**3 for j in u)!=sum(j**3 for j in v):
            cube = t
    counts = paired_counts(X,Y,n)
    assert counts[:n]==counts[n:]
    if name=="triple":
        for t,(u,v) in enumerate(zip(x,y,strict=True)):
            for i in range(t):
                # half() indexes words by start. Align their endpoints.
                ahead = t-i
                assert sum(a*a*x[i][(j+ahead)%n] for j,a in enumerate(u))==sum(
                    a*a*y[i][(j+ahead)%n] for j,a in enumerate(v))
        assert cube==0 and at==n//3+1
    else:
        assert at==cube==sum(params)+1
    check_row(cases,name,*params,n,at,cube,1,int(not cube))


def verify(details):
    history = read("histories","a b c n t pairs largest")
    delays = read("delays","a b c n s t sign raw")
    cases = read("controls","case a b c n first_hist_half first_cube_half same_square same_triples")
    plans = [(a,b,c) for c in range(3,9) for b in range(2,c)
             for a in range(1,b) if 3*(b+c)<=30]
    totals = Counter()
    single = 0
    for params in [*sorted(plans),(6,8,10),(1,2,55)]:
        x,y,scores = verify_case(params,history,delays)
        compare("blind",params,x,y,cases)
        single += 2*len(x)+1
        totals.update(scores)
        if details:
            print("145",params,"joint signs",scores)
    for d in (1,2):
        x,y = [[int(i in {p*d for p in points}) for i in range(12*d)] for points in
               ((0,1,3,4,5,8),(0,3,4,5,7,8))]
        compare("triple",("","",""),x,y,cases)
    assert all(next(data,None) is None for data in (history,delays,cases))
    print("145  Verified",single,"one-time histograms,",totals.total(),"joint tests",
          "and 24 controls. Mixed signs",totals)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    verify("--details" in sys.argv)
