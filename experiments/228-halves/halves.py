"""228. Two necklaces, their relative phase and ordered triangle counts."""
import csv
from collections import defaultdict
from fractions import Fraction
from functools import cache
from math import comb, gcd, lcm
from pathlib import Path


HERE = Path(__file__).resolve().parent
LENGTHS = [8,10,14,16,20,40]


def write(name,fields,results):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(fields.split())
        w.writerows(results)


def necklaces(n):
    # A prefix repeats its current least block or uses the next larger bit.
    digits = [0]*(n+1)
    def prefixes(t,period,weight):
        if 2*weight>n+1:
            return
        if t>n:
            if n%period==0:
                yield sum(c<<j for j,c in enumerate(digits[1:])),weight,period
            return
        digits[t] = digits[t-period]
        yield from prefixes(t+1,period,weight+digits[t])
        if digits[t]==0:
            digits[t] = 1
            yield from prefixes(t+1,t,weight+1)
    yield from prefixes(1,1,0)


def rotations(n,x):
    mask = (1<<n)-1
    return [(x>>d)|(x<<(n-d)&mask) for d in range(n)]


@cache
def triangles(n):
    return [(a,b,a+b) for a in range(1,n) for b in range(a+1,n) if b<n-a-b]


def table(n,x,r):
    return tuple((x&r[a]&r[s]).bit_count()-(x&r[b]&r[s]).bit_count()
                 for a,b,s in triangles(n))


def target(n):
    x = 1+2+32
    return table(n,x,rotations(n,x))


def interleave(m,x,y):
    return sum((((x>>i)&1)+2*((y>>i)&1))<<(2*i) for i in range(m))


def split(n):
    m = n//2
    by = [defaultdict(list) for _ in range((m+1)//2+1)]
    for x,k,period in necklaces(m):
        r = rotations(m,x)
        assert len(set(r))==period
        by[k][table(m,x,r)].append((x,period,r))
    tot = [sum(map(len,d.values())) for d in by]
    for k,d in enumerate(by):
        assert sum(e for row in d.values() for _,e,_ in row)==comb(m,k)

    probe = []
    for d in range(m):
        val = int(d==0)+int(d==2)-int(d==m-1)-int(d==m-3)
        probe.append((d,m-1-d,val))
    want = target(n)
    counts,answers = [],set()
    for k,(a,b) in enumerate(zip(by,by[1:])):
        tables = paired = phases = passed = final = 0
        for key,even in a.items():
            odd = b.get(tuple(-z for z in key))
            if not odd:
                continue
            tables += 1
            paired += len(even)*len(odd)
            for x,e,_ in even:
                for _,o,rs in odd:
                    assert lcm(e,o)==m
                    for shift in range(gcd(e,o)):
                        phases += 1
                        for d,u,t in probe:
                            s = (x&rs[(d+shift)%m]).bit_count()
                            r = (x&rs[(u+shift)%m]).bit_count()
                            if s-r!=t:
                                break
                        else:
                            passed += 1
                            w = interleave(m,x,rs[shift])
                            rot = rotations(n,w)
                            if table(n,w,rot)==want:
                                assert min(rot) not in answers
                                final += 1
                                answers.add(min(rot))
        all_orbits = comb(m,k)*comb(m,k+1)//m
        counts.append((n,k,tot[k],tot[k+1],len(a),len(b),tables,paired,
                       all_orbits,phases,passed,final))
    return counts,answers


def canonical(n,x):
    return min(rotations(n,x))


def perm(n,x,t):
    return canonical(n,sum(1<<((t*j)%n) for j in range(n) if x>>j&1))


def margin(n,x,y):
    K = 2*n//3
    def observations(z):
        out = []
        window = [0]*n
        counts = []
        history = rotations(n,z)
        for j in range(K):
            r = history[-j]
            window = [a+((r>>i)&1) for i,a in enumerate(window)]
            counts.append(window)
            for t,small in enumerate(counts,1):
                out.append(Fraction(sum(v*v*w for v,w in zip(window,small)),n*(j+1)**2*t))
        return out
    return max(abs(a-b) for a,b in zip(observations(x),observations(y),strict=True))


def report(n,answers):
    h,K = n//3,2*n//3
    mask = 2**n-1
    expected = canonical(n,1+2**(h-1)+2**(K-1))
    baseline = {expected,perm(n,expected,-1)}
    restored = set()
    pairs = []
    checks = []

    for x in sorted(answers):
        y = perm(n,x,-1)
        cx,cy = canonical(n,x^mask),canonical(n,y^mask)
        restored.update((x,cy))
        pairs.append((n,x.bit_count(),x,y,cx,cy,len({x,y,cx,cy})))
        for tag,a,b in [("marks",x,y),("holes",cy,cx)]:
            left,right = (perm(n,z,pow(3,-1,n)) for z in (a,b))
            distance = margin(n,left,right)
            original = {left,right}
            if tag=="holes":
                original = {canonical(n,z^mask) for z in original}
            checks.append((n,tag,x,"",distance,int(distance==Fraction(2,n*K*K*h)),int(original==baseline)))
    if n<=16:
        want = target(n)
        full = set()
        for x in range(1<<n):
            r = rotations(n,x)
            if table(n,x,r)==want:
                full.add(min(r))
        assert full==restored
        checks.append((n,"direct","",len(full),"","",1))
    return pairs,checks


def run():
    buckets,pairs,controls = [],[],[]
    for n in LENGTHS:
        rows,answers = split(n)
        buckets.extend(rows)
        a,b = report(n,answers)
        pairs.extend(a)
        controls.extend(b)
    write("buckets","n k evens odds even_tables odd_tables shared matched before phases alternating full",buckets)
    write("pairs","n marks x mirror complement both distinct",pairs)
    write("controls","n test x direct distance sharp witness",controls)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
