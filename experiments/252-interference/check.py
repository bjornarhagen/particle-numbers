"""Independently check 252 with graph search and integer identities."""
import argparse
import csv
from itertools import combinations, product
from pathlib import Path


def rows(name):
    with (Path(__file__).resolve().parent/(name+".csv")).open(newline="") as f:
        reader = csv.reader(f)
        keys = next(reader)
        assert len(set(keys))==len(keys)
        return [tuple(row) for row in reader]


def compare(name, expected):
    actual = rows(name)
    assert len(actual)==len(expected)
    for a,b in zip(actual, expected):
        assert a==tuple(map(str,b)), (name,a,b)
    return len(actual)


def components(mask, adjacency):
    count = 0
    while mask:
        count += 1
        todo = mask & -mask
        while todo:
            bit = todo & -todo
            mask ^= bit
            todo = ((todo^bit) | adjacency[bit.bit_length()-1]) & mask
    return count


def count(d, l, m, t):
    adjacency = [sum(1<<k for k in range(m) if k!=j and
                     ((j-k)%m<=l or (k-j)%m<=l)) for j in range(m)]
    total = split = strong = fails = 0
    full = (1<<m)-1
    for mask in range(1,full+1):
        absent = full^mask
        if absent.bit_count()>2*d:
            continue
        total += 1
        broken = components(mask, adjacency)>1
        double = (absent & ((absent>>1) | ((absent&1)<<(m-1)))).bit_count()
        split += broken
        if m+double>=4*d-1:
            strong += 1
        elif broken:
            fails += 1
    if m==t:
        assert fails==0
    elif l<d:
        assert fails>0
    test = ""
    if m==t and d>=3 and l==1:
        test = int(100*split>95*total)
    ex = ""
    if (d,l,m)==(2,1,7):
        ex = components(full-5,adjacency)
    return d,l,t,m,total,split,strong,fails,test,ex


def pair(d, l, m):
    a = max(0,m-2*d)
    # Assign g/f at the active samples directly from the two runs.
    sign = []
    for j in range(m):
        if not a or a+l<=j<2*a+l:
            sign.append(-1)
        elif j<a:
            sign.append(1)
        else:
            sign.append(0)
    p,q = sign.count(1),sign.count(-1)
    if a:
        assert m-p==m-q==2*d
    else:
        assert m<=2*d and q==m
    # Walk each cyclic step separately, merging reversed pairs.
    seen, different = set(), set()
    for step in range(1,l+2):
        for j in range(m):
            k = (j+step)%m
            if j==k:
                continue
            edge = frozenset((j,k))
            if step<=l:
                assert sign[j]*sign[k]>=0
                seen.add(edge)
            elif sign[j]*sign[k]<0:
                different.add(edge)
    assert bool(different)==bool(a)
    return d,"pairs",l,m,1,p,q,m-p-q,len(seen),len(different)


def real(d, m):
    roots = {j for k in range(1,min(d,(m-1)//2)+1) for j in (k,m-k)}
    odd = {j for j in range(m) if (2*j)%m==0}
    left = set(range(m))-roots-odd
    assert len(roots)%2==len(left)%2==0 and len(roots)<=2*d and len(left)<2*d
    assert {-j%m for j in left}==left and {-j%m for j in roots}==roots
    values = []
    for j in range(m):
        u,v = int(j not in roots), int(j not in left|odd)
        assert u*v==0 and u+v==1
        values.append((u+v, u-v))
    for (a,b),(c,e) in combinations(values,2):
        assert a*a+c*c==b*b+e*e
    return d,"current","",m,1,m-len(roots),len(roots),0,m*(m-1)//2,0


def global_rows(d):
    for j in range(1,2*d+2):
        # Intersect each auxiliary plane in the chart z=1.
        pts = {(0,-j)} | {(-j*(r+j),r) for r in range(1,2*d)}
        assert len(pts)==2*d
        for x,y in pts:
            assert x+j*y+j**2==0
            p = x
            for r in range(1,d):
                p *= y-r
            q = 1
            for r in range(d,2*d):
                q *= y-r
            assert (p+q)**2==(p-q)**2>0
    return d,"global","",4*d,2*d+1,2*d,2*d,0,0,0


def collisions():
    intensities = {}
    for x,y in product(range(-2,3), repeat=2):
        intensities.setdefault(x*x+y*y, []).append((x,y))
    missing_real = missing_imag = missing_both = 0
    for a,b in product(intensities.values(), repeat=2):
        # Count product points on each circle with a shared projection.
        points = {(x*u+y*v, x*v-y*u) for (x,y),(u,v) in product(a,b)}
        missing_imag += sum((r,-s) in points for r,s in points if s>0)
        missing_real += sum((-r,s) in points for r,s in points if r>0)
        seen = set()
        for (x,y),(u,v) in product(a,b):
            energy = x*x+y*y+u*u+v*v
            r,s = (x+u)**2+(y+v)**2-energy, energy-(x-v)**2-(y+u)**2
            assert (r,s)==(2*(x*u+y*v),2*(x*v-y*u))
            seen.add((r,s))
        missing_both += len(points)-len(seen)
    assert missing_real and missing_imag and not missing_both
    return missing_imag,missing_real,missing_both


def fourier(d):
    # Shift coefficient indices by d. W vanishes on precisely the diagonal.
    n = 2*d+1
    terms = 0
    for s in range(2*n-1):
        coefs = [s-2*i for i in range(max(0,s-n+1), min(n,s+1))]
        terms += sum(x!=0 for x in coefs)
        assert bool(any(coefs))==(0<s<2*n-2)
    assert terms==n*(n-1)
    # At positive lag t the two factors are i+1 and i+1+t.
    # Negative lags have the same real coefficient by transposition.
    edge = sum((i+1)*(i+n) for i in range(1))
    for t in (n-1,n-2):
        twice = sum((2*i+t-2*d)*(i+1)*(i+1+t) for i in range(n-t))
        assert twice==(0 if t==n-1 else n+1)
    return d,terms,edge,twice


def main(details):
    counts, witnesses, controls = [], [], []
    c = collisions()
    for d in range(1,9):
        for l in range(1,d+2):
            t = 2*d+1+2*max(0,d-l)
            if d<=4:
                counts.extend(count(d,l,m,t) for m in (t-1,t))
            witnesses.extend(pair(d,l,m) for m in range(1,t))
        witnesses.extend(real(d,m) for m in range(1,4*d+1))
        witnesses.append(global_rows(d))
        controls.append(fourier(d)+c)
    numbers = [compare(name, table) for name,table in zip(
        ("thresholds","witnesses","controls"), (counts,witnesses,controls))]
    misses = sum(a[-2]==0 or a[-1] not in ("",2) for a in counts)
    if details:
        for row in counts:
            if row[-2]!="":
                print(f"d={row[0]} split {row[5]}/{row[4]}")
        print("collision counts", c)
    print(f"252 interference checked {numbers} rows, {misses} count misses")


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--details", action="store_true")
    main(parser.parse_args().details)
