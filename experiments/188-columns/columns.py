"""Study 188. Exact directed triples via bit intersections."""
import csv
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent


def save(name,columns,rows):
    with (HERE/(name+".csv")).open("w",newline="") as stream:
        out = csv.writer(stream,lineterminator="\n")
        out.writerow(columns.split())
        out.writerows(rows)


def ring(h,full,hole):
    # The singleton is always slot zero. Hole labels are 1, 2 or 3.
    return (1+sum(1<<(j*h-1) for j in (1,2,3) if j!=hole)
            +sum(1<<(j+k*h) for j in full for k in range(3)))


def proposed(h,m):
    d = -pow(m,-1,h)%h
    return ring(h,[d*j%h for j in range(1,m)],3)


def copies(x,n):
    return [((x|(x<<n))>>j)&((1<<n)-1) for j in range(n)]


def mirror(x,n):
    return sum(1<<(-j%n) for j in range(n) if x>>j&1)


def entry(x,shifts,i,j):
    return (x&shifts[i]&shifts[j]).bit_count()-(x&shifts[-i]&shifts[-j]).bit_count()


def matcher(h):
    n = 3*h
    ref = ring(h,[],3)
    q = copies(ref,n)
    active = [j for j in range(n) if entry(ref,q,j,h)]
    def matches(x,two_sides=False):
        rotated = copies(x,n)
        sign = 1
        if two_sides:
            u = active[0]
            sign = entry(x,rotated,u,h)*entry(ref,q,u,h)
            if abs(sign)!=1:
                return 0
        for i in active:
            if entry(x,rotated,i,h)!=sign*entry(ref,q,i,h):
                return 0
        for i in range(n):
            for j in range(n):
                if entry(x,rotated,i,j)!=sign*entry(ref,q,i,j):
                    return 0
        return sign
    return matches


def necklaces(n):
    a = [0]*(n+1)
    def visit(j,d):
        if j>n:
            if n%d==0:
                yield sum(a[i]<<(n-i) for i in range(1,n+1))
            return
        a[j] = a[j-d]
        yield from visit(j+1,d)
        if not a[j-d]:
            a[j] = 1
            yield from visit(j+1,j)
    yield from visit(1,1)


def census():
    for h in range(2,8):
        n = 3*h
        matches = matcher(h)
        count = 0
        found = set()
        for x in necklaces(n):
            count += 1
            sign = matches(x,True)
            if sign:
                found.add((x,sign))
        expected = set()
        for m in range(1,h):
            if gcd(m,h)==1:
                x = proposed(h,m)
                expected.add((min(copies(x,n)),1))
                expected.add((min(copies(mirror(x,n),n)),-1))
        assert expected==found
        for x,sign in sorted(found):
            yield n,count,x,x.bit_count(),sign


def checks(h,x):
    n = 3*h
    ref = ring(h,[],3)
    a,b = copies(x,n),copies(ref,n)
    assert all(((x&q).bit_count()-(ref&r).bit_count())%3==0 for q,r in zip(a,b,strict=True))
    for j in range(h):
        k = sum((x>>(j+i*h))&1 for i in (0,1,2))
        assert k%3==(1 if j==0 else 2 if j==h-1 else 0)


def examples():
    for h in (*range(2,21),24,27,36,45,54,81,162,243):
        n = 3*h
        matches = matcher(h)
        for m in range(1,h):
            if gcd(m,h)!=1 or (h>81 and min(m,h-m) not in (2,5)):
                continue
            x = proposed(h,m)
            checks(h,x)
            assert x.bit_count()==3*m and matches(x)==1
            partner = proposed(h,h-m)
            reflected = mirror(x^((1<<n)-1),n)
            assert partner==copies(reflected,n)[1]
            yield n,m,(-pow(m,-1,h))%h,x,partner


def projected(h,full):
    def compute(points):
        v = [1]+[3*int(i in points) for i in range(1,h-1)]+[2]
        def mass(a,b):
            return sum(z*v[(i+a)%h]*v[(i+b)%h] for i,z in enumerate(v))
        for i in range(h):
            for j in range(h):
                yield mass(i,j)-mass(-i,-j)
    return all(a==b for a,b in zip(compute(full),compute(set()),strict=True))


def controls():
    wrong = 0
    for h in range(2,15):
        n = 3*h
        matches = matcher(h)
        ref = ring(h,[],3)
        orig = copies(ref,n)
        expected = {proposed(h,m) for m in range(1,h) if gcd(h,m)==1}
        for hole in (1,2,3):
            n_projected = n_slice = n_exact = 0
            for mask in range(1<<(h-2)):
                full = {i for i in range(1,h-1) if mask>>(i-1)&1}
                x = ring(h,full,hole)
                shifted = copies(x,n)
                slice_ok = all(entry(x,shifted,j,h)==entry(ref,orig,j,h) for j in range(n))
                proj_ok = projected(h,full)
                actual = matches(x)
                assert bool(actual)==(x in expected)
                if ring(h,full,3) in expected:
                    assert proj_ok and bool(actual)==(hole==3)
                n_projected += proj_ok
                n_slice += slice_ok
                n_exact += actual
            if hole==3:
                wrong += n_slice-n_exact
            yield n,hole,1<<(h-2),n_projected,n_slice,n_exact
    assert wrong>0


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    save("census","n classes mask marks sign",census())
    save("examples","n m d mask partner",examples())
    save("controls","n hole tested projected slice exact",controls())
