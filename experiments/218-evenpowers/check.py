"""218. Verify in the local series ring, cyclic gaps and binary matrices."""
from collections import Counter
import csv
from itertools import combinations
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
POWERS = [2**j for j in range(3,9)]
A = (0,1,5)


def table(name,header,rows):
    count = 0
    with (HERE/(name+".csv")).open() as f:
        data = csv.reader(f)
        assert next(data)==header.split()
        for src,row in zip(data,rows,strict=True):
            assert src==list(map(str,row)),(name,src,row)
            count += 1
    return count


def orders():
    # Degree-j coefficients encoded as a bitmask indexed by x exponent.
    for m in POWERS:
        current = 1
        forms = []
        for j in range(m):
            forms.append(current&~(1|(1<<j)))
            current ^= current<<1
        for d in range(3,m-1):
            if d.bit_count()==1:
                continue
            degree = d+6
            a = forms[degree] if degree<m else 0
            b = ((forms[d]<<2)^(forms[d]<<4))&((1<<m)-1)
            b &= -1<<max(0,degree-m+1)
            if m>=16:
                assert (a==b)==((d+2).bit_count()==1)
                if m-6<=d<=m-3:
                    assert b&64
            yield m,d,a.bit_count(),b.bit_count(),int(bool(b&64)),int(a==b)


def plus(*terms):
    out = [0]*8
    for r in terms:
        for i,y in enumerate(r):
            out[i] ^= y
    return tuple(out)


def powers(z,n,m):
    a = unit
    while n:
        if n%2:
            a = mul(a,z,m)
        n //= 2
        z = mul(z,z,m)
    return a


unit = (1,)+(0,)*7


def mul(a,b,m):
    # Truncate at x^m and y^8. Coefficients in y are binary polynomials in x.
    out = [0]*8
    for i,x in enumerate(a):
        t = x
        while t:
            k = (t&-t).bit_length()-1
            for j in range(8-i):
                out[i+j] ^= b[j]<<k
            t &= t-1
    return tuple(z&((1<<m)-1) for z in out)


def poles():
    for q in POWERS:
        x = (2,)+(0,)*7
        y = (0,1)+(0,)*6
        z,w = plus(unit,x),plus(unit,y)
        v = ((1<<q)-1,)*8
        r = plus(unit,v)
        direct = (z,w,v)
        reverse = (powers(z,q-1,q),powers(w,q-1,q),mul(z,w,q))
        assert all(mul(a,b,q)==unit for a,b in zip(direct,reverse))
        for s in (1,-1):
            for b in (0,1):
                lin = full = (0,)*8
                for t in (1,-1):
                    args = direct if t==1 else reverse
                    goal = direct if t*s==1 else reverse
                    # Triple product and its variation by the product rule.
                    base = cur = unit
                    tangent = (0,)*8
                    for a,g in zip(args,goal):
                        c = plus(unit,g,powers(g,5,q))
                        k = plus(a,unit)
                        u = powers(k,q-2,q)
                        if b:
                            u = plus(u,mul(u,k,q))
                        tangent = mul(plus(tangent,mul(base,u,q)),c,q)
                        base = mul(base,c,q)
                        cur = mul(cur,mul(c,plus(unit,u),q),q)
                    lin = plus(lin,tangent)
                    full = plus(full,base,cur)
                c = plus(unit,z,powers(z,5,q))
                e = plus(unit,reverse[0],powers(reverse[0],5,q))
                if s<0:
                    c,e = e,c
                t = 1|(1<<(q-2))|(b<<(q-1))
                switch = plus(mul(c,(t,)+(0,)*7,q),e)[0]&255
                a = mul(r,lin,q)[7]>>(q-1)
                d = mul(r,full,q)[7]>>(q-1)
                if q==8:
                    assert switch==(128 if b==0 else 0)
                    if b:
                        assert d==0
                else:
                    assert switch==192 and a==d==1
                yield q,s,b,a,d,switch


def differences(m,positions):
    # For each triple of distinct marks, use the three cyclic gaps.
    out = Counter()
    for i,j,k in combinations(sorted(positions),3):
        a,b,c = j-i,k-j,m+i-k
        if a==b or a==c or b==c:
            continue
        if min(a,b,c)==b:
            a,b,c = b,c,a
        elif min(a,b,c)==c:
            a,b,c = c,a,b
        idx = (a,min(b,c))
        out[idx] += 1 if b<c else -1
    return {k:t for k,t in out.items() if t}


def census(m):
    goal = differences(m,A)
    odd = {k for k,x in goal.items() if x%2}
    family = set()
    for i in range(m):
        for s in (1,-1):
            seq = frozenset((i+s*a)%m for a in A)
            family.add(seq)
            family.add(frozenset(range(m))-seq)
    for r in (0,1):
        same,count = 0,0
        kept = set()
        for length in range(r,m+1,2):
            for pos in combinations(range(m),length):
                seq = differences(m,pos)
                if {k for k,x in seq.items() if x%2}==odd:
                    count += 1
                    same += int(seq==goal)
                    kept.add(frozenset(pos))
        if r==1 and m==16:
            assert kept==family and 2*same==count
        missed = sum(len(p)%2==r for p in family-kept)
        yield "census",m,r,count,same,len(kept-family),missed


def binary_rank(rows):
    # Each field row gives two binary rows by multiplication with 1 and t.
    basis = {}
    for row in rows:
        for scale in (0,1):
            x = 0
            for j,a in enumerate(row):
                a <<= scale
                if a&4:
                    a ^= 7  # t²+t+1
                x |= a<<(2*j)
            while x:
                lead = x.bit_length()
                if lead not in basis:
                    basis[lead] = x
                    break
                x ^= basis[lead]
    assert len(basis)%2==0
    return len(basis)//2


def controls():
    for m in (8,16):
        yield from census(m)
    for m in (16,32,64):
        off = {a-b for a in A for b in A if a!=b}
        def code(v):
            return sum(2**(j%m) for j in set(v))
        for a,t in zip(A,({0,6},{1,4},{-4,5})):
            fits = {j for j in range(m)
                    if all((j-x)%m in {k%m for k in off} for x in A if x!=a)}
            assert code(fits)==code(t)
            yield "missing",m,a,code(fits),code(j-a for j in t),code(a-j for j in t),""
        assert len({i%m for i in [6,3,-9,-6,-3,9]})==6
        b = {0,1,4,6,9,10}
        fits = {j for j in range(m) if (j+4)%m in b and (j in b or (j-1)%m in b)}
        assert fits=={0,2,5,6}
        yield "common",m,"",code(fits),code({0,2,5,6}),"",""
        for alpha in (1,2,3):
            def w(i):
                return [1,alpha,alpha^(alpha!=1)][i%3]
            cols = []
            d = [[0]*m for _ in range(m)]
            for i in A:
                cols.append([w(i+j) if (i+j)%m in A else 0 for j in range(m)])
                cols.append([w(j-i) if (i-j)%m in A else 0 for j in range(m)])
                for j in A:
                    for k in A:
                        u,v = (j-i)%m,(i-k)%m
                        d[u][v] ^= w(j-k)
                        d[v][u] ^= w(j-k)
            assert binary_rank(cols)==5 and binary_rank(d)==4
            same = w(1)==w(-1)==w(-4)
            assert same==(alpha==1)
            yield "rank",m,alpha,5,4,int(same),""
    mask = {i for i in range(80) if i in A or i%5 in {2,3}}
    assert {i for i in range(16) if len(mask&set(range(i,80,16)))%2}==set(A)
    d,e = differences(80,A),differences(80,mask)
    changes = 6*sum(d.get(k,0)!=e.get(k,0) for k in set(d)|set(e))
    assert changes>0
    yield "extra",80,5,len(mask),code(A),changes,""


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    n = table("orders","M d lhs_terms rhs_terms mixed pass",orders())
    j = table("poles","q sign b linear full switch",poles())
    k = table("controls","kind M parameter a b c d",controls())
    if "--details" in sys.argv:
        print(f"{n} boundary and interior orders, {j} mixed coefficients, {k} controls")
    print("218 verified")
