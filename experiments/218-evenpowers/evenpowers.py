"""218. Characteristic-two leading orders, mixed coefficients and exact controls."""
import csv
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
SIZES = (8,16,32,64,128,256)
A = {0,1,5}
S = {a-b for a in A for b in A if a!=b}


def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def indices(d,m):
    return {i for i in range(1,d) if i<m and d-i<m and comb(d,i)%2}


def orders():
    for m in SIZES:
        for d in range(3,m-1):
            if not (d & (d-1)):
                continue
            lhs = indices(d+6,m) if d+6<m else set()
            rhs = set()
            for i in indices(d,m):
                for j in indices(6,m):
                    if max(i+j,d+6-i-j)<m:
                        rhs ^= {i+j}
            yield m,d,len(lhs),len(rhs),int(6 in rhs),int(lhs==rhs)


def mul(u,v,q):
    out = set()
    for i in u:
        for j in v:
            out ^= {(i+j)%q}
    return out


def inv(u,q):
    return {(-i)%q for i in u}


def mixed(u,v,w,q):
    # [x^(q−1)y^7] r times the product at z,w,1/(zw).
    # In z^a w^b the coefficient is one precisely if
    # a=q−1 mod q and b=7 mod 8, by the binary expansion.
    value = 0
    for k in w:
        for i in (k,(k-1)%q):
            if i in u:
                value += sum(j%8==i%8 for j in v)
    return value%2


def poles():
    for q in SIZES:
        for sign in (1,-1):
            c = A if sign==1 else inv(A,q)
            for b in (0,1):
                # Convert x^(q−2)+b x^(q−1) to z coefficients.
                y = {j for j in range(q) if (comb(q-2,j)+b*comb(q-1,j))%2}
                h = mul(c,y,q)
                x = c^h
                l = f = 0
                for a,t,g in ((c,h,x),(inv(c,q),inv(h,q),inv(x,q))):
                    l ^= mixed(a,a,t,q)^mixed(a,t,a,q)^mixed(t,a,a,q)
                    f ^= mixed(a,a,a,q)^mixed(g,g,g,q)
                switch = sum(1<<j for j in range(8) if sum(comb(i,j) for i in x^inv(c,q))%2)
                yield q,sign,b,l,f,switch


def bits(mask):
    return sum(1<<j for j in mask)


def readings(n,word):
    # T(a,b) only needs a comparison on 0<a<b<n.
    # At other pairs symmetry or a repeated site suffices.
    high = (1<<n)-1
    layers = [((word>>j)|(word<<(n-j)))&high for j in range(n)]
    for i in range(1,n):
        up,down = word&layers[i],word&layers[-i]
        for j in range(i+1,n):
            yield (up&layers[j]).bit_count()-(down&layers[-j]).bit_count()


def census(m):
    target = list(readings(m,bits(A)))
    family = {bits({(j+s*a)%m for a in A})^c
              for s in (1,-1) for j in range(m) for c in (0,2**m-1)}
    for parity in (0,1):
        passed = exact = extra = missed = 0
        for word in range(1<<m):
            if word.bit_count()%2!=parity:
                continue
            same = True
            for x,t in zip(readings(m,word),target):
                if (x-t)%2:
                    missed += int(word in family)
                    break
                same &= x==t
            else:
                passed += 1
                exact += int(same)
                extra += int(word not in family)
        yield "census",m,parity,passed,exact,extra,missed


def times(a,b):
    # 1,t,t²=t+1 labeled 1,2,3 respectively in F4.
    return 1+(a+b-2)%3 if a*b else 0


def rank(mat):
    basis = {}
    for r in mat:
        for i in range(len(r)):
            a = r[i]
            if a==0:
                continue
            if i in basis:
                r = [x^times(a,y) for x,y in zip(r,basis[i])]
            else:
                basis[i] = [times(times(a,a),x) for x in r]
                break
    return len(basis)


def controls():
    for n in [8,16]:
        yield from census(n)
    for m in [16,32,64]:
        def support(s,d=0):
            return {(j+d)%m for j in s}

        for a in sorted(A):
            x = set.intersection(*(support(S,j) for j in A-{a}))
            yield "missing",m,a,bits(x),bits(support(x,-a)),bits({(-i+a)%m for i in x}),""
        b = support(S,5)
        raw = (b|support(b,1))&support(b,-4)
        corrected = {j for j in raw if j<=6}
        yield "common",m,"",bits(raw),bits(corrected),"",""
        for alpha in (1,2,3):
            def power(j):
                return 1+(j*(alpha-1))%3

            rows = [[power(i) if (a+d*i)%m in A else 0
                     for d in (1,-1) for a in sorted(A)] for i in sorted(S|{0})]
            mat = []
            for x in rows:
                row = []
                for y in rows:
                    z = 0
                    for j in range(6):
                        z ^= times(x[j],y[(j+3)%6])
                    row.append(z)
                mat.append(row)
            factors = [power(i) for i in [1,-1,-4]]
            yield "rank",m,alpha,rank(rows),rank(mat),int(len(set(factors))==1),""

    other = A|{j for j in range(80) if j%5 in (2,3)}
    columns = {j for j in range(16) if sum(i%16==j for i in other)%2}
    count = sum(a!=b for a,b in zip(readings(80,bits(other)),readings(80,bits(A))))
    yield "extra",80,5,len(other),bits(columns),count,""


if __name__=="__main__":
    save("orders","M d lhs_terms rhs_terms mixed pass",orders())
    save("poles","q sign b linear full switch",poles())
    save("controls","kind M parameter a b c d",controls())
