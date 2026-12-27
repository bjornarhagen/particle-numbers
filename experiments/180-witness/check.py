"""Independent verification of study 180 using the forward sinh series."""
import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, gcd, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
one = {(0,0,0,0):Q(1)}
basis = [(1,0,0),(0,1,0),(0,0,1)]


def table(name,fields):
    with (HERE/(name+".csv")).open() as src:
        it = csv.reader(src)
        assert next(it)==fields.split()
        return list(it)


def add(*values):
    z = {}
    for value in values:
        for t,v in value.items():
            z[t] = z.get(t,0)+v
    return {k:a for k,a in z.items() if a}


def multiply(x,y):
    z = {}
    for (a,b,c,i),u in x.items():
        for (d,e,f,j),v in y.items():
            t = (a+d,b+e,c+f,i+j)
            z[t] = z.get(t,0)+u*v
    return {k:a for k,a in z.items() if a}


def scale(x,s,move=0):
    return {(a,b,c,i+move):s*v for (a,b,c,i),v in x.items() if s*v}


def project(x,i):
    return {(a,b,c,0):v for (a,b,c,j),v in x.items() if j==2*i}


def powers(high):
    # P_j for roots of t^3-Ut-V, setting U=1 within each degree.
    P = [scale(one,3),{},scale(one,2)]
    for j in range(3,high+1):
        P.append(add(P[j-2],scale(P[j-3],1,1)))
    return P


def template(D,P):
    top = 2*D+3
    F = [Q(0)] + [Q(sum(x**j for x in (-2,-1,3)),3*factorial(j)) for j in range(1,top+1)]
    # log(1+F) by direct multiplication.
    power = [Q(1)]+[Q(0)]*top
    b = [Q(0)]*(top+1)
    for s in range(1,top//2+1):
        power = [sum((power[i]*F[k-i] for i in range(0,k-1)),Q(0)) for k in range(top+1)]
        for k in range(top+1):
            b[k] += (-1)**(s-1)*power[k]/s
    assert b[1]==0 and b[3]==1
    # Odd part of exp(O_A) equals sinh(O_A).
    R = [one]
    for k in range(1,top+1):
        R.append(add(*(scale(multiply(R[k-i],P[i]),b[i]*i/k) for i in range(3,k+1,2))))
    H = [scale(R[2*r+3],Q(1,3),-1) for r in range(D+1)]
    assert H[0]==one
    return H


def homogeneous(t):
    a,b,c = t
    return a+2*b+3*c


def integer(row,r):
    den = lcm(*(v.denominator for v in row.values()))
    e = den
    for n in range(2,2*r+4):
        while e%n==0:
            e //= n
    assert e==1
    assert all(i==0 and 0<homogeneous((a,b,c))<=r for a,b,c,i in row)
    return {k[:3]:int(v*den) for k,v in row.items()}


def relations(D):
    P = powers(2*D+3)
    H = template(D,P)
    # Compute exp(-E) and Z. Keep the full Z at lower orders
    # until the equations it must satisfy have been extracted.
    B = [one]
    E = [{}]
    Z = [one]
    square = {(0,0,0,2):Q(9),(0,0,1,2):Q(9)}
    factor = [one]
    for j in range(1,D//3+1):
        factor.append(scale(multiply(factor[-1],square),Q(1,(2*j+1)*2*j)))
    terms = {1:Z}
    def power(k,w):
        series = terms.setdefault(k,[])
        while len(series)<=w:
            n = len(series)
            assert k>1
            series.append(add(*(multiply(power(k-1,n-i),Z[i]) for i in range(n+1))))
        return series[w]
    for r in range(1,D+1):
        B.append(add(*(scale(multiply(E[i],B[r-i]),Q(-i,r)) for i in range(1,r))))
        right = add(*(multiply(H[i],B[r-i]) for i in range(r+1)))
        rest = add(*(multiply(factor[j],power(2*j+1,r-3*j)) for j in range(1,r//3+1)))
        # sinh(3 rho V Z)/(3 rho V) = H exp(-E).
        trial = add(right,scale(rest,-1))
        L = scale(P[2*r],Q(1,2))
        N = scale(P[2*r+3],Q(1,2*r+3),-1)
        if r<=2:
            u = {basis[r-1]+(0,):Q(1)}
        else:
            a = N[(0,0,0,2)]
            diff = L[(0,0,0,2)]-a
            assert diff==Q((2*r+1)*(r-2),6)
            u = scale(add(project(trial,1),scale(project(trial,0),-a)),1/diff)
        E.append(multiply(u,L))
        B[r] = add(B[r],scale(E[r],-1))
        Z.append(add(trial,scale(E[r],-1)))
        residual = add(Z[r],scale(multiply(N,project(Z[r],0)),-1))
        assert all(4<=i<=2*(r//3) and i%2==0 for a,b,c,i in residual)
        for i in range(2,r//3+1):
            row = integer(project(residual,i),r)
            if row:
                yield r,row


def columns(D):
    return sorted(((a,b,c) for a,b,c in product(range(D+1),repeat=3)
                   if homogeneous((a,b,c))<=D),
                  key=lambda t:(homogeneous(t),t[::-1]))


def expand(rel,D):
    for r,q in rel:
        for u,v,w in columns(D-r):
            yield {(a+u,b+v,c+w):d for (a,b,c),d in q.items()}


def shortcut(rows):
    """Post-score elimination using only the first three unshifted equations."""
    first = list(relations(8))
    assert [r for r,_ in first]==[6,7,8]
    assert [rows[i] for i in (0,23,39)]==[row for _,row in first]
    F6,F7,F8 = [{key+(0,):v for key,v in row.items()} for _,row in first]
    a,b,c = [{key+(0,):1} for key in basis]
    aa = multiply(a,a)
    L = add(scale(a,35),scale(aa,6),scale(b,12))
    u = add(scale(one,145),scale(a,33))
    v = add(scale(one,11706),scale(a,5550),scale(aa,450),scale(b,900))
    assert add(F8,multiply(u,F7),multiply(v,F6))==scale(L,392)
    w = add(scale(one,1031),scale(a,300))
    rhs = add(scale(multiply(L,L),25),scale(L,702),scale(a,-1500))
    assert add(scale(F7,5),multiply(w,F6))==scale(rhs,56)
    assert {k:v for k,v in F6.items() if k[:2]==(0,0)}==scale(c,-1620)


def rank(rows):
    p = 1009
    piv = {}
    def reduce(row):
        t = {k:v%p for k,v in row.items() if v%p}
        while t:
            lead = max(t)
            if lead not in piv:
                return lead,{k:v*pow(t[lead],-1,p)%p for k,v in t.items()}
            f = t[lead]
            for k,v in piv[lead].items():
                z = (t.get(k,0)-f*v)%p
                if z:
                    t[k] = z
                else:
                    t.pop(k,None)
        return None
    for row in reversed(rows):
        item = reduce(row)
        if item:
            piv[item[0]] = item[1]
    flags = []
    for d in range(1,4):
        flags.append("".join("1" if reduce({tuple(i*d for i in t):1}) is None else "0"
                             for t in basis))
    return len(piv),flags


def certificate(rows):
    entries = table("certificate","D row denominator a b c")
    ds = {int(row[2]) for row in entries}
    assert len(ds)==1
    den = ds.pop()
    assert den>0
    g = den
    for p in (2,3,5,7,11,13,17,19,23):
        while g%p==0:
            g //= p
    assert g==1
    ids = set()
    total = [Counter(),Counter(),Counter()]
    for row in entries:
        D,j,_,*mul = map(int,row)
        assert D==12 and 0<=j<len(rows) and j not in ids
        ids.add(j)
        for t,s in zip(total,mul,strict=True):
            t.update({k:v*s for k,v in rows[j].items()})
    for v,L in zip(basis,total,strict=True):
        assert {k:s for k,s in L.items() if s}=={v:den}
    return len(ids),den


def matrices(rel):
    raw = table("rank","D rows columns rank units squares cubes")
    assert len(raw)==7
    for D,record in enumerate(raw,12):
        rows = list(expand(rel,D))
        size = sum(1 for a,b,c in product(range(D+1),repeat=3)
                   if 0<a+2*b+3*c<=D)
        n,flags = rank(rows)
        assert record==[str(x) for x in (D,len(rows),size,n,*flags)]
        assert n<size
        w = {(a,b,c):(-1)**(a+b)*Q(1,2**b*9**c)
             for a,b,c in columns(D) if a+2*b+3*c==D}
        assert w and not any(sum(z*w.get(k,0) for k,z in row.items()) for row in rows)
        if D==12:
            count,den = certificate(rows)
            shortcut(rows)
    return count,den


def field(rel):
    p = 23
    eq = [q for r,q in rel if r<=9]
    rho = {z for z in range(p) if any((m**3*z-27)%p==0 for m in range(1,p))}
    values = {(z*z-1)%p for z in rho}
    sols = []
    for x,y,z in product(range(p),range(p),values):
        if all(sum(s*x**i*y**j*z**k for (i,j,k),s in row.items())%p==0 for row in eq):
            sols.append((x,y,z))
    assert sols==[(0,0,0)]
    assert table("primes","p equations tested a b c")==[
        list(map(str,(23,len(eq),p*p*len(values),0,0,0)))]


def necklaces(n):
    # Grow lexicographic representatives, reusing each prefix of period p.
    seq = [0]*(n+1)
    def grow(i,p):
        if i>n:
            if n%p==0:
                yield sum(v<<(n-j) for j,v in enumerate(seq) if j)
            return
        seq[i] = seq[i-p]
        yield from grow(i+1,p)
        if seq[i-p]==0:
            seq[i] = 1
            yield from grow(i+1,i)
    yield from grow(1,1)


def triangles(x,n):
    # Count positive and negative cyclic orders of the three gaps.
    pts = [i for i in range(n) if x>>i&1]
    t = Counter()
    for i,j,k in combinations(pts,3):
        d,e,f = j-i,k-j,n+i-k
        t[min((d,e,f),(e,f,d),(f,d,e))] += 1
        t[min((d,f,e),(f,e,d),(e,d,f))] -= 1
    return {a:b for a,b in t.items() if b}


def controls():
    observed = [tuple(map(int,e)) for e in table("controls","n classes mask marks sign gcd")]
    predicted = []
    for n in [7,11,13,17,19,15]:
        d,e = n//3-1,2*n//3-1
        goal = triangles(1+(1<<d)+(1<<e),n)
        tested = 0
        good = []
        def single(x):
            return sum((x>>i)&(x>>((i+d)%n))&(x>>((i+e)%n))&1 for i in range(n))
        for x in (necklaces(n) if n!=15 else [4757,4773]):
            tested += 1
            y = sum(1<<(-j%n) for j in range(n) if x>>j&1)
            sign = single(x)-single(y)
            if abs(sign)==1 and triangles(x,n)=={k:v*sign for k,v in goal.items()}:
                m = x.bit_count()
                good.append((x,m,sign,gcd(m,n)))
        if n==15:
            assert len(good)==2 and all(z[1]==6 and z[-1]==3 for z in good)
        else:
            assert tested==(2**n-2)//n+2 and len(good)==4
            assert {(m,s) for x,m,s,g in good}==set(product((3,n-3),(-1,1)))
        predicted.extend((n,tested,*t) for t in good)
    assert sorted(observed)==sorted(predicted)
    return len(predicted)


def main():
    rel = list(relations(18))
    k,d = matrices(rel)
    field(rel)
    n = controls()
    if "--details" in sys.argv:
        print(f"{k} rows give exact multipliers of {d}, one p=23 solution, {n} control masks matched")
    print("180 verified")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    main()
