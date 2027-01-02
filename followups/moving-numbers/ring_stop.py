"""Full one-stop weight probabilities for HH and LLH with unit rates."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
from ring_walk import pair, solve


@lru_cache(None)
def one(n,q):
    rows=[]
    for x in range(n):
        row={x:q+2+(x==0)}
        for d in (-1,1):
            j=(x+d)%n
            row[j]=row.get(j,0)-F(1,2)-(d==-1)
        rows.append(row)
    return solve(rows,[int(x==0) for x in range(n)])


@lru_cache(None)
def two(n,q,a,drops):
    last=one(n,q)
    rows=[]
    rhs=[]
    for j in range(n*n):
        x,y=divmod(j,n)
        h=(x==0)+(y==0)+(x==y)
        r={j:q+3+h}
        for d in (-1,1):
            for m in (((x+d)%n)*n+y,x*n+(y+d)%n):
                r[m]=r.get(m,0)-F(1,2)
        m=((x-1)%n)*n+(y-1)%n
        r[m]=r.get(m,0)-1
        rows.append(r)
        z=(x==y)*last[x]
        for b,(u,v) in enumerate(((x,y),(y,x))):
            if u==0:
                z+=(last[v]+last[-v])/2 if b<a else last[v]
        rhs.append(h if drops==1 else z)
    return solve(rows,rhs)


def law(n,q,name):
    probs=[]
    for loss in (1,2):
        if name in ("BB","BC"):
            val=pair(n,1,1,name=="BB",q)*two(n,q,1,loss)[0]
        else:
            assert name in ("IIB","IAB","AAB")
            val=sum(two(n,q,name.count("A"),loss))/(n*n)
        probs.append(val)
    x,y=probs
    return 1-x,x-y,y


def required(x,y):
    # Round each radical down at 30 decimal digits.
    scale=10**30
    a=sum(isqrt(int(r*s*scale**2)) for r,s in zip(x,y))
    v=F(98**2*scale,2*100**2*(scale-a))
    return -(-v.numerator//v.denominator)


if __name__=="__main__":
    for q in (F(1,20),F(1,5),F(1,2),1,2,4):
        for x,y in [("BB","BC"),("IIB","IAB"),("IIB","AAB")]:
            l,r=[law(5,q,t) for t in (x,y)]
            assert min(*l,*r)>0 and l!=r
            assert (l[0]==r[0])==(x=="IIB")
            print(q,x,y,"max gap %.9g trials >="%float(max(abs(b-c) for b,c in zip(l,r))),required(l,r))
