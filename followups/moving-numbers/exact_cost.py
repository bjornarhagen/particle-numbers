"""Finite reduction for every word length from three onwards."""
from fractions import Fraction as Q

from itertools import product


def rows(W,max_n):
    for n in range(3,min(max_n+1,W)):
        for p,q in product(range(-n+1,n),repeat=2):
            if p>=q or abs(p)+abs(q)>n or not p*q or p==-q:
                continue
            d=W+p+q-n
            if d<0:
                continue
            for m in range(W*(W-n)):
                ra,rb=d*m+W*p*q,d*n-W*(p+q)-p*q-m
                if min(ra,rb)<0:
                    continue
                s=W*(W-n)-m
                t=p*p-n*p-m
                u=q*q-n*q-m
                if max(abs(t),abs(u))>rb:
                    continue
                for r in range(1,s+1):
                    if any(v%r for v in (s,t,u,ra,rb)):
                        continue
                    yield (p,q,n,m,r,ra//r,rb//r,d)


def size(row,k):
    p,q,n,m,r,a,b,d=row
    x,y,z=1,0,0
    for _ in range(k):
        x,y,z=m*y+a*z,x+n*y+b*z,r*y+d*z
    return x+y+z


def ref(k):
    return (3*6**k+7*2**k+11*(-1)**k)//21


def coefficients(row):
    p,q,n,m,r,*_=row
    for x,y,z in ((6,p,q),(p,6,q),(q,p,6)):
        yield Q(n+m+r-(y+z)+y*z,(x-y)*(x-z))


if __name__=="__main__":
    witness=(-1,2,3,3,1,0,5,4)
    for k in range(3,9):
        W=6
        win=[]
        while W**(k-1)<=(W-3)*ref(k):
            M=max(j for j in range(W) if j**(k-1)<=ref(k))
            for row in rows(W,M):
                if size(row,k)<=ref(k):
                    win.append((size(row,k),W,row))
            W+=1
        assert win==[(ref(k),6,witness)]
        print("k, count, last W",k,ref(k),W-1)
    assert 3**9*7**9>4*(3**9+6)*6**9
    ratios=[]
    for row in rows(6,5):
        if row==witness:
            continue
        a,b,c=coefficients(row)
        assert max(abs(z) for z in row[:2])<=2 and a>Q(1,7)
        ratios.append((abs(b)+abs(c)+Q(18,21))/(a-Q(1,7)))
    assert len(ratios)==20 and max(ratios)==193<3**9
    print("other six-weight profiles and domination threshold",len(ratios),max(ratios))
