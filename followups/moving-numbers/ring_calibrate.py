"""Recover ring size and both clock rates using losses through order three."""
from fractions import Fraction as F
from math import comb,isqrt
from itertools import product


def d(l,h):
    return l*(l-1+2*h)//2


def f(l,h):
    return h*(h-1)//2*(l+2*h-1)-d(l,h)*(l+h-1)


def g(l,h):
    return (d(l,h)*(f(l-1,h)-f(l,h))
            +h*(h-1)//2*(f(l+2,h-1)-f(l,h)))


def local(L,H,n):
    return F(sum(comb(L,l)*comb(H,h)*(n-1)**(L+H-l-h)*g(l,h)
                 for l in range(L+1) for h in range(H+1)),n**(L+H-1))


def calibrate(w,m1,m2,m3,j2,j3):
    m1,m2,m3,j2,j3=map(F,(m1,m2,m3,j2,j3))
    if m1:
        L=F(2) if w==2 else 1/(1-j2*(w-1)/(m1*m1*(w-2)))
        assert int(L)==L
        L=int(L)
        H=(w-L)//2
        b=comb(H,2)
        a=d(L,H)
        p=m1/a
        n=(m2/p**2-b*(w-4)+a*(L+H-2))/(3*b-a)
        assert int(n)==n
        n=int(n)
    else:
        L,H=0,w//2
        b=comb(H,2)
        a=0
        assert b>0 and m2>0
        m=H-2
        ratio=j3**2/m2**3
        def r(n):
            return F((3*n*n+7*m*n+2*m*(m-1))**2,b*(3*n+2*m)**3)
        lo,hi=2,2
        while r(hi)<ratio:
            hi*=2
        while lo<hi:
            mid=(lo+hi)//2
            if r(mid)<ratio:
                lo=mid+1
            else:
                hi=mid
        n=hi
        assert r(n)==ratio
        y=m2/(b*(3*n+2*m))
        p=F(isqrt(y.numerator),isqrt(y.denominator))
        assert p*p==y
    k=n*p
    v=(m3-k**3*local(L,H,n))/(2*k*p*(a-3*b))
    assert v>0 and n>=2
    return L,H,n,v,k


def theory(L,H,n,v,k):
    w=L+2*H
    b=comb(H,2)
    a=d(L,H)
    p=F(k,n)
    m=H-2
    return (w,p*a,p**2*(b*(3*n+w-4)-a*(n+L+H-2)),
            k**3*local(L,H,n)+2*v*k*p*(a-3*b),
            p**2*a*d(L-1,H),p**3*b*(3*n*n+7*m*n+2*m*(m-1)) if not L else 0)


if __name__=="__main__":
    cases=0
    for L,H,n,v,k in product(range(13),range(13),(2,5,8,17,123),(1,F(2,3)),(1,F(1,5))):
        if L+H>=2:
            assert calibrate(*theory(L,H,n,v,k))==(L,H,n,v,k)
            cases+=1
    print("inverse checks",cases)
