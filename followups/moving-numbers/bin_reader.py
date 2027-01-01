"""A finite array of vertically modulated horizontal observations."""
from cmath import exp,phase
from math import comb
from random import Random


def measure(n,r,t,b,data):
    h=[0j]*(2*n)
    for p,s,y in data:
        assert -r<=s<=r
        for j in range(n+1):
            u=j-n/2+s
            k=int((u+n/2+r)//1)
            h[k]+=p*comb(n,j)*exp(1j*t*(y+b*u))/2**n
    return h


def residue(h,n,t,b):
    a=list(reversed(h))
    z=-exp(-1j*t*b)
    err=0
    for _ in range(n):
        q=[a[0]]
        for v in a[1:]:
            q.append(v+q[-1]*z)
        err=max(err,abs(q.pop()))
        a=q
    return err


def double(h,t):
    # Noiseless cubic formula only. Check the degree and triple-root cases first.
    d,c,b,a=h
    if abs(a)<1e-14:
        root=-c/(2*b)
    elif abs(b*b-3*a*c)<1e-13:
        root=-b/(3*a)
    else:
        root=(9*a*d-b*c)/(2*(b*b-3*a*c))
    return -phase(-root)/t


if __name__=="__main__":
    rng=Random(232)
    ntrials=0
    worst=0
    for n in range(1,8):
        r=n/2-.125
        t=1/(2*(3+2*n))
        for j in range(50):
            b=rng.uniform(-2,2)
            data=[(.25,round(rng.uniform(-r,r)*128)/128,-3),
                  (.75,round(rng.uniform(-r,r)*128)/128,1)]
            h=measure(n,r,t,b,data)
            assert abs(sum(h))>=.5 and residue(h,n,t,b)<1e-10
            if n==2: worst=max(worst,abs(double(h,t)-b))
            ntrials+=1
    assert worst<1e-8
    print("factor checks",ntrials,"double-root error %.3g"%worst)
