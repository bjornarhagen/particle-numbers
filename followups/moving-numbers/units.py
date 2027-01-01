"""How one fixed choice of units changes a whole addition program."""
from math import asinh,exp,log,sqrt


def gain(r):
    return exp(-asinh(1/(2*r)))


def margin(n,r):
    return exp(-n*asinh(1/(2*r)))/(2*(n+r)+1)


def solve(n):
    lo,hi=n,2*n
    def balance(r):
        return r*sqrt(4*r*r+1)-n*(n+r+0.5)
    assert balance(lo)<0<balance(hi)
    for i in range(60):
        m=(lo+hi)/2
        if balance(m)<0:
            lo=m
        else:
            hi=m
    return (lo+hi)/2


for n in (1,5,10,50,100,500,1000):
    r=solve(n)
    assert margin(n,n)>=exp(-0.5)/(4*n+1)
    for trial in (1,n/2,n,r*0.999,r*1.001,2*n,10*n):
        assert margin(n,trial)<=margin(n,r)*(1+1e-12)
    print("N, best r, margins at unit scale, r=N and best",
          n,round(r,6),*(f"{margin(n,y):.6g}" for y in (1,n,r)))
    exact=margin(n,n)
    d=gain(n)**n
    assert abs((d+exact)*n/(d-exact)-n-0.5)<1e-9
    assert abs((r-n)-1/6)<1/n
print("limit of N times best margin",f"{exp(-0.5)/4:.8f}")
