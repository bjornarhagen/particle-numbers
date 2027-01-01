"""Integrate the clock, momentum and conjugates without using the closed-form map."""
from math import pi, cos, sin, log
from rational_scale import rational


def step(s,A):
    n,z,q,r,x,p=s
    k=log(A)*(1-cos(2*pi*x))
    dk=2*pi*log(A)*sin(2*pi*x)
    g=-(1-z)*(n*q+z*r)
    speed=p+k*g
    a=speed*k
    return (a*n*(1-z),a*z*(1-z),-a*q*(1-z),a*(n*q+(2*z-1)*r),speed,-speed*dk*g)


def solve(state,A,N=1400):
    def shift(s,t,f):
        return tuple(x+y*f/N for x,y in zip(s,t))
    for _ in range(N):
        a=step(state,A)
        b=step(shift(state,a,.5),A)
        c=step(shift(state,b,.5),A)
        d=step(shift(state,c,1),A)
        state=shift(state,[i+2*j+2*k+l for i,j,k,l in zip(a,b,c,d)],1/6)
    return state


if __name__=="__main__":
    worst=0.
    for z in (.01,.44,.99,1.):
        for A in (3.,11.):
            start=(-1.2*z,z,.03,-.02)
            final=solve(start+(0.,1.),A)
            target=rational(*start,A)+(1.,1.)
            worst=max(worst,max(abs(x-y) for x,y in zip(final,target)))
    assert worst<1e-8
    print("eight full clock orbits agree within 1e-8")
