"""Local oscillator divider with a compact detector. Units are internal."""
from math import pi, sin
from itertools import product


def profile(x):
    if .5<x<1.5:
        return 30*(x-.5)**2*(1.5-x)**2
    return 0.


def fraction(x):
    t=min(1.,max(0.,x-.5))
    return t**3*(5-9*t*t+5*t**3)


def drive(state,length,steps,q=0.,omega=.1):
    def rhs(x,y,v,w,p):
        k=profile(x)
        return v,w,-omega**2*x-q*k*w,-omega**2*y+q*k*v,k*y*v
    h=length/steps
    for _ in range(steps):
        a=rhs(*state)
        b=rhs(*(x+h*y/2 for x,y in zip(state,a)))
        c=rhs(*(x+h*y/2 for x,y in zip(state,b)))
        d=rhs(*(x+h*y for x,y in zip(state,c)))
        state=tuple(x+h*(f+2*g+2*j+l)/6 for x,f,g,j,l in zip(state,a,b,c,d))
    return state


def packet(b):
    den=num=ordinary=0.
    for i,j,k,l in product((-1,1),repeat=4):
        u=i/2+j/4+k/16+l/4
        v=l+b*u
        den+=u*sin(pi*u)/16
        num+=v*sin(pi*u)/16
        ordinary+=v/16
    return den,num,ordinary


if __name__=="__main__":
    for b in (7.,-3.,0.):
        D,N,ordinary=packet(b)
        assert .2<D<.375 and abs(N-b*D)<1e-13 and abs(ordinary)<1e-12
        initial=(0.,0.,D,N,0.)
        turn=drive(initial,5*pi,1800)
        back=drive(turn,15*pi,5400)
        assert abs(turn[4]-b)<1e-7
        assert max(abs(u-v) for u,v in zip(initial,back))<1e-7
        print("mean, D, probe, twice probe, return",ordinary,round(D,7),round(turn[4],6),
              round(2*turn[4],6),round(back[4],6))
    for d in (.04,.1,.15,.2):
        turn=drive((0.,0.,d,7*d,0.),5*pi,2400)
        assert abs(turn[-1]-7*fraction(10*d))<1e-7
        print("D, response",d,round(turn[-1],7))
