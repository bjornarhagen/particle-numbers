"""Direct finite-time overlaps of compact step pulses. All quantities are exact."""
from fractions import Fraction as Q
from itertools import product
from random import Random


def at(f,g,x,v,w,window=None):
    # f travels right, g travels left. Record a signed time integral.
    acc=Q(0)
    for a,b,c in f:
        for d,e,h in g:
            lo=max((x-b)/v,(d-x)/w)
            hi=min((x-a)/v,(e-x)/w)
            if window is not None:
                lo=max(lo,window[0])
                hi=min(hi,window[1])
            acc+=c*h*max(Q(0),hi-lo)
    return (v+w)*acc


def totals(f):
    return (sum(c*(b-a) for a,b,c in f),sum(c*(b*b-a*a)/2 for a,b,c in f))


def record(f,g,v,w):
    v,w=Q(v),Q(w)
    points=sorted({(w*x+v*y)/(v+w) for a,b,_ in f for d,e,_ in g
                   for x in [a,b] for y in [d,e]})
    vals=[at(f,g,x,v,w) for x in points]
    # The exact response is affine between consecutive line intersections.
    mass=first=Q(0)
    for i in range(1,len(points)):
        p,q=points[i-1:i+1]
        l,r=vals[i-1:i+1]
        assert at(f,g,(p+q)/2,v,w)==(l+r)/2
        mass+=(q-p)*(l+r)/2
        first+=(q-p)*((2*p+q)*l+(p+2*q)*r)/6
    A,X=totals(f)
    B,Y=totals(g)
    assert mass==A*B
    assert first==(w*B*X+v*A*Y)/(v+w)
    return mass,first,list(zip(points,vals))


def shape(x,cells):
    return [(Q(x)+Q(j,4),Q(x)+Q(j+1,4),Q(h)) for j,h in enumerate(cells)]


def main():
    rng=Random(120)
    for _ in range(120):
        f=shape(-2,[rng.randint(-3,4) for i in range(3)])
        g=shape(2,[rng.randint(-4,5) for i in range(2)])
        record(f,g,rng.randint(1,5),rng.randint(1,5))
    print("exact signed overlap and first moment, varied speeds",120)
    for order in [(3,1),(1,3)]:
        f=shape(-1,order)
        g=shape(1,(3,1))
        a,m,curve=record(f,g,1,1)
        print("launch",order,"total",str(a),"center",str(m),
              "response",[str(y) for x,y in curve])
        print("density at 1/8 all time and cutoff at t=1",
              *[str(at(f,g,Q(1,8),Q(1),Q(1),win)) for win in [None,(0,1)]])
    f=shape(-1,(2,-2))
    g=shape(1,(2,2))
    a,m,curve=record(f,g,1,1)
    assert a==0 and any(h for x,h in curve)
    print("zero-total input, output total and heights",str(a),[str(y) for x,y in curve])


if __name__=="__main__":
    main()
