"""Check complete event count and timing on independent frequency tolerances."""
from math import pi, sin, asin
from random import Random


if __name__=="__main__":
    rng=Random(202207)
    checked=0
    for n in (3,8,60,513):
        h=4*n+8
        for periods in (1,8,100,1000):
            error=1/(4*pi*h*periods)
            for _ in range(1000):
                i,j=rng.sample(range(n),2)
                center=2*(i+j+2)
                a,b=[rng.uniform(1-error,1+error) for k in (1,2)]
                for v in (-.75,.75):
                    t=asin((center+v)/h)
                    for u in (t,pi-t):
                        u+=2*pi*(periods-1)
                        r=h*(sin(a*u)+sin(b*u))-2*center
                        assert (r>.5 if v>0 else r<-.5)
                        checked+=1
    print("last cycle bracket checks",checked)
