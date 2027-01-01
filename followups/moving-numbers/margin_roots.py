"""Independent analytic crossing intervals for the centers, including speed spread."""
from math import asin, hypot, pi, atan2, sin, cos
from random import Random


if __name__=="__main__":
    rng=Random(2040)
    for i in range(1,10001):
        n=rng.randrange(2,300)
        j,k=rng.sample(range(n),2)
        h=4*n+8
        center=2*(j+k+2)
        d=rng.uniform(-1,1)
        angle=rng.uniform(-pi,pi)
        u,v=d*sin(angle),d*cos(angle)
        r=hypot(u,2*h+v)
        phase=atan2(u,2*h+v)
        for boundary in (-.5,.5):
            a=asin((2*center+boundary)/r)
            for t in (a-phase,pi-a-phase):
                assert 0<t<pi and abs(h*sin(t)-center)<=.750000001
                assert abs(r*sin(t+phase)-2*center-boundary)<1e-9
    print("independent contact boundary checks",4*i)
