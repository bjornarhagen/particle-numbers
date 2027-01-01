"""Uniform cloud in closed form and a different quadrature of the two moments."""
from math import pi,cos,sin
from random import Random


def trial(s,y,b,k):
    a=sin(k)/k
    z=(sin(k)-k*cos(k))/(k*k)
    d=z*cos(k*s)+s*a*sin(k*s)
    return b*d+y*a*sin(k*s),d


if __name__=="__main__":
    rng=Random(235)
    err=0.
    for k in (pi,pi*.991):
        for i in range(20):
            s,y,b=rng.uniform(-.41,.41),rng.uniform(-6,6),rng.uniform(-8,8)
            n,d=trial(s,y,b,k)
            m=8192
            xs=[s-1+(2*j+1)/m for j in range(m)]
            err=max(err,abs(n-sum((y+b*u)*sin(k*u) for u in xs)/m),
                    abs(d-sum(u*sin(k*u) for u in xs)/m))
    assert err<2e-7
    print("midpoint comparison below",2e-7)
    for factor in (1.,1.01):
        top=trial(.3,10,0,pi*factor)
        low=trial(-.3,-10,0,pi*factor)
        print("balanced zero",factor,round((top[0]+low[0])/(top[1]+low[1]),7))
    # The same two means vanish for every b at the first boundary.
    for b in (0,1,7):
        assert max(map(abs,trial(.5,0,b,pi)))<1e-13
