"""Full leading sphere at the critical coupling and a collision beyond it."""
from math import hypot, atan2, sqrt, pi, prod, dist
from random import Random
from edge_minimum import jumps


def read(z):
    if z[-1]==0:
        return 0.
    out=1 if z[-1]>0 else -1
    for i in range(len(z)-1):
        out*=atan2(hypot(*z[i+1:]),abs(z[i]))*(2/pi)
    return out


if __name__=="__main__":
    rng=Random(191)
    for n in (1,2,4,8,16):
        lower=max(1,2*sqrt(n)/pi)
        upper=max(1,sqrt(n/2))
        for _ in range(500):
            x=[rng.uniform(-1,1) for _ in range(n)]
            y=[rng.uniform(-1,1) for _ in range(n)]
            a,b=jumps(x,pi/2),jumps(y,pi/2)
            assert abs(read(a)-prod(x))<1e-13
            assert abs(read(a)-read(b))<=upper*dist(a,b)+1e-14
        one=jumps([1]*n,pi/2)
        near=jumps([1-1e-6]*n,pi/2)
        gain=(1-read(near))/dist(one,near)
        assert abs(gain-2*sqrt(n)/pi)<1e-4
        print(n,"guaranteed gain interval %.7f %.7f"%(lower,upper))
    d=1.8
    x=[.4,1.7/d]
    y=[-.4,(1.7-pi)/d]
    assert dist(jumps(x,d),jumps(y,d))<1e-14 and abs(prod(x)-prod(y))>.05
    print("overdrive collision",prod(x),prod(y))
