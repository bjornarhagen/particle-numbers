"""Forward probability on the auxiliary serial chain, with no rounding."""
from fractions import Fraction as F
from collections import defaultdict
from ring_serial import recurrence,poisson,S


def exact(n,k,start,steps):
    dist={(0,start):F(1)}
    for _ in range(steps):
        yield dist.get((3,0),0)
        nxt=defaultdict(int)
        for (stage,x),p in dist.items():
            if stage==3:
                nxt[stage,x]+=p
                continue
            cw=(3,4,2)[stage]
            direct=(x-1)%n
            u=p/(2*k+4)
            nxt[stage,direct]+=cw*u
            nxt[stage,(x+1)%n]+=(4-cw)*u
            dest=(stage,x) if x else (stage+1,n-1 if stage==0 else 0)
            nxt[dest]+=2*k*u
        dist=nxt


for n,k in ((8,2),(16,1)):
    for j,z in enumerate(exact(n,k,n//4,80)):
        calc=list(recurrence(n,k,j+1))[-1][1]
        assert F(calc,S)<=z<=F(calc+j,S)
for m in (3,24,96):
    w,upper=poisson(m)
    z=F(1)
    for j in range(m):
        z*=F(m-j,m)
    s=F(0)
    for j,u in enumerate(w):
        assert u<=S*z<=u+abs(j-m)
        s+=S*z
        z*=F(m,j+1)
    assert s+S*z<upper
print("160 forward checks and three Poisson ranges")
