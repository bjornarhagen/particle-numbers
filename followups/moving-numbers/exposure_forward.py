"""Forward absorption at an exponential clock, without using the backward recursion."""
from collections import defaultdict
from fractions import Fraction as F
from one_view import weight
from unforced_weight import transitions
from one_exposure import moments, packets


def forward(x,q):
    alive={x:F(1)}
    stopped=defaultdict(F)
    while alive:
        nxt=defaultdict(F)
        for y,p in alive.items():
            out=list(transitions(y))
            rate=q+sum(r for _,r in out)
            stopped[weight(y)]+=p*q/rate
            for z,r in out:
                nxt[z]+=p*r/rate
        alive=nxt
    assert sum(stopped.values())==1
    return tuple(sum(i**k*p for i,p in stopped.items()) for k in (1,2))


if __name__=="__main__":
    count=0
    for x in packets(5):
        for q in (1,F(4,3)):
            assert moments(x,q)==forward(x,q)
            count+=1
    assert moments((1,0,1,1),1,1,1)==moments((0,1,1,1),1,1,1)
    print("stopped distribution comparisons",count)
