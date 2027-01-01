"""Two independent step trains and one fixed measuring edge."""
from itertools import product
from random import Random

from bounded import edge_kick


def start(width, gap, unit, a, b, distance, shift, tick):
    # Edge i is between sites i and i+1. The center edge is initially flat.
    # The left sender moves only sites left of 0, the right only those right of 1.
    def level(i):
        if i<0:
            return -min(a,max(0,1-distance+tick-i))
        if i>1:
            return min(b,max(0,i-distance-shift+tick))
        return 0
    return [gap*i+unit*level(i) for i in range(-width,width+1)]


def trace(a,b,capacity,gap=0,unit=8080,cap=20,shift=0,distance=5):
    assert 0<=a<=capacity and 0<=b<=capacity
    stop=distance+2*capacity+2
    w=stop+3
    p,x=[start(w,gap,unit,a,b,distance,shift,t) for t in (-1,0)]
    base=edge_kick(gap,24,cap)
    readings=[]
    for t in range(stop+1):
        diff=x[w+1]-x[w]
        impulse=edge_kick(diff,24,cap)
        readings.append((diff-gap,impulse-base))
        y=[2*u-v for u,v in zip(x,p)]
        for i in range(2*w):
            k=edge_kick(x[i+1]-x[i],24,cap)
            y[i]+=k
            y[i+1]-=k
        p,x=x,y
    return readings


def observe(readings,unit=8080):
    effort=sum(k for _,k in readings)
    excess=sum(h-k for h,k in readings)
    assert effort%unit==0 and excess%(2*unit)==0
    return effort//unit,excess//(2*unit)


def reference(a,b,t):
    if not 0<=t<a+b:
        return 0,0
    def diagonal(j):
        return max(0,min(j,a-1)-max(0,j-b+1)+1)
    return 1+diagonal(t)+diagonal(t-1),1


def main():
    for a,b in ((0,0),(0,4),(1,1),(2,3),(3,5),(5,3)):
        seq=trace(a,b,8)
        print((a,b),"heights",[q//8080 for q,f in seq if q],
              "answers",observe(seq))
    for gap,unit,cap in [(0,8080,20),(479,50,20),(47,1,2)]:
        n=12
        for a,b in product(range(n+1),repeat=2):
            seq=trace(a,b,n,gap,unit,cap)
            assert observe(seq,unit)==(a+b,a*b)
            for t,row in enumerate(seq):
                u,v=reference(a,b,t-5)
                assert row==(u*unit,v*unit)
        print("gap, unit, cap",gap,unit,cap,"passed",(n+1)**2)
    rng=Random(9901)
    cases=[(rng.randrange(41),rng.randrange(41)) for _ in range(16)]
    cases.extend([(64,64),(0,73),(1,78),(90,91)])
    for a,b in cases:
        seq=trace(a,b,max(a,b))
        assert observe(seq)==(a+b,a*b)
    print("larger pairs",len(cases),"last",cases[-1],observe(seq))
    for shift in (-2,-1,1,2):
        readings=trace(3,5,8,shift=shift)
        print("shift",shift,"readings at original link",observe(readings))
    assert observe(trace(3,5,8,shift=2))!=(8,15)


if __name__=="__main__":
    main()
