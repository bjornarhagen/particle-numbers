"""Independent decoder on aggregate coordinates. No table code or simulation imports."""
from itertools import product
from math import isqrt
from functools import lru_cache
from fractions import Fraction as F


def choose(n):
    return n*(n-1)//2


def coarse(i,a,b,c):
    h=b+c
    d=choose(i+a)+h*(i+2*a)
    r=choose(h)+b*c
    g=i+3*h-2
    return d,r,g


def recover(w,d,s2):
    # Return every packet with BOTH heavy types present and these data.
    q=d*d-s2
    k=choose(w)-d
    choices=[]
    for h in range(2,w//2+1):
        if k%h:
            continue
        i=k//h-2*h+1
        a=w-2*h-i
        if min(i,a)<0:
            continue
        r,rem=divmod(q,i+3*h-2)
        if rem:
            continue
        z=h*h-4*(r-choose(h))
        if z<0 or z>=h*h:
            continue
        s=isqrt(int(z))
        if s*s==z and (h-s)%2==0:
            choices.append((i,a,(h+s)//2,(h-s)//2))
    return choices


def packets(w):
    for h in range(2,w//2+1):
        for c in range(1,h//2+1):
            for i in range(w-2*h+1):
                yield i,w-2*h-i,h-c,c


@lru_cache(None)
def before(x,q):
    i,a,b,c=x
    d,r,_=coarse(*x)
    total=F(d)
    for rate,y,z in ((choose(b),b-2,c+1),(choose(c),b+1,c-2),(b*c,b-1,c),(b*c,b,c-1)):
        if rate:
            total+=rate*before((i+1,a+1,y,z),q)
    return total/(q+d+r)


if __name__=="__main__":
    count=0
    for w in range(4,51):
        keys={}
        for x in packets(w):
            d,r,g=coarse(*x)
            keys.setdefault((d,d*d-g*r),[]).append(x)
            count+=1
        collisions=[(k,v) for k,v in keys.items() if len(v)>1]
        if collisions:
            print("first ambiguity",w,collisions[:2])
            for (d,s),v in collisions:
                assert set(v)==set(recover(w,d,s))
            break
    print("packets scanned",count)
    for x in ((29,7,6,1),(38,0,3,3)):
        print(x,"slope magnitude, hidden rate, increment",coarse(*x),"drop before rate 1000",float(before(x,1000)))
