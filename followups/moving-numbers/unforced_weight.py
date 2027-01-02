"""All ordered table cells, positive clocks, only ordinary weight visible."""
from itertools import product
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
from blind_comparison import BINARY
from one_view import weight


def transitions(x,s=2,m=1):
    for j,n in enumerate(x):
        for k,t in enumerate(x):
            pairs=n*(t-(j==k))
            if not pairs:
                continue
            rate=1 if min(j,k)<2 else (s if j==k else m)
            y=tuple(x[i]-(j==i)-(k==i)+BINARY[j][k][i] for i in range(4))
            yield y,F(pairs,2)*rate


@lru_cache(None)
def survival(x,k,s=2,m=1):
    """kth derivative at zero of probability of no visible loss."""
    if not k:
        return F(1)
    result=F(0)
    old=survival(x,k-1,s,m)
    for y,rate in transitions(x,s,m):
        result-=rate*old
        if weight(y)==weight(x):
            result+=rate*survival(y,k-1,s,m)
    return result


def coarse(x):
    return x[0]+x[1],x[2]+x[3]


def read(w,first,second,s=2,m=1):
    assert s!=m and w>1
    d=-first
    light=2*d/(w-1)
    heavy=(w-light)/2
    rate=(d*d-second)/(w-1)
    mixed=(s*heavy*(heavy-1)/2-rate)/(s-m)
    return light,heavy,heavy**2-4*mixed


if __name__=="__main__":
    count=0
    for rates in ((2,1),(1,3),(F(1,2),F(3,2))):
        for x in product(range(5),repeat=4):
            if weight(x)<2:
                continue
            result=read(weight(x),survival(x,1,*rates),survival(x,2,*rates),*rates)
            assert result==(*coarse(x),(x[2]-x[3])**2)
            count+=1
    print("weight-only recoveries",count)
    for x in ((0,0,2,0),(0,0,1,1),(0,0,0,2)):
        print("input, weight, slope and curvature",x,weight(x),survival(x,1),survival(x,2))
