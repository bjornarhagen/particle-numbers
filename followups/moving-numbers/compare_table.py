"""Check the aggregate first-loss decoder against the separately written table dynamics."""
from fractions import Fraction as F
from functools import lru_cache
from one_view import weight
from outcome_clock import contacts, signal
from coarse_reader import packets, coarse, recover, before


@lru_cache(None)
def actual(x,t):
    total=t
    result=F(0)
    for y,r in contacts(x):
        total+=r
        result+=r*(1 if weight(y)<weight(x) else actual(y,t))
    return result/total


if __name__=="__main__":
    count=0
    for w in range(4,19):
        for x in packets(w):
            d,r,g=coarse(*x)
            u,v,_=signal(x)
            assert (d,d*d-g*r)==(-u,v)
            assert recover(w,-u,v)==[x]
            for q in (1,3,11):
                assert actual(x,q)==before(x,q)
                count+=1
    print("aggregate-to-table probability comparisons",count)
    for x in ((29,7,6,1),(38,0,3,3)):
        print("independent table",x,*signal(x))
        assert actual(x,1000)==before(x,1000)
