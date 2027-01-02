"""One original per trial, two settings of the same heavy stock."""
from itertools import product
from ring_thin import measure,inverse


def readings(x):
    i,a,b,c=x
    return [measure((i+1,a,b+j,c)) for j in (1,2)]


def recover(z):
    (l,h,a,r),(ll,hh,aa,s)=map(lambda row:inverse(*row),z)
    assert l==ll and h+1==hh and a==aa
    c=s-r
    return tuple(map(int,(l-1-a,a,h-1-c,c)))


if __name__=="__main__":
    seen=0
    for x in product(range(5),repeat=4):
        assert recover(readings(x))==x
        seen+=1
    print("dual preparations checked",seen)
