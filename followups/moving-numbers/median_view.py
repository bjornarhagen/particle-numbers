"""A median reader for an unknown simple-zero carrier."""
from fractions import Fraction as Q
from itertools import combinations, product
from statistics import median
from carrier_pairs import consistent


three=((1,Q(1,2),1),(1,1,Q(1,2)),(Q(2,3),Q(1,2),Q(1,2)))
dropouts=((1,1,0),(1,0,1),(0,1,1),(1,1,1))


def read(sample,weights):
    return median([p*w for p,w in zip(sample,weights)])


if __name__=="__main__":
    for family,w in ((three,(1,2,2)),(dropouts,(1,1,1))):
        assert not consistent(family)
        assert all(consistent(pair) for pair in combinations(family,2))
        count=0
        for h,a,noise in product(family,range(-12,13),product((-1,0,1),repeat=3)):
            y=[v*a+Q(j,30) for v,j in zip(h,noise)]
            assert abs(read(y,w)-a)<=Q(max(w),30)
            count+=1
        print("cases, gain bound",count,max(w))
    v=[x-2*y for x,y in zip(three[0],three[2])]
    assert max(map(abs,v))==Q(1,2)
    print("three-carrier limiting difference",*v)
